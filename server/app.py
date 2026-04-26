"""PMAS REST API.

FastAPI application wrapping the five PMAS CLI tools as HTTP endpoints
plus a Jinja2-rendered landing page with a sequence-input form.
Designed for hosting at pmas.coracleresearch.com via Caddy reverse
proxy.

Endpoints:

  GET  /                       Landing page (HTML form + result panel).
  GET  /v1/health              Service health + calibration headline.
  GET  /v1/version             Schema + parameter table SHA-256.
  POST /v1/score               Single-sequence score.
  POST /v1/mutate              Wildtype-vs-mutant comparison.
  POST /v1/structural-context  Chou-Fasman / Hovmoller annotation sidecar.
  POST /v1/coaggregate         Two-sequence cross-seeding compatibility.
  POST /v1/visualize           PMAS profile plot (PNG / SVG / PDF bytes).

All endpoints return JSON except /v1/visualize (image bytes) and / (HTML).
Schema is auto-published at /openapi.json and an interactive UI at /docs.

CORS is open to all origins (read-only public API; rate-limited by IP
via slowapi). No authentication is required.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from fastapi import FastAPI, HTTPException, Request, status  # noqa: E402
from fastapi.exceptions import RequestValidationError  # noqa: E402
from fastapi.middleware.cors import CORSMiddleware  # noqa: E402
from fastapi.openapi.docs import get_redoc_html, get_swagger_ui_html  # noqa: E402
from fastapi.responses import HTMLResponse, JSONResponse, Response  # noqa: E402
from fastapi.staticfiles import StaticFiles  # noqa: E402
from fastapi.templating import Jinja2Templates  # noqa: E402
from slowapi import Limiter, _rate_limit_exceeded_handler  # noqa: E402
from slowapi.errors import RateLimitExceeded  # noqa: E402
from slowapi.util import get_remote_address  # noqa: E402

from server import __version__  # noqa: E402
from server.models import (  # noqa: E402
    CoaggregateRequest,
    HealthResponse,
    MutateRequest,
    ScoreRequest,
    StructuralContextRequest,
    VersionResponse,
    VisualizeRequest,
)
from server.runtime import (  # noqa: E402
    CONTENT_TYPE_BY_FORMAT,
    get_calibration_headline,
    get_parameter_sha256,
    get_params,
    list_score_functions,
    render_visualization_to_bytes,
)

from tools.coaggregation_scorer import compare_pair  # noqa: E402
from tools.mutation_scorer import compare_mutations  # noqa: E402
from tools.score_engine import score_sequence  # noqa: E402
from tools.structural_context import (  # noqa: E402
    DEFAULT_HEX_DELTA_EPS,
    attach_narrative,
    mutation_structural_diff,
    structural_summary,
)
from tools.mutation_scorer import apply_mutations, parse_mutations  # noqa: E402


# ---------------------------------------------------------------------------
# Application setup.
# ---------------------------------------------------------------------------

DESCRIPTION = """
**PMAS — Polar-Multipole Amyloid Scoring**

Closed-form four-feature amyloid hex-window scorer with a Chou-Fasman /
Hovmoller structural sidecar and a two-sequence co-aggregation
compatibility scorer. Calibrated on WaltzDB 2.0 (n=1415, AUC 0.8677,
MCC 0.5970 at production threshold 1.686).

The five endpoints mirror the public CLI tools. Each accepts JSON,
returns JSON (or PNG bytes for `/v1/visualize`). No authentication is
required. Rate limit is 60 requests/minute per IP.

For the underlying tool documentation, walkthroughs, and parameter
table: see the open-source release of PMAS on GitHub.

**Applicability boundary (read this first):** PMAS scores hex-window
chemistry. It does not model solvent accessibility, conformational
dynamics, or kinetic effects. The structural-context endpoint flags
mutations whose biology is structurally driven (e.g. alpha-syn A53T,
IAPP S20G, htt polyQ) so the user knows when PMAS is out-of-domain.
"""

limiter = Limiter(key_func=get_remote_address, default_limits=["60/minute"])

app = FastAPI(
    title="PMAS API",
    description=DESCRIPTION,
    version=__version__,
    # Self-host the docs UI assets to keep the strict CSP intact.
    # Default URLs (Swagger / ReDoc) are disabled here and re-served
    # below from /static via custom handlers.
    docs_url=None,
    redoc_url=None,
    openapi_url="/openapi.json",
)
app.state.limiter = limiter
app.add_exception_handler(RateLimitExceeded, _rate_limit_exceeded_handler)

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_methods=["GET", "POST"],
    allow_headers=["*"],
    allow_credentials=False,
    max_age=3600,
)

templates = Jinja2Templates(directory=str(Path(__file__).parent / "templates"))
app.mount(
    "/static",
    StaticFiles(directory=str(Path(__file__).parent / "static")),
    name="static",
)


@app.exception_handler(ValueError)
async def value_error_handler(request: Request, exc: ValueError) -> JSONResponse:
    """Map ValueError from any tool to a clean 400."""
    return JSONResponse(
        status_code=status.HTTP_400_BAD_REQUEST,
        content={"detail": str(exc), "error_type": "ValueError"},
    )


@app.exception_handler(RequestValidationError)
async def validation_handler(request: Request, exc: RequestValidationError) -> JSONResponse:
    """Pydantic validation errors -> 400 with a flat message list."""
    msgs = [f"{'.'.join(str(x) for x in e['loc'])}: {e['msg']}" for e in exc.errors()]
    return JSONResponse(
        status_code=status.HTTP_400_BAD_REQUEST,
        content={"detail": "; ".join(msgs), "error_type": "ValidationError"},
    )


# Warm the parameter cache at import (fail fast if parameters.yml is missing).
get_params()


# ---------------------------------------------------------------------------
# Self-hosted Swagger UI / ReDoc.
# ---------------------------------------------------------------------------


@app.get("/docs", response_class=HTMLResponse, include_in_schema=False)
async def custom_swagger_ui_html() -> HTMLResponse:
    """Swagger UI served entirely from /static so CSP stays self-only."""
    return get_swagger_ui_html(
        openapi_url="/openapi.json",
        title="PMAS API — Swagger UI",
        swagger_js_url="/static/swagger-ui-bundle.js",
        swagger_css_url="/static/swagger-ui.css",
        swagger_favicon_url="/static/favicon.svg",
    )


@app.get("/redoc", response_class=HTMLResponse, include_in_schema=False)
async def custom_redoc_html() -> HTMLResponse:
    """ReDoc served entirely from /static so CSP stays self-only."""
    return get_redoc_html(
        openapi_url="/openapi.json",
        title="PMAS API — ReDoc",
        redoc_js_url="/static/redoc.standalone.js",
        redoc_favicon_url="/static/favicon.svg",
        with_google_fonts=False,
    )


# ---------------------------------------------------------------------------
# Landing page.
# ---------------------------------------------------------------------------


@app.get("/", response_class=HTMLResponse, include_in_schema=False)
async def landing_page(request: Request) -> HTMLResponse:
    return templates.TemplateResponse(
        request,
        "index.html",
        {
            "version": __version__,
            "calibration": get_calibration_headline(),
            "score_functions": list_score_functions(),
        },
    )


# ---------------------------------------------------------------------------
# Health / version.
# ---------------------------------------------------------------------------


@app.get(
    "/v1/health",
    response_model=HealthResponse,
    tags=["meta"],
    summary="Service health and calibration headline",
)
async def health() -> dict[str, Any]:
    params = get_params()
    return {
        "status": "ok",
        "version": __version__,
        "schema_version": params.get("schema_version", "unknown"),
        "score_functions": list_score_functions(),
        "calibration": get_calibration_headline(),
    }


@app.get(
    "/v1/version",
    response_model=VersionResponse,
    tags=["meta"],
    summary="Schema version and parameter file fingerprint",
)
async def version() -> dict[str, Any]:
    params = get_params()
    return {
        "version": __version__,
        "schema_version": params.get("schema_version", "unknown"),
        "score_functions": list_score_functions(),
        "parameter_table_sha256": get_parameter_sha256(),
    }


# ---------------------------------------------------------------------------
# /v1/score — single-sequence score.
# ---------------------------------------------------------------------------


@app.post(
    "/v1/score",
    tags=["score"],
    summary="Score a single peptide / protein sequence",
)
@limiter.limit("60/minute")
async def score_endpoint(request: Request, body: ScoreRequest) -> dict[str, Any]:
    params = get_params()
    result = score_sequence(body.sequence, params, score_fn=body.score_fn)
    return result.to_dict()


# ---------------------------------------------------------------------------
# /v1/mutate — wildtype vs mutant comparison.
# ---------------------------------------------------------------------------


@app.post(
    "/v1/mutate",
    tags=["mutate"],
    summary="Compute wildtype-vs-mutant amyloid score deltas",
)
@limiter.limit("60/minute")
async def mutate_endpoint(request: Request, body: MutateRequest) -> dict[str, Any]:
    params = get_params()
    report = compare_mutations(
        body.sequence, body.mutations,
        params=params, score_fn=body.score_fn,
    )
    return report.to_dict()


# ---------------------------------------------------------------------------
# /v1/structural-context — Chou-Fasman / Hovmoller sidecar.
# ---------------------------------------------------------------------------


@app.post(
    "/v1/structural-context",
    tags=["structural-context"],
    summary="Per-residue class composition, Z-impedance breaks, beta-anchor clusters",
)
@limiter.limit("60/minute")
async def structural_endpoint(
    request: Request, body: StructuralContextRequest,
) -> dict[str, Any]:
    summary = structural_summary(body.sequence)
    out: dict[str, Any] = {"summary": summary.to_dict()}

    if body.mutations:
        muts = parse_mutations(body.mutations)
        mt_seq = apply_mutations(body.sequence, muts)
        diff = mutation_structural_diff(
            body.sequence, mt_seq, [m.position for m in muts],
        )
        attach_narrative(diff, body.hex_delta, hex_delta_eps=DEFAULT_HEX_DELTA_EPS)
        out["diff"] = diff.to_dict()
        out["hex_delta"] = body.hex_delta

    return out


# ---------------------------------------------------------------------------
# /v1/coaggregate — two-sequence cross-seeding.
# ---------------------------------------------------------------------------


@app.post(
    "/v1/coaggregate",
    tags=["coaggregate"],
    summary="Two-sequence amyloid co-aggregation compatibility",
)
@limiter.limit("30/minute")  # coagg is heavier; lower limit
async def coaggregate_endpoint(
    request: Request, body: CoaggregateRequest,
) -> dict[str, Any]:
    params = get_params()
    report = compare_pair(
        body.seq_a, body.seq_b,
        label_a=body.label_a, label_b=body.label_b,
        params=params, score_fn=body.score_fn,
        weight_class=body.weight_class,
        weight_chemistry=body.weight_chemistry,
        weight_identity=body.weight_identity,
        compat_threshold=body.compat_threshold,
    )
    return report.to_dict()


# ---------------------------------------------------------------------------
# /v1/visualize — PNG / SVG / PDF bytes.
# ---------------------------------------------------------------------------


@app.post(
    "/v1/visualize",
    tags=["visualize"],
    summary="Render a per-residue PMAS profile plot",
    responses={
        200: {
            "content": {
                "image/png": {},
                "image/svg+xml": {},
                "application/pdf": {},
            },
            "description": "Rendered plot bytes",
        },
        400: {"description": "Invalid request"},
    },
)
@limiter.limit("20/minute")  # rendering is the heaviest endpoint
async def visualize_endpoint(
    request: Request, body: VisualizeRequest,
) -> Response:
    img_bytes = render_visualization_to_bytes(
        sequence=body.sequence,
        mutations=body.mutations,
        components=body.components,
        anchor_shading=body.anchor_shading,
        z_impedance=body.z_impedance,
        with_classes=body.with_classes,
        score_fn=body.score_fn,
        fmt=body.format,
        dpi=body.dpi,
    )
    return Response(
        content=img_bytes,
        media_type=CONTENT_TYPE_BY_FORMAT[body.format],
        headers={"Cache-Control": "no-store"},
    )


# ---------------------------------------------------------------------------
# Entry point for `uvicorn server.app:app` and `python -m server.app`.
# ---------------------------------------------------------------------------


if __name__ == "__main__":
    import uvicorn

    uvicorn.run(
        "server.app:app",
        host="0.0.0.0",
        port=8000,
        log_level="info",
    )
