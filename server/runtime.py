"""Runtime helpers for the PMAS API server.

Loads the parameter table once at startup (singleton), provides a
visualize-to-PNG-bytes helper that bypasses disk for the /v1/visualize
endpoint, and exposes the version / calibration metadata used by the
/v1/health and /v1/version endpoints.
"""

from __future__ import annotations

import hashlib
import io
import sys
import warnings
from functools import lru_cache
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tools.score_engine import (  # noqa: E402
    DEFAULT_PARAMS_PATH,
    SCORE_FN_REGISTRY,
    load_parameters,
)


@lru_cache(maxsize=1)
def get_params() -> dict:
    """Return the parameter table, loading from disk on first call.

    Subsequent calls return the cached dict. Suppresses the L>=8 fallback
    warning at load time; CLI users still see it through the score engine.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return load_parameters(DEFAULT_PARAMS_PATH)


@lru_cache(maxsize=1)
def get_parameter_sha256() -> str:
    """SHA-256 of the parameter file, for /v1/version provenance."""
    h = hashlib.sha256()
    with open(DEFAULT_PARAMS_PATH, "rb") as f:
        for chunk in iter(lambda: f.read(8192), b""):
            h.update(chunk)
    return h.hexdigest()


@lru_cache(maxsize=1)
def get_calibration_headline() -> dict:
    """Calibration headline served at /v1/health.

    Numbers match release/README.md (production-threshold MCC/F1 on
    WaltzDB hex and iAmyP test split). Cached because they are static
    metadata.
    """
    return {
        "v": "0.5",
        "waltzdb_hex": {"n": 1415, "auc": 0.8677, "mcc": 0.5970, "f1": 0.7509,
                        "threshold": 1.686, "threshold_kind": "production"},
        "iamyp_test": {"n": 277, "auc": 0.8810, "mcc": 0.5960, "f1": 0.7500,
                       "threshold": 1.686, "threshold_kind": "production"},
        "iamyp_test_youden": {"mcc": 0.6299, "f1": 0.7670, "threshold": 1.772,
                              "threshold_kind": "iAmyP-Youden-J"},
        "cpad_pool": {"n": 242, "auc": 0.8393, "mcc": 0.5633, "f1": 0.7681,
                      "threshold_kind": "per-length-Youden-J"},
        "cv_5fold": {"auc_mean": 0.8681, "auc_std": 0.0191,
                     "mcc_mean": 0.5800, "mcc_std": 0.0387},
    }


def render_visualization_to_bytes(
    *,
    sequence: str,
    mutations: str | None,
    components: bool,
    anchor_shading: bool,
    z_impedance: bool,
    with_classes: bool,
    score_fn: str,
    fmt: str,
    dpi: int,
) -> bytes:
    """Render a visualize.py plot to in-memory PNG/SVG/PDF bytes.

    Uses tempfile because matplotlib's savefig() handles file-like
    objects unevenly across backends; round-tripping through a tempfile
    is reliable and the cost is one disk write per request.
    """
    import tempfile
    from tools.visualize import (
        plot_mutation_comparison,
        plot_single_profile,
    )

    if fmt not in ("png", "svg", "pdf"):
        raise ValueError(f"Unsupported format '{fmt}'; use png, svg, or pdf")

    params = get_params()

    with tempfile.NamedTemporaryFile(suffix=f".{fmt}", delete=False) as tmp:
        tmp_path = Path(tmp.name)
    try:
        if mutations:
            plot_mutation_comparison(
                sequence, mutations, params, tmp_path,
                score_fn=score_fn,
                with_classes=with_classes,
                with_anchor_shading=anchor_shading,
                with_z_impedance=z_impedance,
                dpi=dpi,
            )
        else:
            plot_single_profile(
                sequence, params, tmp_path,
                score_fn=score_fn,
                with_components=components,
                with_classes=with_classes,
                with_anchor_shading=anchor_shading,
                with_z_impedance=z_impedance,
                dpi=dpi,
            )
        return tmp_path.read_bytes()
    finally:
        try:
            tmp_path.unlink()
        except FileNotFoundError:
            pass


CONTENT_TYPE_BY_FORMAT = {
    "png": "image/png",
    "svg": "image/svg+xml",
    "pdf": "application/pdf",
}


def list_score_functions() -> list[str]:
    """Score function names registered with score_engine."""
    return list(SCORE_FN_REGISTRY.keys())
