"""Tests for the PMAS REST API.

Uses FastAPI TestClient (synchronous) which talks to the app in-process.
Tests are organised in one block per endpoint, plus shared smoke tests
for OpenAPI / docs / landing page surfaces.

Run:
    python tests/test_api.py
"""

from __future__ import annotations

import io
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

# Suppress L>=8 fallback warnings during the test run; tests assert on
# behavior, not on stderr noise.
import warnings  # noqa: E402

warnings.filterwarnings("ignore", category=UserWarning)

from fastapi.testclient import TestClient  # noqa: E402

from server.app import app  # noqa: E402


# Shared client. FastAPI's TestClient is synchronous and reuses the
# in-process app, so this is fast.
client = TestClient(app)


# ---------------------------------------------------------------------------
# /, /v1/health, /v1/version, OpenAPI surface.
# ---------------------------------------------------------------------------


def test_landing_page_renders():
    r = client.get("/")
    assert r.status_code == 200, r.text
    assert "text/html" in r.headers["content-type"]
    body = r.text
    assert "PMAS" in body
    assert "Polar-Multipole Amyloid Scoring" in body
    assert "Score" in body and "Mutate" in body and "Coaggregate" in body
    print("test_landing_page_renders: PASS")


def test_health_endpoint():
    r = client.get("/v1/health")
    assert r.status_code == 200, r.text
    data = r.json()
    assert data["status"] == "ok"
    assert "version" in data
    assert isinstance(data["score_functions"], list)
    assert "amyloid_v1" in data["score_functions"]
    cal = data["calibration"]
    assert cal["waltzdb_hex"]["auc"] > 0.85
    assert cal["iamyp_test"]["auc"] > 0.85
    print("test_health_endpoint: PASS")


def test_version_endpoint():
    r = client.get("/v1/version")
    assert r.status_code == 200, r.text
    data = r.json()
    assert "parameter_table_sha256" in data
    assert len(data["parameter_table_sha256"]) == 64  # SHA-256 hex
    print("test_version_endpoint: PASS")


def test_openapi_schema_served():
    r = client.get("/openapi.json")
    assert r.status_code == 200, r.text
    schema = r.json()
    assert schema["info"]["title"] == "PMAS API"
    paths = schema["paths"]
    expected = {"/v1/health", "/v1/version", "/v1/score", "/v1/mutate",
                "/v1/structural-context", "/v1/coaggregate", "/v1/visualize"}
    missing = expected - set(paths.keys())
    assert not missing, f"OpenAPI schema missing paths: {missing}"
    print("test_openapi_schema_served: PASS")


def test_docs_endpoint_renders():
    r = client.get("/docs")
    assert r.status_code == 200, r.text
    assert "swagger" in r.text.lower() or "openapi" in r.text.lower()
    print("test_docs_endpoint_renders: PASS")


def test_static_favicon_served():
    r = client.get("/static/favicon.svg")
    assert r.status_code == 200
    assert "svg" in r.headers["content-type"]
    print("test_static_favicon_served: PASS")


# ---------------------------------------------------------------------------
# /v1/score
# ---------------------------------------------------------------------------


def test_score_klvffae_above_threshold():
    r = client.post("/v1/score", json={"sequence": "KLVFFAE"})
    assert r.status_code == 200, r.text
    data = r.json()
    assert data["sequence"] == "KLVFFAE"
    assert data["length"] == 7
    assert data["score"] > 1.0
    assert data["decision"] in ("amyloid", "not_amyloid")
    assert "components" in data and "mean_beta_propensity" in data["components"]
    print("test_score_klvffae_above_threshold: PASS")


def test_score_with_score_fn_simple():
    r = client.post(
        "/v1/score",
        json={"sequence": "VVPVVV", "score_fn": "amyloid_v1_simple"},
    )
    assert r.status_code == 200, r.text
    assert r.json()["score_fn"] == "amyloid_v1_simple"
    print("test_score_with_score_fn_simple: PASS")


def test_score_invalid_residue_returns_400():
    r = client.post("/v1/score", json={"sequence": "KLVXFFA"})
    assert r.status_code == 400, r.text
    detail = r.json()["detail"]
    assert "non-standard" in detail or "X" in detail
    print("test_score_invalid_residue_returns_400: PASS")


def test_score_unknown_score_fn_returns_400():
    r = client.post("/v1/score", json={"sequence": "KLVFFAE", "score_fn": "bogus"})
    assert r.status_code == 400, r.text
    print("test_score_unknown_score_fn_returns_400: PASS")


def test_score_empty_sequence_returns_400():
    r = client.post("/v1/score", json={"sequence": ""})
    assert r.status_code == 400, r.text
    print("test_score_empty_sequence_returns_400: PASS")


def test_score_lowercase_normalized():
    r = client.post("/v1/score", json={"sequence": "klvffae"})
    assert r.status_code == 200
    assert r.json()["sequence"] == "KLVFFAE"
    print("test_score_lowercase_normalized: PASS")


# ---------------------------------------------------------------------------
# /v1/mutate
# ---------------------------------------------------------------------------


def test_mutate_dutch_e22q_full_delta():
    abeta = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
    r = client.post("/v1/mutate", json={"sequence": abeta, "mutations": "E22Q"})
    assert r.status_code == 200, r.text
    data = r.json()
    # E22Q is the canonical clean capture: full Δ ~ +0.041, narrative
    # tag = hex_propensity_mild_softening.
    assert abs(data["full_delta"] - 0.0409) < 0.001, data["full_delta"]
    assert data["structural_diff"]["narrative_tag"] == "hex_propensity_mild_softening"
    assert data["max_hex_mt_seq"] == "LVFFAQ"
    print("test_mutate_dutch_e22q_full_delta: PASS")


def test_mutate_flemish_a21g_structural_dominant():
    abeta = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
    r = client.post("/v1/mutate", json={"sequence": abeta, "mutations": "A21G"})
    assert r.status_code == 200, r.text
    data = r.json()
    # A21G is the out-of-domain marker: full Δ negative, structural tag.
    assert data["full_delta"] < 0
    assert data["structural_diff"]["narrative_tag"] == "structural_mechanism_dominant"
    print("test_mutate_flemish_a21g_structural_dominant: PASS")


def test_mutate_multi_mutation():
    r = client.post(
        "/v1/mutate",
        json={"sequence": "KLVFFAE", "mutations": "F4A,V3I"},
    )
    assert r.status_code == 200, r.text
    data = r.json()
    assert data["mt_sequence"] == "KLIAFAE"
    assert len(data["mutations"]) == 2
    print("test_mutate_multi_mutation: PASS")


def test_mutate_wt_mismatch_returns_400():
    r = client.post(
        "/v1/mutate", json={"sequence": "KLVFFAE", "mutations": "A4F"},
    )
    assert r.status_code == 400, r.text
    print("test_mutate_wt_mismatch_returns_400: PASS")


def test_mutate_out_of_bounds_returns_400():
    r = client.post(
        "/v1/mutate", json={"sequence": "KLVFFAE", "mutations": "F99A"},
    )
    assert r.status_code == 400, r.text
    print("test_mutate_out_of_bounds_returns_400: PASS")


def test_mutate_bad_grammar_returns_400():
    r = client.post(
        "/v1/mutate", json={"sequence": "KLVFFAE", "mutations": "F4"},
    )
    assert r.status_code == 400, r.text
    print("test_mutate_bad_grammar_returns_400: PASS")


# ---------------------------------------------------------------------------
# /v1/structural-context
# ---------------------------------------------------------------------------


def test_structural_summary_only():
    r = client.post(
        "/v1/structural-context", json={"sequence": "KLVFFAEDVGSNKGAII"},
    )
    assert r.status_code == 200, r.text
    data = r.json()
    assert "summary" in data
    assert "diff" not in data
    s = data["summary"]
    assert s["sequence"] == "KLVFFAEDVGSNKGAII"
    assert len(s["classes"]) == 17
    print("test_structural_summary_only: PASS")


def test_structural_with_mutation_attaches_diff():
    abeta = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
    r = client.post(
        "/v1/structural-context",
        json={"sequence": abeta, "mutations": "A21G", "hex_delta": -0.025},
    )
    assert r.status_code == 200, r.text
    data = r.json()
    assert "diff" in data
    assert data["diff"]["risk_level"] == "high"
    assert data["diff"]["narrative_tag"] == "structural_mechanism_dominant"
    print("test_structural_with_mutation_attaches_diff: PASS")


def test_structural_invalid_residue_400():
    r = client.post("/v1/structural-context", json={"sequence": "KLVXFFA"})
    assert r.status_code == 400, r.text
    print("test_structural_invalid_residue_400: PASS")


# ---------------------------------------------------------------------------
# /v1/coaggregate
# ---------------------------------------------------------------------------


def test_coaggregate_abeta_alpha_synuclein_cross_seeding():
    abeta = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
    asyn = "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA"
    r = client.post(
        "/v1/coaggregate",
        json={"seq_a": abeta, "seq_b": asyn, "label_a": "abeta42", "label_b": "alpha_synuclein"},
    )
    assert r.status_code == 200, r.text
    data = r.json()
    assert data["narrative_tag"] == "cross_seeding_compatible"
    assert abs(data["max_similarity"] - 0.864) < 0.005
    assert data["n_compat_pairs"] == 5
    assert data["n_a_hotspots"] == 14
    assert data["n_b_hotspots"] == 17
    print("test_coaggregate_abeta_alpha_synuclein_cross_seeding: PASS")


def test_coaggregate_self_pair_perfect_similarity():
    abeta = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
    r = client.post(
        "/v1/coaggregate",
        json={"seq_a": abeta, "seq_b": abeta, "label_a": "a", "label_b": "a"},
    )
    assert r.status_code == 200, r.text
    data = r.json()
    assert data["max_similarity"] == 1.0
    assert data["narrative_tag"] == "cross_seeding_compatible"
    print("test_coaggregate_self_pair_perfect_similarity: PASS")


def test_coaggregate_invalid_residue_400():
    r = client.post(
        "/v1/coaggregate", json={"seq_a": "KLVXFFA", "seq_b": "KLVFFAE"},
    )
    assert r.status_code == 400, r.text
    print("test_coaggregate_invalid_residue_400: PASS")


def test_coaggregate_weight_overrides():
    abeta = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
    r = client.post(
        "/v1/coaggregate",
        json={"seq_a": abeta, "seq_b": abeta,
              "weight_class": 0.0, "weight_chemistry": 1.0, "weight_identity": 0.0},
    )
    assert r.status_code == 200, r.text
    data = r.json()
    assert data["weight_class"] == 0.0
    assert data["weight_chemistry"] == 1.0
    print("test_coaggregate_weight_overrides: PASS")


# ---------------------------------------------------------------------------
# /v1/visualize
# ---------------------------------------------------------------------------


def test_visualize_returns_png_bytes():
    r = client.post(
        "/v1/visualize", json={"sequence": "KLVFFAEDVGSNKGAII", "format": "png"},
    )
    assert r.status_code == 200, r.text
    assert r.headers["content-type"] == "image/png"
    # PNG signature: 89 50 4E 47 0D 0A 1A 0A.
    assert r.content[:8] == b"\x89PNG\r\n\x1a\n"
    assert len(r.content) > 1000
    print("test_visualize_returns_png_bytes: PASS")


def test_visualize_mutation_overlay():
    abeta = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
    r = client.post(
        "/v1/visualize",
        json={"sequence": abeta, "mutations": "E22Q", "z_impedance": True,
              "anchor_shading": True},
    )
    assert r.status_code == 200, r.text
    assert r.content[:8] == b"\x89PNG\r\n\x1a\n"
    print("test_visualize_mutation_overlay: PASS")


def test_visualize_too_short_returns_400():
    r = client.post("/v1/visualize", json={"sequence": "KLV", "format": "png"})
    assert r.status_code == 400, r.text
    print("test_visualize_too_short_returns_400: PASS")


def test_visualize_invalid_format_returns_400():
    r = client.post(
        "/v1/visualize", json={"sequence": "KLVFFAEDVGSNKGAII", "format": "bmp"},
    )
    assert r.status_code == 400, r.text
    print("test_visualize_invalid_format_returns_400: PASS")


# ---------------------------------------------------------------------------
# Validation surface (Pydantic + content-type).
# ---------------------------------------------------------------------------


def test_score_missing_sequence_returns_400():
    r = client.post("/v1/score", json={})
    assert r.status_code == 400, r.text
    print("test_score_missing_sequence_returns_400: PASS")


def test_score_get_method_not_allowed():
    r = client.get("/v1/score")
    assert r.status_code == 405
    print("test_score_get_method_not_allowed: PASS")


def test_cors_headers_present():
    r = client.options(
        "/v1/score",
        headers={"Origin": "https://example.com",
                 "Access-Control-Request-Method": "POST"},
    )
    # FastAPI CORSMiddleware echoes allow_origins=*.
    assert r.headers.get("access-control-allow-origin") == "*"
    print("test_cors_headers_present: PASS")


# ---------------------------------------------------------------------------
# Test runner.
# ---------------------------------------------------------------------------


def main() -> int:
    tests = [
        test_landing_page_renders,
        test_health_endpoint,
        test_version_endpoint,
        test_openapi_schema_served,
        test_docs_endpoint_renders,
        test_static_favicon_served,

        test_score_klvffae_above_threshold,
        test_score_with_score_fn_simple,
        test_score_invalid_residue_returns_400,
        test_score_unknown_score_fn_returns_400,
        test_score_empty_sequence_returns_400,
        test_score_lowercase_normalized,

        test_mutate_dutch_e22q_full_delta,
        test_mutate_flemish_a21g_structural_dominant,
        test_mutate_multi_mutation,
        test_mutate_wt_mismatch_returns_400,
        test_mutate_out_of_bounds_returns_400,
        test_mutate_bad_grammar_returns_400,

        test_structural_summary_only,
        test_structural_with_mutation_attaches_diff,
        test_structural_invalid_residue_400,

        test_coaggregate_abeta_alpha_synuclein_cross_seeding,
        test_coaggregate_self_pair_perfect_similarity,
        test_coaggregate_invalid_residue_400,
        test_coaggregate_weight_overrides,

        test_visualize_returns_png_bytes,
        test_visualize_mutation_overlay,
        test_visualize_too_short_returns_400,
        test_visualize_invalid_format_returns_400,

        test_score_missing_sequence_returns_400,
        test_score_get_method_not_allowed,
        test_cors_headers_present,
    ]

    failed = 0
    for t in tests:
        try:
            t()
        except AssertionError as e:
            print(f"{t.__name__}: FAIL -- {e}")
            failed += 1
        except Exception as e:
            print(f"{t.__name__}: ERROR -- {type(e).__name__}: {e}")
            failed += 1

    total = len(tests)
    print(f"\n{total - failed}/{total} passed")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
