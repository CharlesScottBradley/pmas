"""Unit tests for tools/coaggregation_scorer.py."""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tools.coaggregation_scorer import (
    COMPAT_PAIR_THRESHOLD,
    CROSS_SEEDING_THRESHOLD,
    HexHotspot,
    MIXED_LOW_THRESHOLD,
    NARRATIVE_CROSS_SEEDING,
    NARRATIVE_HOMOTYPIC_A,
    NARRATIVE_HOMOTYPIC_B,
    NARRATIVE_LOW,
    NARRATIVE_MIXED,
    NARRATIVE_SINGLE_A,
    NARRATIVE_SINGLE_B,
    NARRATIVE_UNLIKELY,
    WEIGHT_CHEMISTRY,
    WEIGHT_CLASS,
    WEIGHT_IDENTITY,
    chemistry_similarity,
    class_match,
    compare_pair,
    find_hotspots,
    format_human_report,
    hex_pair_similarity,
    narrative_tag,
    residue_identity,
)
from tools.score_engine import load_parameters

PARAMS = load_parameters()

ABETA42 = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
SYNUCLEIN = (
    "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTK"
    "EQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDP"
    "DNEAYEMPSEEGYQDYEPEA"
)
TAU_2N4R = (
    "MAEPRQEFEVMEDHAGTYGLGDRKDQGGYTMHQDQEGDTDAGLKESPLQTPTEDGSEEPG"
    "SETSDAKSTPTAEDVTAPLVDEGAPGKQAAAQPHTEIPEGTTAEEAGIGDTPSLEDEAAG"
    "HVTQARMVSKSKDGTGSDDKKAKGADGKTKIATPRGAAPPGQKGQANATRIPAKTPPAPK"
    "TPPSSGEPPKSGDRSGYSSPGSPGTPGSRSRTPSLPTPPTREPKKVAVVRTPPKSPSSAK"
    "SRLQTAPVPMPDLKNVKSKIGSTENLKHQPGGGKVQIINKKLDLSNVQSKCGSKDNIKHV"
    "PGGGSVQIVYKPVDLSKVTSKCGSLGNIHHKPGGGQVEVKSEKLDFKDRVQSKIGSLDNI"
    "THVPGGGNKKIETHKLTFRENAKAKTDHGAEIVYKSPVVSGDTSPRHLSNVSSTGSIDMV"
    "DSPQLATLADEVSASLAKQGL"
)
IAPP = "KCNTATCATQRLANFLVHSSNNFGAILSSTNVGSNT"
LYSOZYME_D67H = (
    "KVFERCELARTLKRLGMDGYRGISLANWMCLAKWESGYNTRATNYNAGDRSTDYGIFQIN"
    "SRYWCNHGKTPGAVNACHLSCSALLQDNIADAVACAKRVVRDPQGIRAWVAWRNRCQNRD"
    "VRQYVQGCGV"
)
UBIQUITIN = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"
POLY_Q_PRE = "MATLEKLMKAFESLKSF"
POLY_Q_POST = "PPPPPPPPPPPQLPQPPPQAQPLLPQPQPPPPPPPPPPGPAVAEEPLHRPKK"


def _run(name, fn):
    try:
        fn()
        print(f"{name}: PASS")
        return True
    except AssertionError as e:
        print(f"{name}: FAIL - {e}")
        return False
    except Exception as e:
        print(f"{name}: ERROR - {type(e).__name__}: {e}")
        return False


# ---------------------------------------------------------------------------
# Primitives.
# ---------------------------------------------------------------------------


def test_class_match_identity():
    assert class_match("KLVFFA", "KLVFFA") == 1.0


def test_class_match_no_overlap():
    # Compare an all-charged hex (ALPHA class) with an all-glycine hex (BREAK).
    assert class_match("EEEEEE", "GGGGGG") == 0.0


def test_class_match_partial():
    cm = class_match("KLVFFA", "QKLVFF")
    # K-Q (ALPHA-CAP), L-K (ALPHA-ALPHA), V-L (BETA-ALPHA), F-V (BETA-BETA),
    # F-F (BETA-BETA), A-F (ALPHA-BETA) -> 3 of 6 = 0.5
    assert abs(cm - 0.5) < 1e-9, cm


def test_class_match_length_mismatch_raises():
    try:
        class_match("KLVFFA", "KLVFF")
    except ValueError:
        return
    raise AssertionError("expected ValueError on length mismatch")


def test_residue_identity():
    assert residue_identity("KLVFFA", "KLVFFA") == 1.0
    assert residue_identity("KLVFFA", "QQQQQQ") == 0.0
    # KLVFFA vs KLAAAC: K, L match; A in pos 6 of WT is not C in MT.
    assert abs(residue_identity("KLVFFA", "KLAAAC") - 2 / 6) < 1e-9


def test_residue_identity_length_mismatch_raises():
    try:
        residue_identity("KLVFFA", "KLVFF")
    except ValueError:
        return
    raise AssertionError("expected ValueError on length mismatch")


def test_chemistry_similarity_identity():
    comps = {
        "mean_beta_propensity": 1.0,
        "mean_hydrophobicity": 5.0,
        "fraction_charged": 0.0,
        "fraction_interior_G": 0.0,
        "fraction_interior_P": 0.0,
    }
    assert chemistry_similarity(comps, comps) == 1.0


def test_chemistry_similarity_far():
    a = {"mean_beta_propensity": 1.0, "mean_hydrophobicity": 5.0,
         "fraction_charged": 0.0, "fraction_interior_G": 0.0,
         "fraction_interior_P": 0.0}
    b = {"mean_beta_propensity": 0.5, "mean_hydrophobicity": 0.5,
         "fraction_charged": 1.0, "fraction_interior_G": 0.0,
         "fraction_interior_P": 0.0}
    sim = chemistry_similarity(a, b)
    # Distance is sqrt(0.25 + 20.25 + 1.0) = sqrt(21.5) ~= 4.64.
    # max_d = 15 -> sim ~= 0.69.
    assert 0.6 < sim < 0.75, sim


# ---------------------------------------------------------------------------
# Hotspot enumeration.
# ---------------------------------------------------------------------------


def test_find_hotspots_abeta_above_threshold():
    hot = find_hotspots(ABETA42, PARAMS, label="abeta42")
    assert len(hot) >= 10, f"expected >= 10 Aβ hotspots, got {len(hot)}"
    # All should be HexHotspot instances with score >= threshold.
    for h in hot:
        assert h.label == "abeta42"
        assert h.score >= 1.686
        assert len(h.hex_seq) == 6
        assert h.position >= 1


def test_find_hotspots_short_sequence_returns_empty():
    hot = find_hotspots("KLVFF", PARAMS)
    assert hot == []


def test_find_hotspots_hexamer_klvffa():
    hot = find_hotspots("KLVFFA", PARAMS, label="klvffa")
    assert len(hot) == 1
    assert hot[0].hex_seq == "KLVFFA"


def test_find_hotspots_invalid_residue_raises():
    try:
        find_hotspots("KLVFFAX", PARAMS)
    except ValueError:
        return
    raise AssertionError("expected ValueError on invalid residue")


def test_find_hotspots_polyq_returns_empty():
    polyq42 = POLY_Q_PRE + ("Q" * 42) + POLY_Q_POST
    hot = find_hotspots(polyq42, PARAMS, label="polyq42")
    assert hot == [], f"expected zero polyQ hotspots, got {len(hot)}"


# ---------------------------------------------------------------------------
# Pair similarity.
# ---------------------------------------------------------------------------


def test_pair_similarity_identical_hotspot():
    hot = find_hotspots(ABETA42, PARAMS, label="A")
    pair = hex_pair_similarity(hot[0], hot[0])
    assert pair.similarity == 1.0
    assert pair.class_match == 1.0
    assert pair.chemistry_similarity == 1.0
    assert pair.residue_identity == 1.0
    assert pair.is_compatible


def test_pair_similarity_weights_sum():
    a = HexHotspot(
        label="a", position=1, hex_seq="KLVFFA", score=2.0,
        components={"mean_beta_propensity": 1.0, "mean_hydrophobicity": 5.0,
                    "fraction_charged": 0.0, "fraction_interior_G": 0.0,
                    "fraction_interior_P": 0.0},
    )
    b = HexHotspot(
        label="b", position=1, hex_seq="KLVFFA", score=2.0,
        components=a.components,
    )
    pair = hex_pair_similarity(a, b, weight_class=0.5,
                               weight_chemistry=0.4, weight_identity=0.1)
    # Identical hexes: cm=1, chem=1, id=1 -> sim = 1.0.
    assert abs(pair.similarity - 1.0) < 1e-9


# ---------------------------------------------------------------------------
# Validation panel: full pair comparisons.
# ---------------------------------------------------------------------------


def test_panel_self_pair_is_cross_seeding():
    rep = compare_pair(ABETA42, ABETA42, label_a="abeta42", label_b="abeta42",
                       params=PARAMS)
    assert rep.narrative_tag == NARRATIVE_CROSS_SEEDING
    assert rep.max_similarity == 1.0
    assert rep.n_compat_pairs >= 1


def test_panel_abeta_synuclein_cross_seeding():
    rep = compare_pair(ABETA42, SYNUCLEIN,
                       label_a="abeta42", label_b="alpha_synuclein",
                       params=PARAMS)
    assert rep.narrative_tag == NARRATIVE_CROSS_SEEDING
    assert rep.max_similarity >= CROSS_SEEDING_THRESHOLD
    assert rep.n_compat_pairs >= 1


def test_panel_abeta_tau_mixed():
    rep = compare_pair(ABETA42, TAU_2N4R,
                       label_a="abeta42", label_b="tau_2N4R",
                       params=PARAMS)
    assert rep.narrative_tag == NARRATIVE_MIXED
    assert MIXED_LOW_THRESHOLD <= rep.max_similarity < CROSS_SEEDING_THRESHOLD


def test_panel_synuclein_tau_mixed():
    rep = compare_pair(SYNUCLEIN, TAU_2N4R,
                       label_a="alpha_synuclein", label_b="tau_2N4R",
                       params=PARAMS)
    # Both have many hotspots; max sim falls just under 0.85.
    assert rep.narrative_tag == NARRATIVE_MIXED


def test_panel_abeta_iapp_mixed_or_low():
    rep = compare_pair(ABETA42, IAPP,
                       label_a="abeta42", label_b="iapp", params=PARAMS)
    # Both have hotspots; chemistry differs enough that we land in mixed
    # or low band depending on exact threshold values.
    assert rep.narrative_tag in (NARRATIVE_MIXED, NARRATIVE_LOW)


def test_panel_abeta_lysozyme_globular_boundary():
    rep = compare_pair(ABETA42, LYSOZYME_D67H,
                       label_a="abeta42", label_b="lysozyme",
                       params=PARAMS)
    # Globular protein hex hotspots register in the chemistry signal.
    # Tag should NOT be cross_seeding_compatible (false positive) but may
    # be mixed because the chemistry is genuinely similar.
    assert rep.narrative_tag != NARRATIVE_CROSS_SEEDING
    assert rep.narrative_tag in (NARRATIVE_MIXED, NARRATIVE_LOW)


def test_panel_ubiquitin_lysozyme_boundary():
    rep = compare_pair(UBIQUITIN, LYSOZYME_D67H,
                       label_a="ubiquitin", label_b="lysozyme",
                       params=PARAMS)
    # Both globular non-amyloids; tag should not be cross_seeding_compatible.
    assert rep.narrative_tag != NARRATIVE_CROSS_SEEDING


def test_panel_polyq_self_unlikely():
    polyq42 = POLY_Q_PRE + ("Q" * 42) + POLY_Q_POST
    rep = compare_pair(polyq42, polyq42, label_a="polyq42", label_b="polyq42",
                       params=PARAMS)
    assert rep.narrative_tag == NARRATIVE_UNLIKELY
    assert rep.n_a_hotspots == 0
    assert rep.n_b_hotspots == 0
    assert rep.n_pairs == 0


def test_panel_abeta_polyq_single_template_a():
    polyq42 = POLY_Q_PRE + ("Q" * 42) + POLY_Q_POST
    rep = compare_pair(ABETA42, polyq42, label_a="abeta42", label_b="polyq42",
                       params=PARAMS)
    assert rep.narrative_tag == NARRATIVE_SINGLE_A
    assert rep.n_a_hotspots > 0
    assert rep.n_b_hotspots == 0


def test_panel_polyq_abeta_single_template_b():
    polyq42 = POLY_Q_PRE + ("Q" * 42) + POLY_Q_POST
    rep = compare_pair(polyq42, ABETA42, label_a="polyq42", label_b="abeta42",
                       params=PARAMS)
    assert rep.narrative_tag == NARRATIVE_SINGLE_B
    assert rep.n_a_hotspots == 0
    assert rep.n_b_hotspots > 0


# ---------------------------------------------------------------------------
# Asymmetric scores.
# ---------------------------------------------------------------------------


def test_asymmetric_scores_self_pair_equals_one():
    rep = compare_pair(ABETA42, ABETA42, params=PARAMS)
    assert abs(rep.score_a_to_b - 1.0) < 1e-9
    assert abs(rep.score_b_to_a - 1.0) < 1e-9


def test_asymmetric_scores_zero_when_substrate_empty():
    polyq42 = POLY_Q_PRE + ("Q" * 42) + POLY_Q_POST
    rep = compare_pair(ABETA42, polyq42, params=PARAMS)
    # No B hotspots: A->B score (B is substrate) is zero.
    assert rep.score_a_to_b == 0.0


# ---------------------------------------------------------------------------
# Narrative classification matrix.
# ---------------------------------------------------------------------------


def _make_report_stub(n_a, n_b, max_sim, n_compat=0):
    from tools.coaggregation_scorer import CoaggregationReport
    return CoaggregationReport(
        seq_a="X", seq_b="X", label_a="a", label_b="b",
        score_fn="amyloid_v1", hex_threshold=1.686,
        weight_class=WEIGHT_CLASS, weight_chemistry=WEIGHT_CHEMISTRY,
        weight_identity=WEIGHT_IDENTITY, compat_threshold=COMPAT_PAIR_THRESHOLD,
        n_a_hotspots=n_a, n_b_hotspots=n_b,
        max_similarity=max_sim, n_compat_pairs=n_compat,
    )


def test_narrative_unlikely_when_neither_hotspots():
    rep = _make_report_stub(0, 0, 0.0, 0)
    tag, _ = narrative_tag(rep)
    assert tag == NARRATIVE_UNLIKELY


def test_narrative_single_template_a():
    rep = _make_report_stub(5, 0, 0.0, 0)
    tag, _ = narrative_tag(rep)
    assert tag == NARRATIVE_SINGLE_A


def test_narrative_single_template_b():
    rep = _make_report_stub(0, 5, 0.0, 0)
    tag, _ = narrative_tag(rep)
    assert tag == NARRATIVE_SINGLE_B


def test_narrative_cross_seeding_at_threshold():
    rep = _make_report_stub(3, 3, 0.90, 1)
    tag, _ = narrative_tag(rep)
    assert tag == NARRATIVE_CROSS_SEEDING


def test_narrative_cross_seeding_requires_compat_pair():
    # Even max sim >= 0.85 needs n_compat_pairs >= 1; if zero, falls to mixed.
    rep = _make_report_stub(3, 3, 0.90, 0)
    tag, _ = narrative_tag(rep)
    assert tag == NARRATIVE_MIXED


def test_narrative_mixed_band():
    rep = _make_report_stub(3, 3, 0.75, 1)
    tag, _ = narrative_tag(rep)
    assert tag == NARRATIVE_MIXED


def test_narrative_low_band():
    rep = _make_report_stub(3, 3, 0.40, 0)
    tag, _ = narrative_tag(rep)
    assert tag == NARRATIVE_LOW


def test_narrative_homotypic_dominant_a():
    # n_a >> n_b, max sim below cross-seeding threshold.
    rep = _make_report_stub(20, 5, 0.70, 1)
    tag, _ = narrative_tag(rep)
    assert tag == NARRATIVE_HOMOTYPIC_A


def test_narrative_homotypic_dominant_b():
    rep = _make_report_stub(5, 20, 0.70, 1)
    tag, _ = narrative_tag(rep)
    assert tag == NARRATIVE_HOMOTYPIC_B


# ---------------------------------------------------------------------------
# Format and JSON.
# ---------------------------------------------------------------------------


def test_format_human_report_self_pair():
    rep = compare_pair(ABETA42, ABETA42, label_a="abeta", label_b="abeta",
                       params=PARAMS)
    text = format_human_report(rep)
    assert "PMAS co-aggregation scorer" in text
    assert "Sequence A:" in text
    assert "Hotspot counts" in text
    assert "max similarity:            1.0000" in text
    assert "Narrative tag:" in text
    assert "cross_seeding_compatible" in text
    assert "accessibility" in text   # disclosure note present


def test_format_human_report_unlikely_pair():
    polyq42 = POLY_Q_PRE + ("Q" * 42) + POLY_Q_POST
    rep = compare_pair(polyq42, polyq42, params=PARAMS)
    text = format_human_report(rep)
    assert "unlikely_pair" in text
    assert "Hotspot counts" in text


def test_to_dict_json_serialisable():
    rep = compare_pair(ABETA42, IAPP, params=PARAMS)
    d = rep.to_dict()
    out = json.dumps(d, indent=2)
    parsed = json.loads(out)
    assert parsed["narrative_tag"] == rep.narrative_tag
    assert parsed["n_a_hotspots"] == rep.n_a_hotspots
    assert parsed["n_b_hotspots"] == rep.n_b_hotspots


# ---------------------------------------------------------------------------
# CLI smoke.
# ---------------------------------------------------------------------------


def test_cli_positional_args():
    cmd = [
        "/usr/bin/python3", "tools/coaggregation_scorer.py",
        ABETA42, "KLVFFAEDVGSNKGAII",
    ]
    out = subprocess.run(cmd, cwd=str(REPO_ROOT), capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    assert "Narrative tag:" in out.stdout


def test_cli_json_output():
    cmd = [
        "/usr/bin/python3", "tools/coaggregation_scorer.py",
        ABETA42, KLVFFA_HEX := "KLVFFA",
        "--json",
    ]
    out = subprocess.run(cmd, cwd=str(REPO_ROOT), capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    data = json.loads(out.stdout)
    assert "narrative_tag" in data
    assert "max_similarity" in data
    assert data["label_a"] == "seq_a"
    assert data["label_b"] == "seq_b"


def test_cli_label_overrides():
    cmd = [
        "/usr/bin/python3", "tools/coaggregation_scorer.py",
        ABETA42, ABETA42,
        "--label-a", "abeta", "--label-b", "abeta_clone",
        "--json",
    ]
    out = subprocess.run(cmd, cwd=str(REPO_ROOT), capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    data = json.loads(out.stdout)
    assert data["label_a"] == "abeta"
    assert data["label_b"] == "abeta_clone"


def test_cli_fasta_pair_input():
    fasta_text = (
        f">abeta42\n{ABETA42}\n"
        f">iapp\n{IAPP}\n"
    )
    with tempfile.NamedTemporaryFile(mode="w", suffix=".fasta", delete=False) as f:
        f.write(fasta_text)
        fasta_path = f.name
    try:
        cmd = [
            "/usr/bin/python3", "tools/coaggregation_scorer.py",
            "--fasta-pair", fasta_path, "--json",
        ]
        out = subprocess.run(cmd, cwd=str(REPO_ROOT), capture_output=True, text=True)
        assert out.returncode == 0, out.stderr
        data = json.loads(out.stdout)
        assert data["label_a"] == "abeta42"
        assert data["label_b"] == "iapp"
    finally:
        os.unlink(fasta_path)


def test_cli_missing_args_errors():
    cmd = ["/usr/bin/python3", "tools/coaggregation_scorer.py"]
    out = subprocess.run(cmd, cwd=str(REPO_ROOT), capture_output=True, text=True)
    assert out.returncode != 0


def test_cli_invalid_residue_errors():
    cmd = [
        "/usr/bin/python3", "tools/coaggregation_scorer.py",
        ABETA42, "KLVFFAX",
    ]
    out = subprocess.run(cmd, cwd=str(REPO_ROOT), capture_output=True, text=True)
    assert out.returncode != 0
    assert "non-standard" in (out.stderr + out.stdout)


# ---------------------------------------------------------------------------
# Test runner.
# ---------------------------------------------------------------------------


def main() -> int:
    tests = [
        test_class_match_identity,
        test_class_match_no_overlap,
        test_class_match_partial,
        test_class_match_length_mismatch_raises,
        test_residue_identity,
        test_residue_identity_length_mismatch_raises,
        test_chemistry_similarity_identity,
        test_chemistry_similarity_far,
        test_find_hotspots_abeta_above_threshold,
        test_find_hotspots_short_sequence_returns_empty,
        test_find_hotspots_hexamer_klvffa,
        test_find_hotspots_invalid_residue_raises,
        test_find_hotspots_polyq_returns_empty,
        test_pair_similarity_identical_hotspot,
        test_pair_similarity_weights_sum,
        test_panel_self_pair_is_cross_seeding,
        test_panel_abeta_synuclein_cross_seeding,
        test_panel_abeta_tau_mixed,
        test_panel_synuclein_tau_mixed,
        test_panel_abeta_iapp_mixed_or_low,
        test_panel_abeta_lysozyme_globular_boundary,
        test_panel_ubiquitin_lysozyme_boundary,
        test_panel_polyq_self_unlikely,
        test_panel_abeta_polyq_single_template_a,
        test_panel_polyq_abeta_single_template_b,
        test_asymmetric_scores_self_pair_equals_one,
        test_asymmetric_scores_zero_when_substrate_empty,
        test_narrative_unlikely_when_neither_hotspots,
        test_narrative_single_template_a,
        test_narrative_single_template_b,
        test_narrative_cross_seeding_at_threshold,
        test_narrative_cross_seeding_requires_compat_pair,
        test_narrative_mixed_band,
        test_narrative_low_band,
        test_narrative_homotypic_dominant_a,
        test_narrative_homotypic_dominant_b,
        test_format_human_report_self_pair,
        test_format_human_report_unlikely_pair,
        test_to_dict_json_serialisable,
        test_cli_positional_args,
        test_cli_json_output,
        test_cli_label_overrides,
        test_cli_fasta_pair_input,
        test_cli_missing_args_errors,
        test_cli_invalid_residue_errors,
    ]
    passed = 0
    for t in tests:
        if _run(t.__name__, t):
            passed += 1
    total = len(tests)
    print()
    print(f"{passed}/{total} passed")
    return 0 if passed == total else 1


if __name__ == "__main__":
    sys.exit(main())
