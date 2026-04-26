"""
Unit tests for PMAS structural_context.

Covers:
- residue_preference table for all 20 standard residues plus error paths.
- per_residue_z lookup and Z_TABLE coverage.
- z_breaks at known stiffness jumps and homopolymer null cases.
- anchor_clusters detection for Cβ-branched / aromatic / thiol windows.
- structural_summary roundtrip and invalid input handling.
- _classify_flip across the seven flip-kind labels.
- _risk_level for high / medium / low cases.
- mutation_structural_diff on the six canonical disease mutations
  (E22Q, E22G, E22K Italian; A21G Flemish; A53T PD; S20G IAPP).
- narrative_tag on the same six mutations plus boundary cases.
- format_structural_section human-readable output.
- to_dict JSON serializability.
- CLI: summary-only, mutation+JSON, malformed-mutation error.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tools.structural_context import (  # noqa: E402
    BETA_ANCHORS,
    CLASS_ALPHA,
    CLASS_BETA,
    CLASS_BREAK,
    CLASS_CAP,
    CLASS_EITHER,
    CLASS_LABELS,
    DEFAULT_HEX_DELTA_EPS,
    NARRATIVE_HEX_DOMINANT,
    NARRATIVE_HEX_MILD,
    NARRATIVE_MIXED,
    NARRATIVE_NEGATIVE_HEX,
    NARRATIVE_NO_SIGNAL,
    NARRATIVE_STRUCTURAL_DOMINANT,
    NARRATIVE_STRUCTURAL_SOFTENING,
    StructuralDiff,
    StructuralFlip,
    StructuralSummary,
    Z_TABLE,
    _classify_flip,
    _risk_level,
    anchor_clusters,
    attach_narrative,
    format_structural_section,
    mutation_structural_diff,
    narrative_tag,
    per_residue_classes,
    per_residue_z,
    residue_preference,
    structural_summary,
    z_breaks,
)


# ---------------------------------------------------------------------------
# Canonical sequences (mirrors test_mutation_scorer.py).
# ---------------------------------------------------------------------------

ABETA42 = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
ALPHA_SYN = (
    "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA"
)
IAPP_MATURE = "KCNTATCATQRLANFLVHSSNNFGAILSSTNVGSNTY"


# ---------------------------------------------------------------------------
# residue_preference + Z table.
# ---------------------------------------------------------------------------

EXPECTED_CLASS = {
    # ALPHA: charged + linear hydrophobic
    "D": CLASS_ALPHA, "E": CLASS_ALPHA, "K": CLASS_ALPHA, "R": CLASS_ALPHA,
    "A": CLASS_ALPHA, "L": CLASS_ALPHA, "M": CLASS_ALPHA,
    # BETA: Cβ-branched + aromatic + thiol
    "V": CLASS_BETA, "I": CLASS_BETA, "T": CLASS_BETA,
    "F": CLASS_BETA, "Y": CLASS_BETA, "W": CLASS_BETA,
    "C": CLASS_BETA,
    # CAP: small polar
    "N": CLASS_CAP, "S": CLASS_CAP, "Q": CLASS_CAP,
    # BREAK
    "G": CLASS_BREAK, "P": CLASS_BREAK,
    # EITHER
    "H": CLASS_EITHER,
}


def test_residue_preference_all_twenty() -> None:
    for aa, cls in EXPECTED_CLASS.items():
        got = residue_preference(aa)
        assert got == cls, f"{aa}: expected {cls}, got {got}"
    print(f"test_residue_preference_all_twenty: PASS (20/20 classes match)")


def test_residue_preference_lowercase_normalized() -> None:
    assert residue_preference("g") == CLASS_BREAK
    assert residue_preference("a") == CLASS_ALPHA
    assert residue_preference("v") == CLASS_BETA
    print("test_residue_preference_lowercase_normalized: PASS")


def test_residue_preference_invalid_raises() -> None:
    try:
        residue_preference("X")
    except ValueError as e:
        assert "non-standard" in str(e).lower() or "unknown" in str(e).lower()
        print(f"test_residue_preference_invalid_raises: PASS ({e})")
        return
    raise AssertionError("expected ValueError for non-standard residue")


def test_residue_preference_multiletter_raises() -> None:
    try:
        residue_preference("GG")
    except ValueError as e:
        assert "single" in str(e).lower()
        print(f"test_residue_preference_multiletter_raises: PASS ({e})")
        return
    raise AssertionError("expected ValueError for multi-letter input")


def test_per_residue_classes_sequence() -> None:
    seq = "GAVE"  # G=BREAK, A=ALPHA, V=BETA, E=ALPHA
    got = per_residue_classes(seq)
    assert got == [CLASS_BREAK, CLASS_ALPHA, CLASS_BETA, CLASS_ALPHA], got
    print(f"test_per_residue_classes_sequence: PASS ({got})")


def test_z_table_covers_twenty() -> None:
    assert set(Z_TABLE.keys()) == set("ACDEFGHIKLMNPQRSTVWY")
    assert all(v > 0.0 for v in Z_TABLE.values())
    print(f"test_z_table_covers_twenty: PASS (20/20 entries, min {min(Z_TABLE.values())}, "
          f"max {max(Z_TABLE.values())})")


def test_per_residue_z_lookup_matches_table() -> None:
    seq = "GAVF"
    got = per_residue_z(seq)
    expected = [Z_TABLE["G"], Z_TABLE["A"], Z_TABLE["V"], Z_TABLE["F"]]
    assert got == expected, (got, expected)
    print("test_per_residue_z_lookup_matches_table: PASS")


def test_per_residue_z_invalid_raises() -> None:
    try:
        per_residue_z("XAA")
    except ValueError as e:
        assert "non-standard" in str(e).lower()
        print(f"test_per_residue_z_invalid_raises: PASS ({e})")
        return
    raise AssertionError("expected ValueError on invalid residue")


# ---------------------------------------------------------------------------
# z_breaks.
# ---------------------------------------------------------------------------


def test_z_breaks_homopolymer_has_no_breaks() -> None:
    assert z_breaks("AAAAAA") == []
    assert z_breaks("VVVVVV") == []
    print("test_z_breaks_homopolymer_has_no_breaks: PASS")


def test_z_breaks_glycine_to_tryptophan_is_break() -> None:
    """G (Z=4.14) -> W (Z=13.97) gives |Gamma|^2 ~= ((4.14-13.97)/(4.14+13.97))^2 ~= 0.295.
    That sits well above the 0.20 default threshold."""
    breaks = z_breaks("GW")
    assert breaks == [1], breaks
    print(f"test_z_breaks_glycine_to_tryptophan_is_break: PASS (breaks={breaks})")


def test_z_breaks_glycine_to_alanine_is_not_break_at_default() -> None:
    """G (4.14) -> A (8.43): |Gamma|^2 = ((4.14-8.43)/(4.14+8.43))^2 = 0.116, below 0.20."""
    breaks = z_breaks("GA")
    assert breaks == [], breaks
    print(f"test_z_breaks_glycine_to_alanine_is_not_break_at_default: PASS (breaks={breaks})")


def test_z_breaks_threshold_lowering_creates_breaks() -> None:
    """Lowering the threshold should add breaks at GA boundaries."""
    breaks_low = z_breaks("GA", threshold=0.05)
    assert breaks_low == [1], breaks_low
    print(f"test_z_breaks_threshold_lowering_creates_breaks: PASS")


def test_z_breaks_returns_one_indexed_pair_position() -> None:
    """A break at position p means the residue at p and the residue at p+1
    differ by more than the threshold."""
    seq = "AAGW"   # break between G(pos3) and W(pos4)
    breaks = z_breaks(seq)
    assert breaks == [3], breaks
    print(f"test_z_breaks_returns_one_indexed_pair_position: PASS")


# ---------------------------------------------------------------------------
# anchor_clusters.
# ---------------------------------------------------------------------------


def test_anchor_clusters_three_cb_branched_in_window() -> None:
    """VVT contains 3 anchors (V, V, T) within 3 residues; cluster covers 1..3."""
    out = anchor_clusters("VVTAAA")
    assert out == [1, 2, 3], out
    print(f"test_anchor_clusters_three_cb_branched_in_window: PASS")


def test_anchor_clusters_aromatic_window() -> None:
    """FYW: three aromatics in three residues."""
    out = anchor_clusters("FYWAAA")
    assert out == [1, 2, 3], out
    print(f"test_anchor_clusters_aromatic_window: PASS")


def test_anchor_clusters_no_anchors_returns_empty() -> None:
    """KLA M G: no Cβ-branched, aromatic, or thiol residues."""
    out = anchor_clusters("KLAMGE")
    assert out == [], out
    print(f"test_anchor_clusters_no_anchors_returns_empty: PASS")


def test_anchor_clusters_window_too_wide_no_cluster() -> None:
    """Three anchors separated by more than `window` residues: no cluster.
    V then 9 non-anchor then V then 9 non-anchor then V — no cluster."""
    seq = "VAAAAAAAAVAAAAAAAAV"   # anchors at zero-indexed 0, 9, 18; gap > 7
    out = anchor_clusters(seq)
    assert out == [], out
    print(f"test_anchor_clusters_window_too_wide_no_cluster: PASS")


def test_anchor_clusters_aromatic_set_used() -> None:
    """Cysteine is a beta anchor; CCC qualifies."""
    out = anchor_clusters("CCCAAA")
    assert out == [1, 2, 3], out
    print(f"test_anchor_clusters_aromatic_set_used: PASS")


def test_beta_anchors_set_membership() -> None:
    """Sanity check on the beta-anchor membership constants."""
    assert BETA_ANCHORS == frozenset({"V", "I", "T", "F", "Y", "W", "C"})
    print("test_beta_anchors_set_membership: PASS")


# ---------------------------------------------------------------------------
# structural_summary.
# ---------------------------------------------------------------------------


def test_structural_summary_roundtrip() -> None:
    summary = structural_summary("KLVFFAE")
    assert summary.sequence == "KLVFFAE"
    assert summary.classes == [
        CLASS_ALPHA, CLASS_ALPHA, CLASS_BETA,
        CLASS_BETA, CLASS_BETA, CLASS_ALPHA, CLASS_ALPHA,
    ]
    assert len(summary.z_values) == 7
    print(f"test_structural_summary_roundtrip: PASS "
          f"(breaks={summary.z_break_positions}, clusters={summary.anchor_cluster_positions})")


def test_structural_summary_invalid_residue_raises() -> None:
    try:
        structural_summary("KLVFXFAE")
    except ValueError as e:
        assert "non-standard" in str(e).lower()
        print(f"test_structural_summary_invalid_residue_raises: PASS ({e})")
        return
    raise AssertionError("expected ValueError")


def test_structural_summary_empty_raises() -> None:
    try:
        structural_summary("")
    except ValueError as e:
        assert "empty" in str(e).lower()
        print(f"test_structural_summary_empty_raises: PASS ({e})")
        return
    raise AssertionError("expected ValueError on empty input")


def test_structural_summary_to_dict() -> None:
    s = structural_summary("KLVFFAE")
    d = s.to_dict()
    blob = json.dumps(d)
    assert isinstance(blob, str)
    assert "sequence" in d and "classes" in d and "z_values" in d
    assert d["sequence"] == "KLVFFAE"
    print("test_structural_summary_to_dict: PASS")


# ---------------------------------------------------------------------------
# Flip classification.
# ---------------------------------------------------------------------------


def test_classify_flip_none_for_same_class() -> None:
    assert _classify_flip(CLASS_ALPHA, CLASS_ALPHA) == "none"
    assert _classify_flip(CLASS_BETA, CLASS_BETA) == "none"
    print("test_classify_flip_none_for_same_class: PASS")


def test_classify_flip_break_intro() -> None:
    assert _classify_flip(CLASS_ALPHA, CLASS_BREAK) == "break_intro"
    assert _classify_flip(CLASS_BETA, CLASS_BREAK) == "break_intro"
    assert _classify_flip(CLASS_CAP, CLASS_BREAK) == "break_intro"
    print("test_classify_flip_break_intro: PASS")


def test_classify_flip_break_remove() -> None:
    assert _classify_flip(CLASS_BREAK, CLASS_ALPHA) == "break_remove"
    assert _classify_flip(CLASS_BREAK, CLASS_BETA) == "break_remove"
    print("test_classify_flip_break_remove: PASS")


def test_classify_flip_ab_flip() -> None:
    assert _classify_flip(CLASS_ALPHA, CLASS_BETA) == "ab_flip"
    assert _classify_flip(CLASS_BETA, CLASS_ALPHA) == "ab_flip"
    print("test_classify_flip_ab_flip: PASS")


def test_classify_flip_softening() -> None:
    assert _classify_flip(CLASS_ALPHA, CLASS_CAP) == "softening"
    assert _classify_flip(CLASS_CAP, CLASS_BETA) == "softening"
    print("test_classify_flip_softening: PASS")


def test_classify_flip_either_paths() -> None:
    assert _classify_flip(CLASS_EITHER, CLASS_ALPHA) == "either"
    assert _classify_flip(CLASS_BETA, CLASS_EITHER) == "either"
    print("test_classify_flip_either_paths: PASS")


# ---------------------------------------------------------------------------
# Risk level.
# ---------------------------------------------------------------------------


def _flip(pos, wt, mt, wc, mc, kind):
    return StructuralFlip(position=pos, wt_residue=wt, mt_residue=mt,
                          wt_class=wc, mt_class=mc, flip_kind=kind)


def test_risk_level_high_for_break_intro() -> None:
    flips = [_flip(22, "E", "G", CLASS_ALPHA, CLASS_BREAK, "break_intro")]
    assert _risk_level(flips) == "high"
    print("test_risk_level_high_for_break_intro: PASS")


def test_risk_level_high_for_ab_flip() -> None:
    flips = [_flip(53, "A", "T", CLASS_ALPHA, CLASS_BETA, "ab_flip")]
    assert _risk_level(flips) == "high"
    print("test_risk_level_high_for_ab_flip: PASS")


def test_risk_level_medium_for_softening() -> None:
    flips = [_flip(22, "E", "Q", CLASS_ALPHA, CLASS_CAP, "softening")]
    assert _risk_level(flips) == "medium"
    print("test_risk_level_medium_for_softening: PASS")


def test_risk_level_medium_for_break_remove() -> None:
    flips = [_flip(8, "G", "A", CLASS_BREAK, CLASS_ALPHA, "break_remove")]
    assert _risk_level(flips) == "medium"
    print("test_risk_level_medium_for_break_remove: PASS")


def test_risk_level_low_for_no_flip() -> None:
    flips = [_flip(22, "E", "K", CLASS_ALPHA, CLASS_ALPHA, "none")]
    assert _risk_level(flips) == "low"
    print("test_risk_level_low_for_no_flip: PASS")


# ---------------------------------------------------------------------------
# mutation_structural_diff on the six canonical disease mutations.
# ---------------------------------------------------------------------------


def _apply(seq, pos, mt):
    return seq[:pos - 1] + mt + seq[pos:]


def test_diff_E22Q_dutch_alpha_to_cap() -> None:
    mt_seq = _apply(ABETA42, 22, "Q")
    diff = mutation_structural_diff(ABETA42, mt_seq, [22])
    assert len(diff.flips) == 1
    f = diff.flips[0]
    assert f.position == 22 and f.wt_residue == "E" and f.mt_residue == "Q"
    assert f.wt_class == CLASS_ALPHA and f.mt_class == CLASS_CAP
    assert f.flip_kind == "softening"
    assert diff.risk_level == "medium"
    print(f"test_diff_E22Q_dutch_alpha_to_cap: PASS")


def test_diff_E22G_iowa_alpha_to_break() -> None:
    mt_seq = _apply(ABETA42, 22, "G")
    diff = mutation_structural_diff(ABETA42, mt_seq, [22])
    f = diff.flips[0]
    assert f.flip_kind == "break_intro"
    assert diff.risk_level == "high"
    print(f"test_diff_E22G_iowa_alpha_to_break: PASS")


def test_diff_E22K_italian_no_flip() -> None:
    mt_seq = _apply(ABETA42, 22, "K")
    diff = mutation_structural_diff(ABETA42, mt_seq, [22])
    f = diff.flips[0]
    assert f.wt_class == CLASS_ALPHA and f.mt_class == CLASS_ALPHA
    assert f.flip_kind == "none"
    assert diff.risk_level == "low"
    print(f"test_diff_E22K_italian_no_flip: PASS")


def test_diff_A21G_flemish_alpha_to_break() -> None:
    assert ABETA42[20] == "A"
    mt_seq = _apply(ABETA42, 21, "G")
    diff = mutation_structural_diff(ABETA42, mt_seq, [21])
    f = diff.flips[0]
    assert f.flip_kind == "break_intro"
    assert diff.risk_level == "high"
    print(f"test_diff_A21G_flemish_alpha_to_break: PASS")


def test_diff_A53T_pd_alpha_to_beta() -> None:
    assert ALPHA_SYN[52] == "A"
    mt_seq = _apply(ALPHA_SYN, 53, "T")
    diff = mutation_structural_diff(ALPHA_SYN, mt_seq, [53])
    f = diff.flips[0]
    assert f.wt_class == CLASS_ALPHA and f.mt_class == CLASS_BETA
    assert f.flip_kind == "ab_flip"
    assert diff.risk_level == "high"
    print(f"test_diff_A53T_pd_alpha_to_beta: PASS")


def test_diff_S20G_iapp_cap_to_break() -> None:
    assert IAPP_MATURE[19] == "S"
    mt_seq = _apply(IAPP_MATURE, 20, "G")
    diff = mutation_structural_diff(IAPP_MATURE, mt_seq, [20])
    f = diff.flips[0]
    assert f.wt_class == CLASS_CAP and f.mt_class == CLASS_BREAK
    assert f.flip_kind == "break_intro"
    assert diff.risk_level == "high"
    print(f"test_diff_S20G_iapp_cap_to_break: PASS")


def test_diff_length_mismatch_raises() -> None:
    try:
        mutation_structural_diff("KLVFFAE", "KLVFFA", [4])
    except ValueError as e:
        assert "length" in str(e).lower()
        print(f"test_diff_length_mismatch_raises: PASS ({e})")
        return
    raise AssertionError("expected ValueError on length mismatch")


def test_diff_position_out_of_bounds_raises() -> None:
    try:
        mutation_structural_diff("KLVFFAE", "KLVFFAE", [99])
    except ValueError as e:
        assert "out of bounds" in str(e).lower()
        print(f"test_diff_position_out_of_bounds_raises: PASS ({e})")
        return
    raise AssertionError("expected ValueError on out-of-bounds position")


# ---------------------------------------------------------------------------
# Narrative tag classification (the validation gate).
# ---------------------------------------------------------------------------


def _diff_for(seq, pos, mt):
    mt_seq = _apply(seq, pos, mt)
    return mutation_structural_diff(seq, mt_seq, [pos])


def test_narrative_E22K_italian_low_plus_positive_is_hex_dominant() -> None:
    diff = _diff_for(ABETA42, 22, "K")
    tag, _ = narrative_tag(diff, hex_delta=+0.011)
    assert tag == NARRATIVE_HEX_DOMINANT, tag
    print(f"test_narrative_E22K_italian_low_plus_positive_is_hex_dominant: PASS ({tag})")


def test_narrative_E22Q_dutch_medium_plus_positive_is_mild_softening() -> None:
    diff = _diff_for(ABETA42, 22, "Q")
    tag, _ = narrative_tag(diff, hex_delta=+0.041)
    assert tag == NARRATIVE_HEX_MILD, tag
    print(f"test_narrative_E22Q_dutch_medium_plus_positive_is_mild_softening: PASS ({tag})")


def test_narrative_E22G_iowa_high_plus_positive_is_mixed() -> None:
    diff = _diff_for(ABETA42, 22, "G")
    tag, _ = narrative_tag(diff, hex_delta=+0.017)
    assert tag == NARRATIVE_MIXED, tag
    print(f"test_narrative_E22G_iowa_high_plus_positive_is_mixed: PASS ({tag})")


def test_narrative_A21G_flemish_high_plus_negative_is_structural_dominant() -> None:
    diff = _diff_for(ABETA42, 21, "G")
    tag, _ = narrative_tag(diff, hex_delta=-0.025)
    assert tag == NARRATIVE_STRUCTURAL_DOMINANT, tag
    print(f"test_narrative_A21G_flemish_high_plus_negative_is_structural_dominant: PASS ({tag})")


def test_narrative_A53T_pd_high_plus_neutral_is_structural_dominant() -> None:
    diff = _diff_for(ALPHA_SYN, 53, "T")
    tag, _ = narrative_tag(diff, hex_delta=-0.002)
    assert tag == NARRATIVE_STRUCTURAL_DOMINANT, tag
    print(f"test_narrative_A53T_pd_high_plus_neutral_is_structural_dominant: PASS ({tag})")


def test_narrative_S20G_iapp_high_plus_negative_is_structural_dominant() -> None:
    diff = _diff_for(IAPP_MATURE, 20, "G")
    tag, _ = narrative_tag(diff, hex_delta=-0.022)
    assert tag == NARRATIVE_STRUCTURAL_DOMINANT, tag
    print(f"test_narrative_S20G_iapp_high_plus_negative_is_structural_dominant: PASS ({tag})")


def test_narrative_softening_with_negative_hex() -> None:
    """MEDIUM (softening) + negative hex -> structural_softening_dominant."""
    diff = _diff_for(ABETA42, 22, "Q")
    tag, _ = narrative_tag(diff, hex_delta=-0.020)
    assert tag == NARRATIVE_STRUCTURAL_SOFTENING, tag
    print(f"test_narrative_softening_with_negative_hex: PASS ({tag})")


def test_narrative_no_signal_low_risk_zero_hex() -> None:
    """LOW (no flip) + |hex_delta|<eps -> no_pmas_signal."""
    diff = _diff_for(ABETA42, 22, "K")
    tag, _ = narrative_tag(diff, hex_delta=0.0)
    assert tag == NARRATIVE_NO_SIGNAL, tag
    print(f"test_narrative_no_signal_low_risk_zero_hex: PASS ({tag})")


def test_narrative_negative_hex_no_flip() -> None:
    """LOW (no flip) + negative hex below -eps -> no_pmas_signal_negative_hex."""
    diff = _diff_for(ABETA42, 22, "K")
    tag, _ = narrative_tag(diff, hex_delta=-0.025)
    assert tag == NARRATIVE_NEGATIVE_HEX, tag
    print(f"test_narrative_negative_hex_no_flip: PASS ({tag})")


def test_narrative_eps_boundary_inclusive_zero() -> None:
    """At |hex_delta| == eps the tag is the neutral one."""
    diff = _diff_for(ABETA42, 22, "K")
    tag_pos, _ = narrative_tag(diff, hex_delta=DEFAULT_HEX_DELTA_EPS)
    tag_neg, _ = narrative_tag(diff, hex_delta=-DEFAULT_HEX_DELTA_EPS)
    # At exactly +eps, hex_delta > eps is False -> neutral
    assert tag_pos == NARRATIVE_NO_SIGNAL, tag_pos
    assert tag_neg == NARRATIVE_NO_SIGNAL, tag_neg
    print("test_narrative_eps_boundary_inclusive_zero: PASS")


def test_attach_narrative_inplace() -> None:
    diff = _diff_for(ABETA42, 22, "G")
    out = attach_narrative(diff, hex_delta=+0.017)
    assert out is diff
    assert diff.narrative_tag == NARRATIVE_MIXED
    assert diff.narrative_text != ""
    print("test_attach_narrative_inplace: PASS")


# ---------------------------------------------------------------------------
# Format and serialization.
# ---------------------------------------------------------------------------


def test_format_summary_only_block_includes_classes_and_breaks() -> None:
    s = structural_summary("KLVFFAE")
    txt = format_structural_section(s)
    assert "Structural-context sidecar" in txt
    assert "class composition" in txt
    assert "Z-impedance breaks" in txt
    assert "beta-anchor cluster span" in txt
    print("test_format_summary_only_block_includes_classes_and_breaks: PASS")


def test_format_with_diff_includes_narrative() -> None:
    s = structural_summary(ABETA42)
    diff = _diff_for(ABETA42, 22, "G")
    attach_narrative(diff, hex_delta=+0.017)
    txt = format_structural_section(s, diff)
    assert "Mutation structural diff" in txt
    assert "narrative tag" in txt
    assert "diagnostic note" in txt
    assert NARRATIVE_MIXED in txt
    print("test_format_with_diff_includes_narrative: PASS")


def test_format_with_hex_delta_attaches_narrative() -> None:
    """If diff arrives without narrative attached, the formatter computes it."""
    s = structural_summary(ALPHA_SYN)
    diff = _diff_for(ALPHA_SYN, 53, "T")
    txt = format_structural_section(s, diff, hex_delta=-0.002)
    assert NARRATIVE_STRUCTURAL_DOMINANT in txt
    print("test_format_with_hex_delta_attaches_narrative: PASS")


def test_diff_to_dict_serializable() -> None:
    diff = _diff_for(ABETA42, 22, "G")
    attach_narrative(diff, hex_delta=+0.017)
    d = diff.to_dict()
    blob = json.dumps(d)
    assert isinstance(blob, str)
    assert d["risk_level"] == "high"
    assert d["narrative_tag"] == NARRATIVE_MIXED
    assert isinstance(d["flips"], list)
    print("test_diff_to_dict_serializable: PASS")


def test_summary_to_dict_serializable() -> None:
    s = structural_summary("DAEFRH")
    d = s.to_dict()
    blob = json.dumps(d)
    assert "sequence" in d
    assert d["sequence"] == "DAEFRH"
    print("test_summary_to_dict_serializable: PASS")


# ---------------------------------------------------------------------------
# CLI smoke tests.
# ---------------------------------------------------------------------------


def test_cli_summary_only_human() -> None:
    cli = REPO_ROOT / "tools" / "structural_context.py"
    res = subprocess.run(
        [sys.executable, str(cli), "KLVFFAEDVGSNKGAII"],
        capture_output=True, text=True, timeout=60,
    )
    assert res.returncode == 0, res.stderr
    assert "Structural-context sidecar" in res.stdout
    assert "class composition" in res.stdout
    print("test_cli_summary_only_human: PASS")


def test_cli_summary_with_mutation_json() -> None:
    cli = REPO_ROOT / "tools" / "structural_context.py"
    res = subprocess.run(
        [sys.executable, str(cli), ABETA42, "E22G", "--hex-delta", "0.017", "--json"],
        capture_output=True, text=True, timeout=60,
    )
    assert res.returncode == 0, res.stderr
    blob = json.loads(res.stdout)
    assert "summary" in blob
    assert "diff" in blob
    assert blob["diff"]["risk_level"] == "high"
    assert blob["diff"]["narrative_tag"] == NARRATIVE_MIXED
    print("test_cli_summary_with_mutation_json: PASS")


def test_cli_invalid_mutation_errors() -> None:
    cli = REPO_ROOT / "tools" / "structural_context.py"
    res = subprocess.run(
        [sys.executable, str(cli), "KLVFFAE", "Z9Z"],
        capture_output=True, text=True, timeout=60,
    )
    assert res.returncode != 0
    err = (res.stderr + res.stdout).lower()
    assert "non-standard" in err or "out of bounds" in err or "expected wildtype" in err
    print("test_cli_invalid_mutation_errors: PASS")


def test_cli_invalid_residue_errors() -> None:
    cli = REPO_ROOT / "tools" / "structural_context.py"
    res = subprocess.run(
        [sys.executable, str(cli), "KLVFXAE"],
        capture_output=True, text=True, timeout=60,
    )
    assert res.returncode != 0
    err = (res.stderr + res.stdout).lower()
    assert "non-standard" in err or "invalid" in err or "x" in err
    print("test_cli_invalid_residue_errors: PASS")


# ---------------------------------------------------------------------------
# Test runner.
# ---------------------------------------------------------------------------


def main() -> int:
    tests = [
        test_residue_preference_all_twenty,
        test_residue_preference_lowercase_normalized,
        test_residue_preference_invalid_raises,
        test_residue_preference_multiletter_raises,
        test_per_residue_classes_sequence,
        test_z_table_covers_twenty,
        test_per_residue_z_lookup_matches_table,
        test_per_residue_z_invalid_raises,
        test_z_breaks_homopolymer_has_no_breaks,
        test_z_breaks_glycine_to_tryptophan_is_break,
        test_z_breaks_glycine_to_alanine_is_not_break_at_default,
        test_z_breaks_threshold_lowering_creates_breaks,
        test_z_breaks_returns_one_indexed_pair_position,
        test_anchor_clusters_three_cb_branched_in_window,
        test_anchor_clusters_aromatic_window,
        test_anchor_clusters_no_anchors_returns_empty,
        test_anchor_clusters_window_too_wide_no_cluster,
        test_anchor_clusters_aromatic_set_used,
        test_beta_anchors_set_membership,
        test_structural_summary_roundtrip,
        test_structural_summary_invalid_residue_raises,
        test_structural_summary_empty_raises,
        test_structural_summary_to_dict,
        test_classify_flip_none_for_same_class,
        test_classify_flip_break_intro,
        test_classify_flip_break_remove,
        test_classify_flip_ab_flip,
        test_classify_flip_softening,
        test_classify_flip_either_paths,
        test_risk_level_high_for_break_intro,
        test_risk_level_high_for_ab_flip,
        test_risk_level_medium_for_softening,
        test_risk_level_medium_for_break_remove,
        test_risk_level_low_for_no_flip,
        test_diff_E22Q_dutch_alpha_to_cap,
        test_diff_E22G_iowa_alpha_to_break,
        test_diff_E22K_italian_no_flip,
        test_diff_A21G_flemish_alpha_to_break,
        test_diff_A53T_pd_alpha_to_beta,
        test_diff_S20G_iapp_cap_to_break,
        test_diff_length_mismatch_raises,
        test_diff_position_out_of_bounds_raises,
        test_narrative_E22K_italian_low_plus_positive_is_hex_dominant,
        test_narrative_E22Q_dutch_medium_plus_positive_is_mild_softening,
        test_narrative_E22G_iowa_high_plus_positive_is_mixed,
        test_narrative_A21G_flemish_high_plus_negative_is_structural_dominant,
        test_narrative_A53T_pd_high_plus_neutral_is_structural_dominant,
        test_narrative_S20G_iapp_high_plus_negative_is_structural_dominant,
        test_narrative_softening_with_negative_hex,
        test_narrative_no_signal_low_risk_zero_hex,
        test_narrative_negative_hex_no_flip,
        test_narrative_eps_boundary_inclusive_zero,
        test_attach_narrative_inplace,
        test_format_summary_only_block_includes_classes_and_breaks,
        test_format_with_diff_includes_narrative,
        test_format_with_hex_delta_attaches_narrative,
        test_diff_to_dict_serializable,
        test_summary_to_dict_serializable,
        test_cli_summary_only_human,
        test_cli_summary_with_mutation_json,
        test_cli_invalid_mutation_errors,
        test_cli_invalid_residue_errors,
    ]
    failures = 0
    for t in tests:
        try:
            t()
        except AssertionError as e:
            print(f"{t.__name__}: FAIL - {e}")
            failures += 1
        except Exception as e:
            print(f"{t.__name__}: ERROR - {type(e).__name__}: {e}")
            failures += 1
    print(f"\n{len(tests) - failures}/{len(tests)} passed")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
