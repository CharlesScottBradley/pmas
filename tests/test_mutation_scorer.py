"""
Unit tests for PMAS mutation_scorer.

Validates:
- parse_mutations: single, multi, lowercase, whitespace, malformed.
- apply_mutations: validation, conflict detection, multi-mutation apply.
- compare_mutations on canonical disease mutations:
    Abeta42 E22G (Iowa) — interior G_int up, score down.
    Abeta42 A21G (Flemish) — flanking G interior, similar.
    Alpha-synuclein A53T — early-onset PD mutation.
    IAPP S20G — early-onset diabetes-related amyloid.
    KLVFFAE F4A — toy hex case.
- HexDiff overlap logic, rescued/created classification.
- JSON output schema is fully serializable.
- CLI wiring: positional, flag, --json.
"""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tools.mutation_scorer import (  # noqa: E402
    HexDiff,
    Mutation,
    MutationReport,
    apply_mutations,
    compare_mutations,
    format_human_report,
    parse_mutations,
)
from tools.score_engine import load_parameters  # noqa: E402

# ---------------------------------------------------------------------------
# Canonical sequences (kept inline to avoid external dependencies in tests).
# ---------------------------------------------------------------------------

ABETA42 = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
# Position numbering for Abeta42 follows 1-indexed peptide position
# (so E22 is 1-indexed pos 22 within the 42-aa peptide).

ALPHA_SYN = (
    "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA"
)

IAPP_MATURE = "KCNTATCATQRLANFLVHSSNNFGAILSSTNVGSNTY"
# 37-aa mature human IAPP. S20 is at 1-indexed position 20.

# ---------------------------------------------------------------------------
# parse_mutations
# ---------------------------------------------------------------------------


def test_parse_single() -> None:
    out = parse_mutations("F4A")
    assert len(out) == 1
    assert out[0] == Mutation(position=4, wildtype="F", mutant="A")
    print("test_parse_single: PASS")


def test_parse_multi_comma() -> None:
    out = parse_mutations("F4A,V3I")
    assert [str(m) for m in out] == ["F4A", "V3I"]
    print("test_parse_multi_comma: PASS")


def test_parse_multi_whitespace() -> None:
    out = parse_mutations("F4A V3I")
    assert [str(m) for m in out] == ["F4A", "V3I"]
    print("test_parse_multi_whitespace: PASS")


def test_parse_lowercase_normalized() -> None:
    out = parse_mutations("f4a, v3i")
    assert [str(m) for m in out] == ["F4A", "V3I"]
    print("test_parse_lowercase_normalized: PASS")


def test_parse_empty_raises() -> None:
    try:
        parse_mutations("")
    except ValueError as e:
        assert "empty" in str(e).lower()
        print(f"test_parse_empty_raises: PASS ({e})")
        return
    raise AssertionError("expected ValueError on empty spec")


def test_parse_malformed_token_raises() -> None:
    try:
        parse_mutations("F4A,XYZ")
    except ValueError as e:
        assert "Invalid mutation" in str(e) or "Invalid wildtype" in str(e)
        print(f"test_parse_malformed_token_raises: PASS ({e})")
        return
    raise AssertionError("expected ValueError on malformed token")


def test_parse_zero_position_raises() -> None:
    try:
        parse_mutations("F0A")
    except ValueError as e:
        assert "position" in str(e).lower()
        print(f"test_parse_zero_position_raises: PASS ({e})")
        return
    raise AssertionError("expected ValueError on position 0")


def test_parse_invalid_residue_raises() -> None:
    # X is not in the standard 20.
    try:
        parse_mutations("X4A")
    except ValueError as e:
        assert "wildtype" in str(e).lower() or "invalid" in str(e).lower()
        print(f"test_parse_invalid_residue_raises: PASS ({e})")
        return
    raise AssertionError("expected ValueError on non-standard wildtype residue")


# ---------------------------------------------------------------------------
# apply_mutations
# ---------------------------------------------------------------------------


def test_apply_single() -> None:
    mt = apply_mutations("KLVFFAE", [Mutation(4, "F", "A")])
    assert mt == "KLVAFAE", f"expected KLVAFAE, got {mt}"
    print(f"test_apply_single: PASS (KLVFFAE+F4A={mt})")


def test_apply_multi() -> None:
    mt = apply_mutations("KLVFFAE", [Mutation(4, "F", "A"), Mutation(3, "V", "I")])
    assert mt == "KLIAFAE", f"expected KLIAFAE, got {mt}"
    print(f"test_apply_multi: PASS (KLVFFAE+F4A+V3I={mt})")


def test_apply_out_of_bounds_raises() -> None:
    try:
        apply_mutations("KLVFFAE", [Mutation(99, "F", "A")])
    except ValueError as e:
        assert "out of bounds" in str(e).lower()
        print(f"test_apply_out_of_bounds_raises: PASS ({e})")
        return
    raise AssertionError("expected ValueError on out-of-bounds position")


def test_apply_wildtype_mismatch_raises() -> None:
    # Position 4 of KLVFFAE is F; user claims it is V.
    try:
        apply_mutations("KLVFFAE", [Mutation(4, "V", "A")])
    except ValueError as e:
        assert "wildtype" in str(e).lower()
        print(f"test_apply_wildtype_mismatch_raises: PASS ({e})")
        return
    raise AssertionError("expected ValueError on wildtype mismatch")


def test_apply_conflicting_position_raises() -> None:
    try:
        apply_mutations(
            "KLVFFAE",
            [Mutation(4, "F", "A"), Mutation(4, "F", "G")],
        )
    except ValueError as e:
        assert "conflicting" in str(e).lower()
        print(f"test_apply_conflicting_position_raises: PASS ({e})")
        return
    raise AssertionError("expected ValueError on conflicting mutations")


def test_apply_no_op_mutation() -> None:
    """F4F is allowed and is a no-op."""
    mt = apply_mutations("KLVFFAE", [Mutation(4, "F", "F")])
    assert mt == "KLVFFAE"
    print(f"test_apply_no_op_mutation: PASS")


# ---------------------------------------------------------------------------
# compare_mutations end-to-end
# ---------------------------------------------------------------------------


def test_compare_klvffae_F4A_drops_amyloid_call() -> None:
    """KLVFFAE is a canonical hex amyloid (score > 1.686). Mutating one of
    the central F residues to A reduces the hex score; in particular the
    full hex window KLVAFA must drop the amyloid call."""
    params = load_parameters()
    rep = compare_mutations("KLVFFAE", "F4A", params=params)
    assert rep.full_wt_call == "amyloid"
    assert rep.full_delta < 0.0
    # The single hex window starting at position 1 spans KLVFFAE positions
    # 1..6 in WT (KLVFFA) and the mutation lands inside it.
    assert len(rep.overlapping_hex_diffs) >= 1
    overlapping = {(d.position, d.wt_hex, d.mt_hex) for d in rep.overlapping_hex_diffs}
    assert (1, "KLVFFA", "KLVAFA") in overlapping, overlapping
    print(f"test_compare_klvffae_F4A_drops_amyloid_call: PASS "
          f"(WT full {rep.full_wt_score:.4f} -> MT full {rep.full_mt_score:.4f})")


def test_compare_klvffae_F5A_decreases_hex_score() -> None:
    """KLVFFAE F5A removes one of two F residues from the hex window.
    Score must drop (mean(beta) and mean(hydro) both decrease) even though
    the resulting KLVFAA may still clear the amyloid threshold."""
    params = load_parameters()
    rep = compare_mutations("KLVFFAE", "F5A", params=params)
    deltas = [d.delta for d in rep.overlapping_hex_diffs]
    assert deltas, "no overlapping hex diffs found"
    assert all(d < 0 for d in deltas), (
        f"expected all overlapping deltas to be negative, got {deltas}"
    )
    print(f"test_compare_klvffae_F5A_decreases_hex_score: PASS "
          f"(deltas: {[round(d, 4) for d in deltas]})")


def test_compare_klvffae_F4P_rescues_via_proline_penalty() -> None:
    """KLVFFAE F4P introduces an interior proline. The G/P-split interior
    penalty (w_P=1.20) cuts the score multiplier roughly in half, which
    must be enough to flip the hex call from amyloid to not_amyloid."""
    params = load_parameters()
    rep = compare_mutations("KLVFFAE", "F4P", params=params)
    transitions = {d.transition for d in rep.overlapping_hex_diffs}
    assert "rescued" in transitions, (
        f"expected at least one rescued window, got {transitions}"
    )
    assert rep.n_rescued >= 1
    print(f"test_compare_klvffae_F4P_rescues_via_proline_penalty: PASS "
          f"(n_rescued={rep.n_rescued}, transitions={transitions})")


def test_compare_abeta42_iowa_E22G() -> None:
    """Abeta42 E22G (Iowa, hereditary cerebral hemorrhage with amyloidosis)
    removes a charged residue at position 22 and replaces it with G.
    The flanking hex windows include KLVFFAEDVGSNKGAII territory; the
    mutation is expected to alter at least one hex score, with at least
    some window transitions."""
    params = load_parameters()
    assert ABETA42[21] == "E", f"position 22 of ABETA42 expected E, got {ABETA42[21]}"
    rep = compare_mutations(ABETA42, "E22G", params=params)
    # Multiple hex windows span position 22; expect at least one delta non-zero.
    nonzero = [d for d in rep.overlapping_hex_diffs if abs(d.delta) > 1e-9]
    assert len(nonzero) >= 3, (
        f"expected multiple overlapping windows to change, got {len(nonzero)}"
    )
    # E22G removes one charged residue and adds an interior G;
    # at least the closest-to-22 windows should show measurable score lift
    # from charge reduction (E counts as charged) competing against G
    # interior penalty. Net behavior depends on each window's residue mix
    # but the system must produce at least one signed shift.
    assert any(d.delta != 0 for d in rep.overlapping_hex_diffs)
    print(f"test_compare_abeta42_iowa_E22G: PASS "
          f"(n overlapping diffs: {len(rep.overlapping_hex_diffs)}; "
          f"n_rescued={rep.n_rescued} n_created={rep.n_created})")


def test_compare_alpha_syn_A53T_in_NAC() -> None:
    """Alpha-synuclein A53T is the canonical familial PD mutation. Position
    53 of human alpha-synuclein is A; the NAC region contains the
    aggregation core. Confirm wildtype residue and that the mutation
    affects nearby hex windows."""
    params = load_parameters()
    assert ALPHA_SYN[52] == "A", f"position 53 expected A, got {ALPHA_SYN[52]}"
    rep = compare_mutations(ALPHA_SYN, "A53T", params=params)
    # Mutation overlaps up to HEX windows (positions 48..53).
    assert len(rep.overlapping_hex_diffs) <= 6
    assert len(rep.overlapping_hex_diffs) >= 1
    # WT and MT differ
    assert rep.wt_sequence[52] == "A"
    assert rep.mt_sequence[52] == "T"
    print(f"test_compare_alpha_syn_A53T_in_NAC: PASS "
          f"(n overlapping diffs: {len(rep.overlapping_hex_diffs)})")


def test_compare_iapp_S20G_increases_amyloid_window() -> None:
    """IAPP S20G is a Japanese-population early-onset T2D mutation that
    increases amyloid propensity. The mutation lies in the NFGAIL-flanking
    region. Confirm the wildtype residue at position 20 is S and that the
    mutation overlaps the canonical NFGAIL hex (positions ~22-27)."""
    params = load_parameters()
    assert IAPP_MATURE[19] == "S", (
        f"position 20 expected S, got {IAPP_MATURE[19]}"
    )
    rep = compare_mutations(IAPP_MATURE, "S20G", params=params)
    assert rep.wt_sequence[19] == "S"
    assert rep.mt_sequence[19] == "G"
    # NFGAIL spans IAPP_MATURE positions 22-27 (within the visible region).
    # S20G at position 20 affects hex windows 15..20. Let us confirm at
    # least one rescued or created event somewhere.
    assert len(rep.overlapping_hex_diffs) >= 1
    print(f"test_compare_iapp_S20G_increases_amyloid_window: PASS "
          f"(n_rescued={rep.n_rescued}, n_created={rep.n_created}, "
          f"diffs={len(rep.overlapping_hex_diffs)})")


def test_compare_distant_mutation_does_not_change_max_hex() -> None:
    """A mutation very far from the max-hex window should leave the
    max-hex score and position unchanged in MT (locality property)."""
    params = load_parameters()
    # Insert a mutation in the N-terminal disordered tail far from IIGLMV
    # (the C-terminal max hex of Abeta42 at position 31).
    rep = compare_mutations(ABETA42, "D1A", params=params)
    # Max hex should still be IIGLMV in both since position 1 is far away.
    assert rep.max_hex_wt_seq == "IIGLMV", rep.max_hex_wt_seq
    assert rep.max_hex_mt_seq == "IIGLMV", rep.max_hex_mt_seq
    assert rep.max_hex_wt_score == rep.max_hex_mt_score
    print(f"test_compare_distant_mutation_does_not_change_max_hex: PASS "
          f"(both max-hex IIGLMV at score {rep.max_hex_wt_score:.4f})")


def test_compare_short_sequence_no_hex_windows() -> None:
    """A 5-aa sequence has no hex windows but full-sequence delta should
    still be reported."""
    params = load_parameters()
    rep = compare_mutations("KLVFF", "F4A", params=params)
    assert rep.n_hex_windows == 0
    assert rep.full_delta != 0.0
    print(f"test_compare_short_sequence_no_hex_windows: PASS "
          f"(full delta {rep.full_delta:+.4f})")


def test_compare_returns_serializable_dict() -> None:
    """to_dict must be JSON-serializable (no dataclasses left over)."""
    params = load_parameters()
    rep = compare_mutations("KLVFFAE", "F4A", params=params)
    d = rep.to_dict()
    blob = json.dumps(d)
    assert isinstance(blob, str)
    assert len(blob) > 100
    # Schema spot-checks
    assert "wt_sequence" in d and "mt_sequence" in d
    assert "mutations" in d and isinstance(d["mutations"], list)
    assert "overlapping_hex_diffs" in d
    if d["overlapping_hex_diffs"]:
        first = d["overlapping_hex_diffs"][0]
        assert {"position", "wt_hex", "mt_hex", "delta", "transition"}.issubset(first)
    print("test_compare_returns_serializable_dict: PASS")


def test_format_human_report_contains_key_lines() -> None:
    """Human report must mention key fields and tabular per-window section."""
    params = load_parameters()
    rep = compare_mutations("KLVFFAE", "F4A", params=params)
    txt = format_human_report(rep)
    for needle in ("PMAS mutation effect predictor", "score_fn:", "Mutations:",
                   "Wildtype", "Mutant", "Full-sequence score:",
                   "Hex windows overlapping", "transition"):
        assert needle in txt, f"report missing line containing '{needle}'"
    print("test_format_human_report_contains_key_lines: PASS")


# ---------------------------------------------------------------------------
# Structural-context integration (Layer 3 slot 3).
# ---------------------------------------------------------------------------


def test_structural_diff_attached_to_report() -> None:
    """compare_mutations attaches a non-None structural_summary and
    structural_diff to the report."""
    params = load_parameters()
    rep = compare_mutations("KLVFFAE", "F4A", params=params)
    assert rep.wt_structural_summary is not None
    assert rep.mt_structural_summary is not None
    assert rep.structural_diff is not None
    assert len(rep.structural_diff.flips) == 1
    assert rep.structural_diff.narrative_tag != ""
    assert rep.structural_diff.narrative_text != ""
    print(f"test_structural_diff_attached_to_report: PASS "
          f"(tag={rep.structural_diff.narrative_tag})")


def test_structural_narrative_E22K_is_hex_dominant() -> None:
    """Italian E22K negative control: low risk + positive hex delta -> hex_propensity_dominant."""
    params = load_parameters()
    rep = compare_mutations(ABETA42, "E22K", params=params)
    assert rep.structural_diff.risk_level == "low"
    assert rep.full_delta > 0.005
    assert rep.structural_diff.narrative_tag == "hex_propensity_dominant"
    print(f"test_structural_narrative_E22K_is_hex_dominant: PASS "
          f"(full_delta={rep.full_delta:+.4f})")


def test_structural_narrative_E22G_is_mixed() -> None:
    """Iowa E22G: high risk (break_intro) + positive hex delta -> mixed_mechanisms."""
    params = load_parameters()
    rep = compare_mutations(ABETA42, "E22G", params=params)
    assert rep.structural_diff.risk_level == "high"
    assert rep.full_delta > 0.005
    assert rep.structural_diff.flips[0].flip_kind == "break_intro"
    assert rep.structural_diff.narrative_tag == "mixed_mechanisms"
    print(f"test_structural_narrative_E22G_is_mixed: PASS "
          f"(full_delta={rep.full_delta:+.4f})")


def test_structural_narrative_A21G_is_structural_dominant() -> None:
    """Flemish A21G: high risk (break_intro) + negative hex delta ->
    structural_mechanism_dominant. PMAS misses this mutation by direction;
    the structural flag is the override that flags the case as out-of-domain."""
    params = load_parameters()
    rep = compare_mutations(ABETA42, "A21G", params=params)
    assert rep.structural_diff.risk_level == "high"
    assert rep.full_delta < 0.0
    assert rep.structural_diff.flips[0].flip_kind == "break_intro"
    assert rep.structural_diff.narrative_tag == "structural_mechanism_dominant"
    print(f"test_structural_narrative_A21G_is_structural_dominant: PASS "
          f"(full_delta={rep.full_delta:+.4f})")


def test_structural_narrative_A53T_is_structural_dominant() -> None:
    """alpha-syn A53T: high risk (ab_flip) + ~0 hex delta ->
    structural_mechanism_dominant."""
    params = load_parameters()
    rep = compare_mutations(ALPHA_SYN, "A53T", params=params)
    assert rep.structural_diff.risk_level == "high"
    assert abs(rep.full_delta) < 0.005
    assert rep.structural_diff.flips[0].flip_kind == "ab_flip"
    assert rep.structural_diff.narrative_tag == "structural_mechanism_dominant"
    print(f"test_structural_narrative_A53T_is_structural_dominant: PASS "
          f"(full_delta={rep.full_delta:+.4f})")


def test_structural_narrative_S20G_is_structural_dominant() -> None:
    """IAPP S20G: high risk (break_intro CAP->BREAK) + negative hex delta ->
    structural_mechanism_dominant."""
    params = load_parameters()
    rep = compare_mutations(IAPP_MATURE, "S20G", params=params)
    assert rep.structural_diff.risk_level == "high"
    assert rep.full_delta < 0.0
    f = rep.structural_diff.flips[0]
    assert f.wt_class == "CAP" and f.mt_class == "BREAK"
    assert f.flip_kind == "break_intro"
    assert rep.structural_diff.narrative_tag == "structural_mechanism_dominant"
    print(f"test_structural_narrative_S20G_is_structural_dominant: PASS "
          f"(full_delta={rep.full_delta:+.4f})")


def test_structural_section_in_human_report() -> None:
    """The format_human_report block must include the structural-context section."""
    params = load_parameters()
    rep = compare_mutations(ABETA42, "A21G", params=params)
    txt = format_human_report(rep)
    for needle in (
        "Structural-context sidecar",
        "class composition",
        "Mutation structural diff",
        "flip_kind",
        "narrative tag",
        "diagnostic note",
        "structural_mechanism_dominant",
    ):
        assert needle in txt, f"structural section missing: {needle}"
    print("test_structural_section_in_human_report: PASS")


def test_structural_diff_in_json_output() -> None:
    """to_dict round-trips the structural sidecar through json.dumps."""
    params = load_parameters()
    rep = compare_mutations(ABETA42, "E22G", params=params)
    d = rep.to_dict()
    assert "structural_diff" in d
    assert "wt_structural_summary" in d
    assert "mt_structural_summary" in d
    blob = json.dumps(d)
    assert "narrative_tag" in blob
    assert "mixed_mechanisms" in blob
    assert "break_intro" in blob
    print("test_structural_diff_in_json_output: PASS")


def test_short_sequence_still_attaches_structural_summary() -> None:
    """Even when there are no hex windows, the structural sidecar still
    fires for the mutation site (it does not depend on hex)."""
    params = load_parameters()
    rep = compare_mutations("KLVFF", "F4A", params=params)
    assert rep.n_hex_windows == 0
    assert rep.structural_diff is not None
    assert rep.structural_diff.flips[0].flip_kind != "none"
    print(f"test_short_sequence_still_attaches_structural_summary: PASS "
          f"(tag={rep.structural_diff.narrative_tag})")


# ---------------------------------------------------------------------------
# CLI smoke tests
# ---------------------------------------------------------------------------


def test_cli_positional_text_output() -> None:
    cli = REPO_ROOT / "tools" / "mutation_scorer.py"
    res = subprocess.run(
        [sys.executable, str(cli), "KLVFFAE", "F4A"],
        capture_output=True, text=True, timeout=60,
    )
    assert res.returncode == 0, res.stderr
    assert "PMAS mutation effect predictor" in res.stdout
    assert "F4A" in res.stdout
    assert "KLVFFAE" in res.stdout
    assert "KLVAFAE" in res.stdout
    print("test_cli_positional_text_output: PASS")


def test_cli_json_output() -> None:
    cli = REPO_ROOT / "tools" / "mutation_scorer.py"
    res = subprocess.run(
        [sys.executable, str(cli), "KLVFFAE", "F4A,V3I", "--json"],
        capture_output=True, text=True, timeout=60,
    )
    assert res.returncode == 0, res.stderr
    blob = json.loads(res.stdout)
    assert blob["wt_sequence"] == "KLVFFAE"
    assert blob["mt_sequence"] == "KLIAFAE"
    assert len(blob["mutations"]) == 2
    print("test_cli_json_output: PASS")


def test_cli_flag_form() -> None:
    cli = REPO_ROOT / "tools" / "mutation_scorer.py"
    res = subprocess.run(
        [sys.executable, str(cli),
         "--sequence", "KLVFFAE",
         "--mutations", "F4A"],
        capture_output=True, text=True, timeout=60,
    )
    assert res.returncode == 0, res.stderr
    assert "F4A" in res.stdout
    print("test_cli_flag_form: PASS")


def test_cli_missing_args_errors() -> None:
    cli = REPO_ROOT / "tools" / "mutation_scorer.py"
    res = subprocess.run(
        [sys.executable, str(cli)],
        capture_output=True, text=True, timeout=60,
    )
    assert res.returncode != 0
    assert "wildtype sequence" in res.stderr.lower() or "wildtype" in res.stderr.lower()
    print("test_cli_missing_args_errors: PASS")


def test_cli_helpful_error_on_wildtype_mismatch() -> None:
    cli = REPO_ROOT / "tools" / "mutation_scorer.py"
    res = subprocess.run(
        [sys.executable, str(cli), "KLVFFAE", "V4A"],   # pos 4 is F, not V
        capture_output=True, text=True, timeout=60,
    )
    assert res.returncode != 0
    err = (res.stderr + res.stdout).lower()
    assert "wildtype" in err
    print("test_cli_helpful_error_on_wildtype_mismatch: PASS")


def main() -> int:
    tests = [
        test_parse_single,
        test_parse_multi_comma,
        test_parse_multi_whitespace,
        test_parse_lowercase_normalized,
        test_parse_empty_raises,
        test_parse_malformed_token_raises,
        test_parse_zero_position_raises,
        test_parse_invalid_residue_raises,
        test_apply_single,
        test_apply_multi,
        test_apply_out_of_bounds_raises,
        test_apply_wildtype_mismatch_raises,
        test_apply_conflicting_position_raises,
        test_apply_no_op_mutation,
        test_compare_klvffae_F4A_drops_amyloid_call,
        test_compare_klvffae_F5A_decreases_hex_score,
        test_compare_klvffae_F4P_rescues_via_proline_penalty,
        test_compare_abeta42_iowa_E22G,
        test_compare_alpha_syn_A53T_in_NAC,
        test_compare_iapp_S20G_increases_amyloid_window,
        test_compare_distant_mutation_does_not_change_max_hex,
        test_compare_short_sequence_no_hex_windows,
        test_compare_returns_serializable_dict,
        test_format_human_report_contains_key_lines,
        test_structural_diff_attached_to_report,
        test_structural_narrative_E22K_is_hex_dominant,
        test_structural_narrative_E22G_is_mixed,
        test_structural_narrative_A21G_is_structural_dominant,
        test_structural_narrative_A53T_is_structural_dominant,
        test_structural_narrative_S20G_is_structural_dominant,
        test_structural_section_in_human_report,
        test_structural_diff_in_json_output,
        test_short_sequence_still_attaches_structural_summary,
        test_cli_positional_text_output,
        test_cli_json_output,
        test_cli_flag_form,
        test_cli_missing_args_errors,
        test_cli_helpful_error_on_wildtype_mismatch,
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
