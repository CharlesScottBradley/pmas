"""
PMAS mutation effect predictor.

Compute the effect of one or more amino-acid mutations on amyloid score.
Reports full-sequence delta plus per-hex-window deltas, with rescued and
created amyloid-window callouts. Reuses the engine and the sliding-hex
window from score_engine.py / proteome_scorer.py without modification.

Mutation grammar:
    <wildtype><position><mutant>
    e.g. F4A means position 4 (1-indexed), wildtype F, mutate to A.

Multi-mutation: comma- or whitespace-separated, e.g. "F4A,V3I" or "F4A V3I".

CLI usage:
    python tools/mutation_scorer.py KLVFFAE F4A
    python tools/mutation_scorer.py KLVFFAE F4A,V3I --json
    python tools/mutation_scorer.py DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA E22G

Library usage:
    from tools.mutation_scorer import compare_mutations, format_human_report
    rep = compare_mutations("KLVFFAE", "F4A")
    print(format_human_report(rep))

Locality note: PMAS is a local score (mean-field over residues plus a
sliding hex window). A point mutation at position p can therefore only
change hex windows whose interval [start, start+HEX-1] contains p. Other
hex windows are bit-identical between WT and MT and therefore omitted
from the per-window diff section by design. The full-sequence score
shifts because the mean is over all residues.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Sequence

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tools.score_engine import (  # noqa: E402
    DEFAULT_PARAMS_PATH,
    SCORE_FN_REGISTRY,
    VALID_RESIDUES,
    _resolve_threshold,
    load_parameters,
    score_sequence,
)
from tools.proteome_scorer import HEX, sliding_hex_window  # noqa: E402
from tools.structural_context import (  # noqa: E402
    DEFAULT_HEX_DELTA_EPS,
    StructuralDiff,
    StructuralSummary,
    attach_narrative,
    format_structural_section,
    mutation_structural_diff,
    structural_summary,
)


_MUTATION_RE = re.compile(r"^([A-Za-z])(\d+)([A-Za-z])$")


@dataclass(frozen=True)
class Mutation:
    position: int   # 1-indexed
    wildtype: str   # one-letter code, uppercase
    mutant: str     # one-letter code, uppercase

    def __str__(self) -> str:
        return f"{self.wildtype}{self.position}{self.mutant}"


@dataclass
class HexDiff:
    position: int          # 1-indexed start of hex window
    wt_hex: str
    mt_hex: str
    wt_score: float
    mt_score: float
    delta: float
    wt_call: str           # "amyloid" / "not_amyloid"
    mt_call: str
    transition: str        # rescued / created / unchanged_amyloid / unchanged_not


@dataclass
class MutationReport:
    wt_sequence: str
    mt_sequence: str
    mutations: list = field(default_factory=list)         # list[Mutation]
    score_fn: str = "amyloid_v1"
    full_threshold: float = 0.0
    hex_threshold: float = 0.0
    full_wt_score: float = 0.0
    full_mt_score: float = 0.0
    full_delta: float = 0.0
    full_wt_call: str = ""
    full_mt_call: str = ""
    n_hex_windows: int = 0
    max_hex_wt_position: int = 0
    max_hex_wt_seq: str = ""
    max_hex_wt_score: float = 0.0
    max_hex_mt_position: int = 0
    max_hex_mt_seq: str = ""
    max_hex_mt_score: float = 0.0
    n_amyloid_wt: int = 0
    n_amyloid_mt: int = 0
    n_rescued: int = 0
    n_created: int = 0
    overlapping_hex_diffs: list = field(default_factory=list)  # list[HexDiff]
    # Structural-context sidecar (Chou-Fasman 1974 / Hovmöller 2002).
    # Diagnostic only; never fed back into the hex score.
    wt_structural_summary: StructuralSummary | None = None
    mt_structural_summary: StructuralSummary | None = None
    structural_diff: StructuralDiff | None = None

    def to_dict(self) -> dict:
        return asdict(self)


def parse_mutations(spec: str) -> list[Mutation]:
    """Parse a comma- or whitespace-separated mutation spec.

    Each token must match <WT><pos><MT>, e.g. F4A. Case-insensitive on the
    residue letters; positions are 1-indexed integers. Returns mutations in
    spec order (callers that want canonical ordering should sort by .position).
    """
    if not isinstance(spec, str):
        raise TypeError(f"mutation spec must be a string, got {type(spec).__name__}")
    tokens = [t for t in re.split(r"[,\s]+", spec.strip()) if t]
    if not tokens:
        raise ValueError("Empty mutation specification")
    out: list[Mutation] = []
    for tok in tokens:
        m = _MUTATION_RE.match(tok)
        if not m:
            raise ValueError(
                f"Invalid mutation '{tok}'. Expected <WT><pos><MT>, e.g. F4A."
            )
        wt = m.group(1).upper()
        pos = int(m.group(2))
        mt = m.group(3).upper()
        if wt not in VALID_RESIDUES:
            raise ValueError(f"Invalid wildtype residue '{wt}' in '{tok}'")
        if mt not in VALID_RESIDUES:
            raise ValueError(f"Invalid mutant residue '{mt}' in '{tok}'")
        if pos < 1:
            raise ValueError(f"Mutation position must be >= 1, got {pos} in '{tok}'")
        out.append(Mutation(position=pos, wildtype=wt, mutant=mt))
    return out


def apply_mutations(seq: str, mutations: Sequence[Mutation]) -> str:
    """Apply mutations to seq.

    Validates every mutation's wildtype against the input position and
    rejects two mutations targeting the same position. Mutations are applied
    against the *original* sequence (not sequentially), so the wildtype check
    is meaningful: F4A and A4F at once is a conflict, not a no-op.
    """
    seq = seq.upper()
    seen: dict[int, Mutation] = {}
    for m in mutations:
        if m.position > len(seq):
            raise ValueError(
                f"Mutation {m} position {m.position} out of bounds for sequence "
                f"of length {len(seq)}"
            )
        actual = seq[m.position - 1]
        if actual != m.wildtype:
            raise ValueError(
                f"Mutation {m} expects wildtype '{m.wildtype}' at position "
                f"{m.position}, but sequence has '{actual}'"
            )
        if m.position in seen:
            other = seen[m.position]
            raise ValueError(
                f"Conflicting mutations at position {m.position}: {other} and {m}"
            )
        seen[m.position] = m

    chars = list(seq)
    for m in mutations:
        chars[m.position - 1] = m.mutant
    return "".join(chars)


def _classify_hex(wt_score: float, mt_score: float, threshold: float) -> str:
    wt_amy = wt_score >= threshold
    mt_amy = mt_score >= threshold
    if wt_amy and mt_amy:
        return "unchanged_amyloid"
    if not wt_amy and not mt_amy:
        return "unchanged_not"
    if wt_amy and not mt_amy:
        return "rescued"
    return "created"


def _hex_overlaps_mutations(hex_start_pos: int, mutations: Sequence[Mutation]) -> bool:
    end_pos = hex_start_pos + HEX - 1
    return any(hex_start_pos <= m.position <= end_pos for m in mutations)


def compare_mutations(
    wt_seq: str,
    mutations_spec,
    params: dict | None = None,
    score_fn: str = "amyloid_v1",
) -> MutationReport:
    """Run a wildtype vs mutant comparison and return a structured report.

    mutations_spec may be a string (parsed via parse_mutations) or an iterable
    of Mutation objects.
    """
    if params is None:
        params = load_parameters()
    if score_fn not in SCORE_FN_REGISTRY:
        raise ValueError(
            f"Unknown score function '{score_fn}'. Available: {list(SCORE_FN_REGISTRY)}"
        )

    if isinstance(mutations_spec, str):
        mutations = parse_mutations(mutations_spec)
    else:
        mutations = list(mutations_spec)
        if not mutations:
            raise ValueError("Empty mutation list")

    wt_seq = wt_seq.upper().strip()
    invalid = set(wt_seq) - VALID_RESIDUES
    if invalid:
        raise ValueError(f"Wildtype sequence contains non-standard residues: {sorted(invalid)}")
    if not wt_seq:
        raise ValueError("Empty wildtype sequence")

    mt_seq = apply_mutations(wt_seq, mutations)

    wt_full = score_sequence(wt_seq, params, score_fn=score_fn)
    mt_full = score_sequence(mt_seq, params, score_fn=score_fn)

    fn_params = params["score_functions"][score_fn]["parameters"]
    hex_threshold = _resolve_threshold(fn_params, HEX)

    wt_windows = sliding_hex_window(wt_seq, params, score_fn=score_fn)
    mt_windows = sliding_hex_window(mt_seq, params, score_fn=score_fn)

    n_amyloid_wt = sum(1 for _, _, s, _ in wt_windows if s >= hex_threshold)
    n_amyloid_mt = sum(1 for _, _, s, _ in mt_windows if s >= hex_threshold)

    overlapping_diffs: list[HexDiff] = []
    n_rescued = 0
    n_created = 0
    if wt_windows and mt_windows:
        n_windows = len(wt_windows)
        for (wp, wh, ws, _), (mp, mh, ms, _) in zip(wt_windows, mt_windows):
            assert wp == mp, "WT/MT hex window positions desynchronized"
            transition = _classify_hex(ws, ms, hex_threshold)
            if transition == "rescued":
                n_rescued += 1
            elif transition == "created":
                n_created += 1
            if _hex_overlaps_mutations(wp, mutations):
                overlapping_diffs.append(HexDiff(
                    position=wp,
                    wt_hex=wh,
                    mt_hex=mh,
                    wt_score=round(ws, 6),
                    mt_score=round(ms, 6),
                    delta=round(ms - ws, 6),
                    wt_call="amyloid" if ws >= hex_threshold else "not_amyloid",
                    mt_call="amyloid" if ms >= hex_threshold else "not_amyloid",
                    transition=transition,
                ))
        wt_max_idx = max(range(n_windows), key=lambda i: wt_windows[i][2])
        mt_max_idx = max(range(n_windows), key=lambda i: mt_windows[i][2])
        max_hex_wt_pos = wt_windows[wt_max_idx][0]
        max_hex_wt_seq = wt_windows[wt_max_idx][1]
        max_hex_wt_sc = round(wt_windows[wt_max_idx][2], 6)
        max_hex_mt_pos = mt_windows[mt_max_idx][0]
        max_hex_mt_seq = mt_windows[mt_max_idx][1]
        max_hex_mt_sc = round(mt_windows[mt_max_idx][2], 6)
    else:
        n_windows = 0
        max_hex_wt_pos = 0
        max_hex_wt_seq = ""
        max_hex_wt_sc = 0.0
        max_hex_mt_pos = 0
        max_hex_mt_seq = ""
        max_hex_mt_sc = 0.0

    full_delta_value = round(mt_full.score - wt_full.score, 6)

    wt_struct = structural_summary(wt_seq)
    mt_struct = structural_summary(mt_seq)
    struct_diff = mutation_structural_diff(
        wt_seq, mt_seq, [m.position for m in mutations]
    )
    attach_narrative(struct_diff, hex_delta=full_delta_value,
                     hex_delta_eps=DEFAULT_HEX_DELTA_EPS)

    return MutationReport(
        wt_sequence=wt_seq,
        mt_sequence=mt_seq,
        mutations=list(mutations),
        score_fn=score_fn,
        full_threshold=wt_full.threshold,
        hex_threshold=hex_threshold,
        full_wt_score=round(wt_full.score, 6),
        full_mt_score=round(mt_full.score, 6),
        full_delta=full_delta_value,
        full_wt_call=wt_full.decision,
        full_mt_call=mt_full.decision,
        n_hex_windows=n_windows,
        max_hex_wt_position=max_hex_wt_pos,
        max_hex_wt_seq=max_hex_wt_seq,
        max_hex_wt_score=max_hex_wt_sc,
        max_hex_mt_position=max_hex_mt_pos,
        max_hex_mt_seq=max_hex_mt_seq,
        max_hex_mt_score=max_hex_mt_sc,
        n_amyloid_wt=n_amyloid_wt,
        n_amyloid_mt=n_amyloid_mt,
        n_rescued=n_rescued,
        n_created=n_created,
        overlapping_hex_diffs=overlapping_diffs,
        wt_structural_summary=wt_struct,
        mt_structural_summary=mt_struct,
        structural_diff=struct_diff,
    )


def format_human_report(rep: MutationReport) -> str:
    """Render a MutationReport as a terminal-friendly multi-line string."""
    lines: list[str] = []
    lines.append("PMAS mutation effect predictor")
    lines.append(f"  score_fn:        {rep.score_fn}")
    lines.append(f"  full threshold:  {rep.full_threshold:.4f}  (length-aware)")
    lines.append(f"  hex threshold:   {rep.hex_threshold:.4f}  (Youden-J on WaltzDB 2.0)")
    lines.append("")
    lines.append("Mutations:")
    for m in rep.mutations:
        lines.append(f"  {m}")
    lines.append("")

    L = len(rep.wt_sequence)
    lines.append(f"Wildtype  ({L} aa):")
    lines.append(f"  {rep.wt_sequence}")
    lines.append(f"Mutant    ({len(rep.mt_sequence)} aa):")
    lines.append(f"  {rep.mt_sequence}")
    lines.append("")

    sign_full = _arrow(rep.full_delta)
    lines.append("Full-sequence score:")
    lines.append(f"  WT:    {rep.full_wt_score:>8.4f}  ({rep.full_wt_call})")
    lines.append(f"  MT:    {rep.full_mt_score:>8.4f}  ({rep.full_mt_call})")
    lines.append(f"  delta: {rep.full_delta:>+8.4f}  {sign_full}")
    lines.append("")

    if rep.n_hex_windows > 0:
        lines.append("Max-hex window:")
        lines.append(
            f"  WT:  pos {rep.max_hex_wt_position:>4}  {rep.max_hex_wt_seq}  "
            f"score {rep.max_hex_wt_score:.4f}"
        )
        lines.append(
            f"  MT:  pos {rep.max_hex_mt_position:>4}  {rep.max_hex_mt_seq}  "
            f"score {rep.max_hex_mt_score:.4f}"
        )
        lines.append("")

        lines.append("Hex-window summary:")
        lines.append(f"  total windows:                  {rep.n_hex_windows}")
        lines.append(f"  amyloid WT:                     {rep.n_amyloid_wt}")
        lines.append(f"  amyloid MT:                     {rep.n_amyloid_mt}")
        lines.append(f"  rescued (WT amy -> MT not):     {rep.n_rescued}")
        lines.append(f"  created (WT not -> MT amy):     {rep.n_created}")
        lines.append("")

        if rep.overlapping_hex_diffs:
            lines.append("Hex windows overlapping mutation site:")
            lines.append(
                f"  {'pos':>4}  {'WT_hex':<6}  {'MT_hex':<6}  "
                f"{'WT':>7}  {'MT':>7}  {'delta':>8}  transition"
            )
            lines.append(
                f"  {'-'*4}  {'-'*6}  {'-'*6}  "
                f"{'-'*7}  {'-'*7}  {'-'*8}  {'-'*16}"
            )
            for d in rep.overlapping_hex_diffs:
                lines.append(
                    f"  {d.position:>4}  {d.wt_hex:<6}  {d.mt_hex:<6}  "
                    f"{d.wt_score:>7.4f}  {d.mt_score:>7.4f}  "
                    f"{d.delta:>+8.4f}  {d.transition}"
                )
        else:
            lines.append("No hex windows overlap the mutation site (none affected).")
    else:
        lines.append(f"Sequence shorter than {HEX} residues: no hex-window analysis.")

    if rep.wt_structural_summary is not None and rep.structural_diff is not None:
        lines.append("")
        lines.append(format_structural_section(
            rep.wt_structural_summary,
            rep.structural_diff,
            hex_delta=rep.full_delta,
        ))

    return "\n".join(lines)


def _arrow(delta: float) -> str:
    if delta > 0:
        return "(score up)"
    if delta < 0:
        return "(score down)"
    return "(no change)"


def _cli() -> int:
    p = argparse.ArgumentParser(
        description="PMAS mutation effect predictor",
        epilog=(
            "Examples:\n"
            "  python tools/mutation_scorer.py KLVFFAE F4A\n"
            "  python tools/mutation_scorer.py KLVFFAE F4A,V3I --json\n"
            "  python tools/mutation_scorer.py "
            "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA E22G\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("sequence", nargs="?",
                   help="wildtype peptide or protein sequence (one-letter codes)")
    p.add_argument("mutations", nargs="?",
                   help="comma- or space-separated mutations, e.g. 'F4A' or 'F4A,V3I'")
    p.add_argument("--sequence", dest="sequence_flag",
                   help="alternative to positional argument")
    p.add_argument("--mutations", dest="mutations_flag",
                   help="alternative to positional argument")
    p.add_argument("--score-fn", default="amyloid_v1",
                   help=f"score function (default amyloid_v1; "
                        f"available: {list(SCORE_FN_REGISTRY)})")
    p.add_argument("--params", default=str(DEFAULT_PARAMS_PATH),
                   help="path to parameters.yml")
    p.add_argument("--json", action="store_true",
                   help="emit JSON instead of human-readable output")
    args = p.parse_args()

    seq = args.sequence_flag or args.sequence
    muts = args.mutations_flag or args.mutations
    if not seq:
        p.error("provide a wildtype sequence (positional or --sequence)")
    if not muts:
        p.error("provide a mutation spec (positional or --mutations)")

    params = load_parameters(args.params)
    rep = compare_mutations(seq, muts, params=params, score_fn=args.score_fn)

    if args.json:
        print(json.dumps(rep.to_dict(), indent=2))
    else:
        print(format_human_report(rep))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(_cli())
    except (ValueError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(1)
