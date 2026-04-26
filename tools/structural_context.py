"""
PMAS structural-context sidecar.

Annotates a sequence with three canonical biochemistry features that PMAS
itself does not consume:

  1. Per-residue secondary-structure preference. Each residue is mapped to
     one of five chemical classes (ALPHA, BETA, CAP, BREAK, EITHER) based
     on Cβ-branching, aromaticity, charge, and chain-break behavior. The
     class assignment matches the direction of Chou & Fasman 1974
     P_alpha/P_beta tables for 19 of 20 standard amino acids.
  2. Per-residue mechanical impedance Z = sqrt(M_r * k_eff), where M_r is
     residue molar mass and k_eff is per-residue rotational rigidity from
     the Ramachandran density widths in Hovmöller, Zhou & Ohlson 2002.
     Adjacent-pair impedance mismatch |Gamma|^2 = ((Z_i - Z_{i+1}) /
     (Z_i + Z_{i+1}))^2 above 0.20 marks stiffness discontinuities that
     disfavor regular helical packing.
  3. Beta-anchor cluster regions: stretches of >= 3 residues drawn from
     the beta-strand-forming set {V, I, T, F, Y, W, C} within a
     7-residue window. Cβ-branched (V, I, T), aromatic (F, Y, W), and
     thiol (C) side chains are textbook strand-formers per Chou & Fasman
     1974 P_beta values.

These three annotations are diagnostic only. They do not enter the PMAS
hex score. Their purpose is to flag mutations whose biological effect may
operate through structural mechanisms (helix destabilization, chain-break
introduction, α/β preference flip) outside PMAS's local hex-propensity
surface.

Use as a sidecar to:

    mutation_scorer.compare_mutations:
        attaches structural_summary, structural_diff, risk_level, and a
        narrative_tag classifying whether the biology is hex-propensity
        dominant, structurally driven, or a mix.

    visualize.plot_*:
        per-residue class-colored x-tick labels and an optional
        Z-impedance side panel plus anchor-cluster shading.

CLI usage:

    python tools/structural_context.py KLVFFAEDVGSNKGAII
    python tools/structural_context.py SEQUENCE E22Q --hex-delta 0.041
    python tools/structural_context.py SEQUENCE E22Q --json

References:

    Chou, P.Y. & Fasman, G.D. (1974). Conformational parameters for
        amino acids in helical, β-sheet, and random coil regions
        calculated from proteins. Biochemistry 13, 211-222.
    Pauling, L. & Corey, R.B. (1951). Configurations of polypeptide
        chains with favored orientations around single bonds. PNAS 37,
        729-740.
    Hovmöller, S., Zhou, T. & Ohlson, T. (2002). Conformations of amino
        acids in protein structures. Acta Cryst. D58, 768-776.
    Eisenberg, D., Schwarz, E., Komaromy, M. & Wall, R. (1984). Analysis
        of membrane and surface protein sequences with the hydrophobic
        moment plot. J. Mol. Biol. 179, 125-142.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Iterable, Sequence

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tools.score_engine import VALID_RESIDUES  # noqa: E402


# ---------------------------------------------------------------------------
# Class taxonomy.
# ---------------------------------------------------------------------------

CLASS_ALPHA = "ALPHA"
CLASS_BETA = "BETA"
CLASS_CAP = "CAP"
CLASS_BREAK = "BREAK"
CLASS_EITHER = "EITHER"

CLASS_LABELS = (CLASS_ALPHA, CLASS_BETA, CLASS_CAP, CLASS_BREAK, CLASS_EITHER)

# Chemical class membership.
CB_BRANCHED = frozenset({"V", "I", "T"})
AROMATIC = frozenset({"F", "Y", "W"})
CHARGED = frozenset({"E", "D", "K", "R"})
LINEAR_HYDROPHOBIC = frozenset({"A", "L", "M"})
SMALL_POLAR_CAP = frozenset({"N", "S", "Q"})
BREAKERS = frozenset({"G", "P"})
THIOL = frozenset({"C"})
HISTIDINE = frozenset({"H"})

# Composite set of beta-strand anchors (Chou-Fasman 1974 high-P_beta residues).
BETA_ANCHORS = CB_BRANCHED | AROMATIC | THIOL


# ---------------------------------------------------------------------------
# Per-residue mechanical impedance Z = sqrt(M_r * k_eff).
#
# Z_TABLE values are the per-residue product of canonical residue molar mass
# (M_r in Daltons) and a rotational rigidity k_eff derived from Ramachandran
# density widths in Hovmöller, Zhou & Ohlson 2002 (Acta Cryst. D58, 768-776),
# then square-rooted to give units of impedance (sqrt(mass * stiffness)).
# Numbers are unitless within this scale (only ratios feed the mismatch
# formula). Sorted ascending in commentary for human inspection.
# ---------------------------------------------------------------------------

Z_TABLE: dict[str, float] = {
    "G": 4.14,
    "A": 8.43,
    "S": 8.61,
    "C": 9.63,
    "T": 9.80,
    "N": 9.55,
    "D": 9.89,
    "L": 10.37,
    "Q": 10.43,
    "K": 10.43,
    "V": 10.43,
    "E": 10.47,
    "M": 10.86,
    "I": 10.91,
    "H": 11.41,
    "R": 11.52,
    "F": 12.13,
    "Y": 12.78,
    "P": 13.77,
    "W": 13.97,
}

# Empirical threshold on the squared impedance reflection coefficient
# |Gamma|^2 = ((Z_i - Z_{i+1}) / (Z_i + Z_{i+1}))^2 above which the
# adjacent-residue pair is flagged as a stiffness discontinuity. The
# 0.20 cutoff corresponds to a roughly 2.8x impedance ratio.
Z_BREAK_THRESHOLD = 0.20

# Anchor-cluster window defaults: at least min_anchors beta-anchor
# residues within a sliding window of `window` residues.
DEFAULT_ANCHOR_MIN = 3
DEFAULT_ANCHOR_WINDOW = 7


# ---------------------------------------------------------------------------
# Risk classification thresholds.
# ---------------------------------------------------------------------------

# Hex-delta magnitude considered "no signal" in the narrative tag. Below
# this magnitude the hex score is treated as effectively flat. The number
# is small relative to the typical disease-mutation hex delta (~0.01 to
# 0.05 in the v0.5 calibration) and is set so that A53T's -0.002 delta
# correctly classifies as neutral rather than as a meaningful negative.
DEFAULT_HEX_DELTA_EPS = 0.005


# ---------------------------------------------------------------------------
# Public dataclasses.
# ---------------------------------------------------------------------------


@dataclass
class StructuralSummary:
    sequence: str
    classes: list[str]                 # per-residue class label
    z_values: list[float]              # per-residue impedance
    z_break_positions: list[int]       # 1-indexed: gap between residue p and p+1 above threshold
    anchor_cluster_positions: list[int]  # 1-indexed residue positions inside any cluster

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class StructuralFlip:
    position: int          # 1-indexed
    wt_residue: str
    mt_residue: str
    wt_class: str
    mt_class: str
    flip_kind: str         # "none", "break_intro", "break_remove", "ab_flip", "softening", "either", "other"

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class StructuralDiff:
    flips: list = field(default_factory=list)                       # list[StructuralFlip]
    z_breaks_added: list = field(default_factory=list)              # list[int], 1-indexed gaps gained in MT
    z_breaks_removed: list = field(default_factory=list)            # list[int], 1-indexed gaps lost in MT
    cluster_residues_added: list = field(default_factory=list)      # list[int], residue positions newly in clusters in MT
    cluster_residues_removed: list = field(default_factory=list)    # list[int], residue positions no longer in clusters in MT
    risk_level: str = "low"                                         # "low" / "medium" / "high"
    narrative_tag: str = ""                                         # machine-readable narrative tag
    narrative_text: str = ""                                        # one-line human description

    def to_dict(self) -> dict:
        out = asdict(self)
        # Ensure flip dicts (already converted by asdict on dataclass).
        return out


# ---------------------------------------------------------------------------
# Class assignment.
# ---------------------------------------------------------------------------


def residue_preference(aa: str) -> str:
    """Return the secondary-structure preference class for a single residue.

    ALPHA  : charged (D, E, K, R) and linear hydrophobic (A, L, M).
    BETA   : Cβ-branched (V, I, T), aromatic (F, Y, W), and thiol (C).
    CAP    : small polar (N, S, Q).
    BREAK  : helix-disrupting (G, P).
    EITHER : histidine (H), which is borderline by P_alpha/P_beta.
    """
    if not isinstance(aa, str) or len(aa) != 1:
        raise ValueError(f"residue_preference expects a single residue letter, got {aa!r}")
    a = aa.upper()
    if a in BREAKERS:
        return CLASS_BREAK
    if a in CB_BRANCHED:
        return CLASS_BETA
    if a in AROMATIC:
        return CLASS_BETA
    if a in CHARGED:
        return CLASS_ALPHA
    if a in LINEAR_HYDROPHOBIC:
        return CLASS_ALPHA
    if a in SMALL_POLAR_CAP:
        return CLASS_CAP
    if a in THIOL:
        return CLASS_BETA
    if a in HISTIDINE:
        return CLASS_EITHER
    raise ValueError(f"residue_preference: non-standard residue {aa!r}")


def per_residue_classes(seq: str) -> list[str]:
    return [residue_preference(c) for c in seq.upper()]


# ---------------------------------------------------------------------------
# Mechanical impedance.
# ---------------------------------------------------------------------------


def per_residue_z(seq: str) -> list[float]:
    out = []
    for c in seq.upper():
        if c not in Z_TABLE:
            raise ValueError(f"per_residue_z: non-standard residue {c!r}")
        out.append(Z_TABLE[c])
    return out


def z_breaks(
    seq: str,
    threshold: float = Z_BREAK_THRESHOLD,
) -> list[int]:
    """Return 1-indexed positions p such that the i = p, i+1 = p + 1 pair
    has |Gamma|^2 > threshold.

    A break at position p means the bond between residue p and residue p+1
    sits at an impedance discontinuity above the supplied threshold.
    """
    z = per_residue_z(seq)
    out: list[int] = []
    for i in range(len(z) - 1):
        denom = z[i] + z[i + 1]
        if denom <= 0.0:
            continue
        gsq = ((z[i] - z[i + 1]) / denom) ** 2
        if gsq > threshold:
            out.append(i + 1)
    return out


# ---------------------------------------------------------------------------
# Beta-anchor clusters.
# ---------------------------------------------------------------------------


def anchor_clusters(
    seq: str,
    min_anchors: int = DEFAULT_ANCHOR_MIN,
    window: int = DEFAULT_ANCHOR_WINDOW,
) -> list[int]:
    """Return 1-indexed residue positions belonging to a cluster.

    A cluster is a contiguous span (lo .. hi) of residues such that there
    exist at least `min_anchors` beta-anchor residues (V, I, T, F, Y, W, C)
    within the span and the span length hi - lo + 1 <= window.
    """
    s = seq.upper()
    n = len(s)
    if min_anchors <= 0 or window <= 0:
        return []
    anchor_idx_zero = [i for i, c in enumerate(s) if c in BETA_ANCHORS]
    in_cluster: set[int] = set()
    for i in range(len(anchor_idx_zero) - min_anchors + 1):
        lo = anchor_idx_zero[i]
        hi = anchor_idx_zero[i + min_anchors - 1]
        if hi - lo < window:
            for j in range(lo, hi + 1):
                in_cluster.add(j + 1)  # 1-indexed
    if 0 < len(in_cluster) < n + 1:
        return sorted(in_cluster)
    return sorted(in_cluster)


# ---------------------------------------------------------------------------
# Sequence summary.
# ---------------------------------------------------------------------------


def structural_summary(seq: str) -> StructuralSummary:
    cleaned = seq.upper()
    invalid = [c for c in cleaned if c not in VALID_RESIDUES]
    if invalid:
        raise ValueError(
            f"structural_summary: non-standard residues in sequence: {sorted(set(invalid))}"
        )
    if not cleaned:
        raise ValueError("structural_summary: empty sequence")
    classes = per_residue_classes(cleaned)
    z = per_residue_z(cleaned)
    breaks = z_breaks(cleaned)
    clusters = anchor_clusters(cleaned)
    return StructuralSummary(
        sequence=cleaned,
        classes=classes,
        z_values=[round(v, 4) for v in z],
        z_break_positions=breaks,
        anchor_cluster_positions=clusters,
    )


# ---------------------------------------------------------------------------
# Mutation diff and risk classification.
# ---------------------------------------------------------------------------


def _classify_flip(wt_class: str, mt_class: str) -> str:
    if wt_class == mt_class:
        return "none"
    if mt_class == CLASS_BREAK and wt_class != CLASS_BREAK:
        return "break_intro"
    if wt_class == CLASS_BREAK and mt_class != CLASS_BREAK:
        return "break_remove"
    pair = {wt_class, mt_class}
    if pair == {CLASS_ALPHA, CLASS_BETA}:
        return "ab_flip"
    if CLASS_CAP in pair and (CLASS_ALPHA in pair or CLASS_BETA in pair):
        return "softening"
    if CLASS_EITHER in pair:
        return "either"
    return "other"


def _risk_level(flips: Sequence[StructuralFlip]) -> str:
    kinds = {f.flip_kind for f in flips if f.flip_kind != "none"}
    if "break_intro" in kinds or "ab_flip" in kinds:
        return "high"
    if "break_remove" in kinds or "softening" in kinds:
        return "medium"
    if kinds:
        return "low"
    return "low"


def mutation_structural_diff(
    wt_seq: str,
    mt_seq: str,
    mutation_positions: Sequence[int],
) -> StructuralDiff:
    """Compare the WT and MT structural annotations.

    `mutation_positions` is a sequence of 1-indexed positions where the
    sequences differ (caller is responsible for supplying these; the
    function does not infer them so that no-op edits remain reportable).

    Returns a StructuralDiff with class-flip records, Z-break gain/loss
    relative to the WT break set, anchor-cluster residue gain/loss, the
    overall risk level, and an empty narrative_tag/narrative_text pair
    that the caller fills via narrative_tag().
    """
    wt = wt_seq.upper()
    mt = mt_seq.upper()
    if len(wt) != len(mt):
        raise ValueError(
            f"mutation_structural_diff: WT/MT length mismatch ({len(wt)} vs {len(mt)})"
        )

    flips: list[StructuralFlip] = []
    for pos in mutation_positions:
        if pos < 1 or pos > len(wt):
            raise ValueError(
                f"mutation_structural_diff: position {pos} out of bounds for length {len(wt)}"
            )
        wr = wt[pos - 1]
        mr = mt[pos - 1]
        wc = residue_preference(wr)
        mc = residue_preference(mr)
        flips.append(StructuralFlip(
            position=pos,
            wt_residue=wr,
            mt_residue=mr,
            wt_class=wc,
            mt_class=mc,
            flip_kind=_classify_flip(wc, mc),
        ))

    wt_breaks = set(z_breaks(wt))
    mt_breaks = set(z_breaks(mt))
    z_added = sorted(mt_breaks - wt_breaks)
    z_removed = sorted(wt_breaks - mt_breaks)

    wt_cluster = set(anchor_clusters(wt))
    mt_cluster = set(anchor_clusters(mt))
    cl_added = sorted(mt_cluster - wt_cluster)
    cl_removed = sorted(wt_cluster - mt_cluster)

    diff = StructuralDiff(
        flips=flips,
        z_breaks_added=z_added,
        z_breaks_removed=z_removed,
        cluster_residues_added=cl_added,
        cluster_residues_removed=cl_removed,
        risk_level=_risk_level(flips),
    )
    return diff


# ---------------------------------------------------------------------------
# Narrative classification.
# ---------------------------------------------------------------------------

NARRATIVE_HEX_DOMINANT = "hex_propensity_dominant"
NARRATIVE_HEX_MILD = "hex_propensity_mild_softening"
NARRATIVE_MIXED = "mixed_mechanisms"
NARRATIVE_STRUCTURAL_SOFTENING = "structural_softening_dominant"
NARRATIVE_STRUCTURAL_DOMINANT = "structural_mechanism_dominant"
NARRATIVE_NO_SIGNAL = "no_pmas_signal"
NARRATIVE_NEGATIVE_HEX = "no_pmas_signal_negative_hex"

NARRATIVE_TEXT = {
    NARRATIVE_HEX_DOMINANT:
        "Hex-propensity dominant: PMAS captures the dominant mechanism. "
        "No structural class change at the mutation site.",
    NARRATIVE_HEX_MILD:
        "Primarily hex-propensity, with mild structural softening at the "
        "mutation site. PMAS captures the leading effect.",
    NARRATIVE_MIXED:
        "Mixed mechanisms: positive hex-propensity shift accompanied by a "
        "significant structural class change. PMAS captures part of the "
        "effect and the structural flag indicates additional risk.",
    NARRATIVE_STRUCTURAL_SOFTENING:
        "Structural softening at the mutation site with little hex shift. "
        "If the literature reports increased aggregation, the mechanism "
        "is likely outside PMAS's local hex-propensity surface.",
    NARRATIVE_STRUCTURAL_DOMINANT:
        "Structural mechanism dominant: chain-break introduction or alpha/"
        "beta preference flip with no positive hex signal. PMAS is "
        "outside its applicability domain for this mutation; rely on the "
        "structural-flag interpretation.",
    NARRATIVE_NO_SIGNAL:
        "No PMAS-detectable change. Hex score and structural class both "
        "essentially unchanged.",
    NARRATIVE_NEGATIVE_HEX:
        "PMAS predicts reduced hex propensity with no structural class "
        "change. Aggregation risk is reduced according to the local "
        "hex-propensity surface.",
}


def narrative_tag(
    diff: StructuralDiff,
    hex_delta: float,
    hex_delta_eps: float = DEFAULT_HEX_DELTA_EPS,
) -> tuple[str, str]:
    """Classify the mutation as hex-driven, structural, mixed, or null.

    Returns (tag, human_text). The tag is one of the seven NARRATIVE_*
    constants. The human_text is a single-line description suitable for
    embedding in the mutation_scorer human-report block.
    """
    risk = diff.risk_level
    positive_hex = hex_delta > hex_delta_eps
    negative_hex = hex_delta < -hex_delta_eps

    if risk == "high":
        if positive_hex:
            tag = NARRATIVE_MIXED
        else:
            tag = NARRATIVE_STRUCTURAL_DOMINANT
    elif risk == "medium":
        if positive_hex:
            tag = NARRATIVE_HEX_MILD
        else:
            tag = NARRATIVE_STRUCTURAL_SOFTENING
    else:
        if positive_hex:
            tag = NARRATIVE_HEX_DOMINANT
        elif negative_hex:
            tag = NARRATIVE_NEGATIVE_HEX
        else:
            tag = NARRATIVE_NO_SIGNAL

    return tag, NARRATIVE_TEXT[tag]


def attach_narrative(diff: StructuralDiff, hex_delta: float,
                     hex_delta_eps: float = DEFAULT_HEX_DELTA_EPS) -> StructuralDiff:
    """In-place attach narrative_tag and narrative_text to diff."""
    tag, text = narrative_tag(diff, hex_delta, hex_delta_eps)
    diff.narrative_tag = tag
    diff.narrative_text = text
    return diff


# ---------------------------------------------------------------------------
# Human-readable rendering.
# ---------------------------------------------------------------------------


def format_structural_section(
    summary: StructuralSummary,
    diff: StructuralDiff | None = None,
    *,
    hex_delta: float | None = None,
) -> str:
    """Render a multi-line block describing the structural annotation.

    If a diff is provided, the block also lists per-mutation class flips,
    Z-break and anchor-cluster changes, the risk level, and the narrative
    tag (computed from `hex_delta` if narrative_tag has not already been
    attached to the diff).
    """
    lines: list[str] = []
    lines.append("Structural-context sidecar (Chou-Fasman 1974, Hovmöller 2002):")
    lines.append(f"  sequence length:           {len(summary.sequence)} aa")
    class_counts = {label: 0 for label in CLASS_LABELS}
    for c in summary.classes:
        class_counts[c] = class_counts.get(c, 0) + 1
    counts_str = ", ".join(f"{k}={v}" for k, v in class_counts.items())
    lines.append(f"  class composition:         {counts_str}")
    lines.append(f"  Z-impedance breaks:        {len(summary.z_break_positions)} pair(s)")
    lines.append(f"  beta-anchor cluster span:  {len(summary.anchor_cluster_positions)} residue(s)")
    lines.append("")

    if diff is None:
        return "\n".join(lines)

    if not diff.narrative_tag and hex_delta is not None:
        attach_narrative(diff, hex_delta)

    lines.append("Mutation structural diff:")
    if diff.flips:
        lines.append(
            f"  {'pos':>4}  {'WT':>4}  {'MT':>4}  "
            f"{'WT class':<8}  {'MT class':<8}  flip_kind"
        )
        lines.append(
            f"  {'-'*4}  {'-'*4}  {'-'*4}  "
            f"{'-'*8}  {'-'*8}  {'-'*12}"
        )
        for f in diff.flips:
            lines.append(
                f"  {f.position:>4}  {f.wt_residue:>4}  {f.mt_residue:>4}  "
                f"{f.wt_class:<8}  {f.mt_class:<8}  {f.flip_kind}"
            )
    else:
        lines.append("  (no mutations)")
    lines.append("")

    lines.append(
        f"  Z-break gaps added:        "
        f"{diff.z_breaks_added if diff.z_breaks_added else 'none'}"
    )
    lines.append(
        f"  Z-break gaps removed:      "
        f"{diff.z_breaks_removed if diff.z_breaks_removed else 'none'}"
    )
    lines.append(
        f"  anchor-cluster gained:     "
        f"{diff.cluster_residues_added if diff.cluster_residues_added else 'none'}"
    )
    lines.append(
        f"  anchor-cluster lost:       "
        f"{diff.cluster_residues_removed if diff.cluster_residues_removed else 'none'}"
    )
    lines.append("")

    lines.append(f"  risk level:                {diff.risk_level}")
    if diff.narrative_tag:
        lines.append(f"  narrative tag:             {diff.narrative_tag}")
        lines.append(f"  diagnostic note:           {diff.narrative_text}")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# CLI.
# ---------------------------------------------------------------------------


_MUTATION_RE = re.compile(r"^([A-Za-z])(\d+)([A-Za-z])$")


def _parse_cli_mutations(spec: str) -> list[tuple[int, str, str]]:
    tokens = [t for t in re.split(r"[,\s]+", spec.strip()) if t]
    out: list[tuple[int, str, str]] = []
    for tok in tokens:
        m = _MUTATION_RE.match(tok)
        if not m:
            raise ValueError(f"Invalid mutation '{tok}'. Expected <WT><pos><MT>.")
        wt = m.group(1).upper()
        pos = int(m.group(2))
        mt = m.group(3).upper()
        out.append((pos, wt, mt))
    return out


def _apply_cli_mutations(seq: str, muts: Sequence[tuple[int, str, str]]) -> str:
    s = list(seq.upper())
    seen: set[int] = set()
    for pos, wt, mt in muts:
        if pos < 1 or pos > len(s):
            raise ValueError(f"position {pos} out of bounds for length {len(s)}")
        if s[pos - 1] != wt:
            raise ValueError(
                f"position {pos} expected wildtype {wt}, sequence has {s[pos - 1]}"
            )
        if pos in seen:
            raise ValueError(f"duplicate position {pos} in mutation spec")
        seen.add(pos)
        s[pos - 1] = mt
    return "".join(s)


def _cli() -> int:
    p = argparse.ArgumentParser(
        description="PMAS structural-context sidecar (Chou-Fasman / Hovmöller annotations)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  python tools/structural_context.py KLVFFAEDVGSNKGAII\n"
            "  python tools/structural_context.py "
            "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA E22Q --hex-delta 0.041\n"
        ),
    )
    p.add_argument("sequence", help="amino-acid sequence (one-letter codes)")
    p.add_argument("mutations", nargs="?",
                   help="optional mutation spec, e.g. F4A or E22Q,A21G")
    p.add_argument("--hex-delta", type=float, default=0.0,
                   help="hex-score delta (PMAS) used to label the narrative tag")
    p.add_argument("--hex-delta-eps", type=float, default=DEFAULT_HEX_DELTA_EPS,
                   help=f"epsilon below which hex_delta is treated as zero "
                        f"(default {DEFAULT_HEX_DELTA_EPS})")
    p.add_argument("--json", action="store_true",
                   help="emit JSON instead of human-readable output")
    args = p.parse_args()

    seq = args.sequence.upper().strip()
    invalid = set(seq) - VALID_RESIDUES
    if invalid:
        p.error(f"sequence contains non-standard residues: {sorted(invalid)}")
    summary = structural_summary(seq)

    diff: StructuralDiff | None = None
    if args.mutations:
        try:
            muts = _parse_cli_mutations(args.mutations)
            mt_seq = _apply_cli_mutations(seq, muts)
        except ValueError as e:
            p.error(str(e))
            return 2  # unreachable but quiets the type checker
        positions = [pos for pos, _, _ in muts]
        diff = mutation_structural_diff(seq, mt_seq, positions)
        attach_narrative(diff, args.hex_delta, args.hex_delta_eps)

    if args.json:
        out = {"summary": summary.to_dict()}
        if diff is not None:
            out["diff"] = diff.to_dict()
            out["hex_delta"] = args.hex_delta
        print(json.dumps(out, indent=2))
    else:
        print(format_structural_section(summary, diff, hex_delta=args.hex_delta))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(_cli())
    except (ValueError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(1)
