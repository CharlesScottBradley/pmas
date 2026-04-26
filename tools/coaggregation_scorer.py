"""
PMAS co-aggregation scorer — first-pass two-sequence interaction scorer.

Given two protein sequences, this tool reports the chemistry-and-
structural-class compatibility of their amyloid hex hotspots — the
combinations of (β-propensity, hydrophobicity, charge, breaker) plus
the per-residue Chou-Fasman class assignment that two hex windows
must share for one to template the other in a cross-β fibril.

Library API:

    from tools.coaggregation_scorer import compare_pair
    rep = compare_pair(seq_a, seq_b, label_a="abeta42", label_b="tau_2N4R")
    print(format_human_report(rep))

CLI usage:

    python tools/coaggregation_scorer.py SEQ_A SEQ_B
    python tools/coaggregation_scorer.py --fasta-pair pair.fasta
    python tools/coaggregation_scorer.py SEQ_A SEQ_B --json

Pair similarity definition. For each pair (a, b) of length-HEX hex
windows that score above the amyloid hex threshold in their respective
sequences, the similarity is

    similarity(a, b) = w_class * class_match(a, b)
                     + w_chemistry * chemistry_similarity(a, b)
                     + w_identity * residue_identity(a, b)

with default weights (0.50, 0.40, 0.10). class_match is the fraction
of positions whose Chou-Fasman / Cβ-branching class agrees between
the two hexes. chemistry_similarity is `1 - euclidean / max_d` over
the four-feature PMAS component vector
(mean_beta, mean_hydro, 1 - f_charged, 1 - max(f_G_int, f_P_int)),
normalised to a [0, 1] range. residue_identity is the fraction of
positions with literal same residue.

Reported aggregates: max similarity over all pairs (`max_similarity`),
mean over the top-10 pairs (`mean_top10_similarity`), count of pairs
above the compat threshold (`n_compat_pairs`), and the asymmetric
nucleation scores `score_a_to_b` / `score_b_to_a` (for each hotspot
in the substrate sequence, the maximum compatibility against any
hotspot in the template sequence; mean across all substrate
hotspots).

Narrative tag classifies the pair into one of eight buckets that
combine the hotspot counts (n_a, n_b) with the max-similarity bin:

    cross_seeding_compatible   max_similarity >= 0.85, n_compat >= 1
    mixed_compatibility        0.65 <= max_similarity < 0.85
    low_compatibility          max_similarity < 0.65, both n > 0
    homotypic_dominant_a       n_a > 2*n_b, max_similarity < 0.85
    homotypic_dominant_b       n_b > 2*n_a, max_similarity < 0.85
    single_template_a          n_a > 0, n_b == 0
    single_template_b          n_a == 0, n_b > 0
    unlikely_pair              n_a == 0 AND n_b == 0

Applicability boundary. PMAS scores hex chemistry, not solvent
accessibility. Globular non-amyloid proteins (lysozyme, ubiquitin,
beta-2-microglobulin) carry hex windows above threshold whose in vivo
behaviour is folded-core protection rather than exposed amyloid
templating. The cross-aggregation similarity therefore reports
compatibility *given* both regions are accessible. Users should
combine this score with disorder predictors (IUPred / PONDR) and
structural data (PDB / AlphaFold) for in-vivo cross-seeding prediction.
This is an explicit out-of-scope claim, not a hidden assumption.

References:

    Pauling, L. & Corey, R.B. (1951). Configurations of polypeptide
        chains with favored orientations around single bonds.
        PNAS 37, 729-740.
    Chou, P.Y. & Fasman, G.D. (1974). Conformational parameters for
        amino acids in helical, β-sheet, and random coil regions
        calculated from proteins. Biochemistry 13, 211-222.
    Eisenberg, D., Schwarz, E., Komaromy, M. & Wall, R. (1984).
        Analysis of membrane and surface protein sequences with
        the hydrophobic moment plot. J. Mol. Biol. 179, 125-142.
    Giasson, B.I. et al. (2003). Initiation and synergistic
        fibrillization of tau and alpha-synuclein.
        Science 300, 636-640.
    Lewis, J. et al. (2001). Enhanced neurofibrillary degeneration
        in transgenic mice expressing mutant tau and APP.
        Science 293, 1487-1491.
    Oskarsson, M.E. et al. (2015). In vivo seeding and cross-
        seeding of localized amyloidosis. Am J Pathol 185, 834-846.
"""

from __future__ import annotations

import argparse
import json
import math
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
)
from tools.proteome_scorer import HEX, sliding_hex_window  # noqa: E402
from tools.structural_context import per_residue_classes  # noqa: E402


# ---------------------------------------------------------------------------
# Similarity metric weights and thresholds.
# ---------------------------------------------------------------------------

WEIGHT_CLASS = 0.50
WEIGHT_CHEMISTRY = 0.40
WEIGHT_IDENTITY = 0.10

# Chemistry max distance (sets the slope of the euclidean -> similarity map).
# Empirical: typical inter-amyloid component-vector distance is 1-3 units;
# 15.0 keeps the chemistry term on a [0, 1] scale that does not saturate.
CHEMISTRY_MAX_DISTANCE = 15.0

# Compatibility thresholds for narrative classification.
COMPAT_PAIR_THRESHOLD = 0.75       # similarity considered "compatible"
CROSS_SEEDING_THRESHOLD = 0.85     # max sim above this -> cross_seeding_compatible
MIXED_LOW_THRESHOLD = 0.65         # max sim above this -> mixed_compatibility
DOMINANCE_RATIO = 2.0              # n_a >= ratio * n_b -> homotypic_dominant_a

# Number of top-similarity pairs averaged to produce mean_top10_similarity.
TOP_K_FOR_MEAN = 10


# ---------------------------------------------------------------------------
# Public dataclasses.
# ---------------------------------------------------------------------------


@dataclass
class HexHotspot:
    label: str         # parent sequence identifier
    position: int      # 1-indexed start of hex window
    hex_seq: str       # the 6-residue hex string
    score: float       # PMAS hex score
    components: dict   # mean_beta, mean_hydro, fraction_charged, ...

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class CoaggregationPair:
    a_position: int
    b_position: int
    a_hex: str
    b_hex: str
    a_score: float
    b_score: float
    similarity: float
    class_match: float          # fraction of positions with same Chou-Fasman class
    chemistry_similarity: float # 1 - normalised euclidean over 4 features
    residue_identity: float     # fraction of positions with same residue
    is_compatible: bool

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class CoaggregationReport:
    seq_a: str
    seq_b: str
    label_a: str
    label_b: str
    score_fn: str
    hex_threshold: float
    weight_class: float
    weight_chemistry: float
    weight_identity: float
    compat_threshold: float
    a_hotspots: list = field(default_factory=list)            # list[HexHotspot]
    b_hotspots: list = field(default_factory=list)            # list[HexHotspot]
    n_a_hotspots: int = 0
    n_b_hotspots: int = 0
    pairs_top_k: list = field(default_factory=list)           # list[CoaggregationPair]
    n_pairs: int = 0
    n_compat_pairs: int = 0
    max_similarity: float = 0.0
    mean_top10_similarity: float = 0.0
    score_a_to_b: float = 0.0   # mean over B-hotspots of best-A-template similarity
    score_b_to_a: float = 0.0   # mean over A-hotspots of best-B-template similarity
    narrative_tag: str = ""
    narrative_text: str = ""

    def to_dict(self) -> dict:
        return asdict(self)


# ---------------------------------------------------------------------------
# Hotspot enumeration.
# ---------------------------------------------------------------------------


def _validate_sequence(seq: str, label: str) -> str:
    s = seq.upper().strip()
    invalid = set(s) - VALID_RESIDUES
    if invalid:
        raise ValueError(
            f"Sequence '{label}' contains non-standard residues: {sorted(invalid)}"
        )
    if not s:
        raise ValueError(f"Sequence '{label}' is empty")
    return s


def find_hotspots(
    seq: str,
    params: dict,
    score_fn: str = "amyloid_v1",
    label: str = "seq",
) -> list:
    """Return all hex windows whose score is at or above the hex threshold.

    Each entry is a HexHotspot. Hex windows are defined by
    `tools.proteome_scorer.sliding_hex_window`; threshold is the v0.5
    length-aware Youden-J value at HEX = 6.
    """
    s = _validate_sequence(seq, label)
    if len(s) < HEX:
        return []
    fn_params = params["score_functions"][score_fn]["parameters"]
    threshold = _resolve_threshold(fn_params, HEX)
    windows = sliding_hex_window(s, params, score_fn=score_fn)
    out: list[HexHotspot] = []
    for pos, hex_seq, score, comps in windows:
        if score >= threshold:
            out.append(HexHotspot(
                label=label,
                position=pos,
                hex_seq=hex_seq,
                score=round(score, 6),
                components={k: v for k, v in comps.items()},
            ))
    return out


# ---------------------------------------------------------------------------
# Pair similarity primitives.
# ---------------------------------------------------------------------------


def _to_features(comps: dict) -> tuple[float, float, float, float]:
    """Map a hex-window components dict to the 4-feature PMAS vector."""
    g = comps.get("fraction_interior_G", 0.0)
    p = comps.get("fraction_interior_P", 0.0)
    return (
        float(comps.get("mean_beta_propensity", 0.0)),
        float(comps.get("mean_hydrophobicity", 0.0)),
        1.0 - float(comps.get("fraction_charged", 0.0)),
        1.0 - max(g, p),
    )


def _euclidean(v1: Sequence[float], v2: Sequence[float]) -> float:
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(v1, v2)))


def chemistry_similarity(a_components: dict, b_components: dict,
                         max_distance: float = CHEMISTRY_MAX_DISTANCE) -> float:
    """Map the 4-feature euclidean distance to a [0, 1] similarity score.

    similarity = max(0, 1 - d / max_distance). With max_distance = 15.0,
    typical amyloid-vs-amyloid pairs land near 0.95 and amyloid-vs-random
    pairs land near 0.85.
    """
    d = _euclidean(_to_features(a_components), _to_features(b_components))
    return max(0.0, 1.0 - d / max_distance)


def class_match(a_hex: str, b_hex: str) -> float:
    """Fraction of positions where Chou-Fasman classes agree."""
    if len(a_hex) != len(b_hex):
        raise ValueError(
            f"class_match: hex length mismatch {len(a_hex)} vs {len(b_hex)}"
        )
    if not a_hex:
        return 0.0
    ca = per_residue_classes(a_hex)
    cb = per_residue_classes(b_hex)
    return sum(1 for x, y in zip(ca, cb) if x == y) / len(ca)


def residue_identity(a_hex: str, b_hex: str) -> float:
    """Fraction of positions with the same residue letter."""
    if len(a_hex) != len(b_hex):
        raise ValueError(
            f"residue_identity: hex length mismatch {len(a_hex)} vs {len(b_hex)}"
        )
    if not a_hex:
        return 0.0
    a = a_hex.upper()
    b = b_hex.upper()
    return sum(1 for x, y in zip(a, b) if x == y) / len(a)


def hex_pair_similarity(a: HexHotspot, b: HexHotspot,
                        weight_class: float = WEIGHT_CLASS,
                        weight_chemistry: float = WEIGHT_CHEMISTRY,
                        weight_identity: float = WEIGHT_IDENTITY) -> CoaggregationPair:
    """Score the structural / chemical compatibility of two hex hotspots."""
    cm = class_match(a.hex_seq, b.hex_seq)
    cs = chemistry_similarity(a.components, b.components)
    rid = residue_identity(a.hex_seq, b.hex_seq)
    sim = (
        weight_class * cm
        + weight_chemistry * cs
        + weight_identity * rid
    )
    return CoaggregationPair(
        a_position=a.position,
        b_position=b.position,
        a_hex=a.hex_seq,
        b_hex=b.hex_seq,
        a_score=a.score,
        b_score=b.score,
        similarity=round(sim, 6),
        class_match=round(cm, 6),
        chemistry_similarity=round(cs, 6),
        residue_identity=round(rid, 6),
        is_compatible=sim >= COMPAT_PAIR_THRESHOLD,
    )


# ---------------------------------------------------------------------------
# Asymmetric nucleation scores.
# ---------------------------------------------------------------------------


def _best_template_for(b_hot: HexHotspot, a_hot: list) -> float:
    """For one substrate hotspot b, the maximum similarity against any A-template."""
    if not a_hot:
        return 0.0
    return max(hex_pair_similarity(a, b_hot).similarity for a in a_hot)


def _asymmetric_score(template: list, substrate: list) -> float:
    """Mean over substrate hotspots of best-template similarity. 0 if either empty."""
    if not template or not substrate:
        return 0.0
    return sum(_best_template_for(s, template) for s in substrate) / len(substrate)


# ---------------------------------------------------------------------------
# Narrative classification.
# ---------------------------------------------------------------------------

NARRATIVE_CROSS_SEEDING = "cross_seeding_compatible"
NARRATIVE_MIXED = "mixed_compatibility"
NARRATIVE_LOW = "low_compatibility"
NARRATIVE_HOMOTYPIC_A = "homotypic_dominant_a"
NARRATIVE_HOMOTYPIC_B = "homotypic_dominant_b"
NARRATIVE_SINGLE_A = "single_template_a"
NARRATIVE_SINGLE_B = "single_template_b"
NARRATIVE_UNLIKELY = "unlikely_pair"

NARRATIVE_TEXT = {
    NARRATIVE_CROSS_SEEDING:
        "Cross-seeding compatible: both sequences carry amyloid hex "
        "hotspots whose Chou-Fasman class composition and chemistry "
        "match closely. Compatible PROVIDED the matched regions are "
        "accessible (PMAS does not model solvent accessibility).",
    NARRATIVE_MIXED:
        "Mixed compatibility: both sequences carry amyloid hex "
        "hotspots with moderate class / chemistry similarity. "
        "Cross-seeding plausible but not strongly favoured by hex "
        "chemistry alone.",
    NARRATIVE_LOW:
        "Low compatibility: hex hotspots in both sequences score "
        "above threshold but their Chou-Fasman classes and chemistry "
        "differ substantially. Cross-seeding by hex chemistry alone "
        "is not favoured.",
    NARRATIVE_HOMOTYPIC_A:
        "Homotypic dominant for sequence A: A carries many more "
        "amyloid hex hotspots than B and the cross-pair similarity "
        "is below the cross-seeding threshold. A is more likely to "
        "self-aggregate than to cross-seed B.",
    NARRATIVE_HOMOTYPIC_B:
        "Homotypic dominant for sequence B: B carries many more "
        "amyloid hex hotspots than A and the cross-pair similarity "
        "is below the cross-seeding threshold. B is more likely to "
        "self-aggregate than to cross-seed A.",
    NARRATIVE_SINGLE_A:
        "Single-template (sequence A): A carries amyloid hex "
        "hotspots; B does not. Cross-seeding by hex chemistry is "
        "not detectable since B has no amyloid-prone substrate "
        "windows.",
    NARRATIVE_SINGLE_B:
        "Single-template (sequence B): B carries amyloid hex "
        "hotspots; A does not. Cross-seeding by hex chemistry is "
        "not detectable since A has no amyloid-prone substrate "
        "windows.",
    NARRATIVE_UNLIKELY:
        "Unlikely pair: neither sequence carries amyloid hex "
        "hotspots above threshold. Cross-seeding by hex chemistry "
        "is not detectable.",
}


def narrative_tag(report: CoaggregationReport) -> tuple[str, str]:
    """Classify a CoaggregationReport into one of the eight narrative tags."""
    n_a = report.n_a_hotspots
    n_b = report.n_b_hotspots
    if n_a == 0 and n_b == 0:
        tag = NARRATIVE_UNLIKELY
    elif n_a > 0 and n_b == 0:
        tag = NARRATIVE_SINGLE_A
    elif n_a == 0 and n_b > 0:
        tag = NARRATIVE_SINGLE_B
    else:
        # Both have hotspots.
        max_sim = report.max_similarity
        if max_sim >= CROSS_SEEDING_THRESHOLD and report.n_compat_pairs >= 1:
            tag = NARRATIVE_CROSS_SEEDING
        else:
            ratio_a_b = n_a / max(1, n_b)
            ratio_b_a = n_b / max(1, n_a)
            if ratio_a_b >= DOMINANCE_RATIO and max_sim < CROSS_SEEDING_THRESHOLD:
                tag = NARRATIVE_HOMOTYPIC_A
            elif ratio_b_a >= DOMINANCE_RATIO and max_sim < CROSS_SEEDING_THRESHOLD:
                tag = NARRATIVE_HOMOTYPIC_B
            elif max_sim >= MIXED_LOW_THRESHOLD:
                tag = NARRATIVE_MIXED
            else:
                tag = NARRATIVE_LOW
    return tag, NARRATIVE_TEXT[tag]


def attach_narrative(report: CoaggregationReport) -> CoaggregationReport:
    tag, text = narrative_tag(report)
    report.narrative_tag = tag
    report.narrative_text = text
    return report


# ---------------------------------------------------------------------------
# Full pair comparison.
# ---------------------------------------------------------------------------


def compare_pair(
    seq_a: str,
    seq_b: str,
    *,
    label_a: str = "seq_a",
    label_b: str = "seq_b",
    params: dict | None = None,
    score_fn: str = "amyloid_v1",
    weight_class: float = WEIGHT_CLASS,
    weight_chemistry: float = WEIGHT_CHEMISTRY,
    weight_identity: float = WEIGHT_IDENTITY,
    compat_threshold: float = COMPAT_PAIR_THRESHOLD,
    top_k_for_mean: int = TOP_K_FOR_MEAN,
) -> CoaggregationReport:
    """Run the full two-sequence co-aggregation analysis and return a report."""
    if params is None:
        params = load_parameters()
    if score_fn not in SCORE_FN_REGISTRY:
        raise ValueError(
            f"Unknown score function '{score_fn}'. Available: {list(SCORE_FN_REGISTRY)}"
        )

    seq_a_clean = _validate_sequence(seq_a, label_a)
    seq_b_clean = _validate_sequence(seq_b, label_b)

    a_hot = find_hotspots(seq_a_clean, params, score_fn=score_fn, label=label_a)
    b_hot = find_hotspots(seq_b_clean, params, score_fn=score_fn, label=label_b)

    fn_params = params["score_functions"][score_fn]["parameters"]
    hex_threshold = _resolve_threshold(fn_params, HEX)

    pairs: list[CoaggregationPair] = []
    for a in a_hot:
        for b in b_hot:
            pair = hex_pair_similarity(
                a, b,
                weight_class=weight_class,
                weight_chemistry=weight_chemistry,
                weight_identity=weight_identity,
            )
            pair.is_compatible = pair.similarity >= compat_threshold
            pairs.append(pair)

    pairs.sort(key=lambda p: p.similarity, reverse=True)
    n_pairs = len(pairs)
    n_compat = sum(1 for p in pairs if p.is_compatible)
    max_similarity = pairs[0].similarity if pairs else 0.0
    if pairs:
        top_k = pairs[:top_k_for_mean]
        mean_top_k = sum(p.similarity for p in top_k) / len(top_k)
    else:
        mean_top_k = 0.0

    score_a_to_b = _asymmetric_score(template=a_hot, substrate=b_hot)
    score_b_to_a = _asymmetric_score(template=b_hot, substrate=a_hot)

    report = CoaggregationReport(
        seq_a=seq_a_clean,
        seq_b=seq_b_clean,
        label_a=label_a,
        label_b=label_b,
        score_fn=score_fn,
        hex_threshold=hex_threshold,
        weight_class=weight_class,
        weight_chemistry=weight_chemistry,
        weight_identity=weight_identity,
        compat_threshold=compat_threshold,
        a_hotspots=a_hot,
        b_hotspots=b_hot,
        n_a_hotspots=len(a_hot),
        n_b_hotspots=len(b_hot),
        pairs_top_k=pairs[:top_k_for_mean],
        n_pairs=n_pairs,
        n_compat_pairs=n_compat,
        max_similarity=round(max_similarity, 6),
        mean_top10_similarity=round(mean_top_k, 6),
        score_a_to_b=round(score_a_to_b, 6),
        score_b_to_a=round(score_b_to_a, 6),
    )
    attach_narrative(report)
    return report


# ---------------------------------------------------------------------------
# Human-readable rendering.
# ---------------------------------------------------------------------------


def format_human_report(report: CoaggregationReport) -> str:
    lines: list[str] = []
    lines.append("PMAS co-aggregation scorer")
    lines.append(f"  score_fn:        {report.score_fn}")
    lines.append(f"  hex threshold:   {report.hex_threshold:.4f}  "
                 f"(Youden-J on WaltzDB 2.0)")
    lines.append(f"  compat threshold:{report.compat_threshold:.2f}  "
                 f"(weight_class={report.weight_class:.2f}, "
                 f"weight_chemistry={report.weight_chemistry:.2f}, "
                 f"weight_identity={report.weight_identity:.2f})")
    lines.append("")

    lines.append(f"Sequence A: {report.label_a}  ({len(report.seq_a)} aa)")
    lines.append(f"Sequence B: {report.label_b}  ({len(report.seq_b)} aa)")
    lines.append("")

    lines.append("Hotspot counts (hex windows >= hex threshold):")
    lines.append(f"  A: {report.n_a_hotspots}")
    lines.append(f"  B: {report.n_b_hotspots}")
    lines.append("")

    if report.n_pairs == 0:
        lines.append("No hotspot pairs to compare.")
    else:
        lines.append("Pair similarity aggregates:")
        lines.append(f"  total pairs:               {report.n_pairs}")
        lines.append(f"  compatible pairs:          {report.n_compat_pairs}")
        lines.append(f"  max similarity:            {report.max_similarity:.4f}")
        lines.append(
            f"  mean top-{min(len(report.pairs_top_k), TOP_K_FOR_MEAN)} similarity:    "
            f"{report.mean_top10_similarity:.4f}"
        )
        lines.append(
            f"  asymmetric A->B:           {report.score_a_to_b:.4f}  "
            f"(A as template, B as substrate)"
        )
        lines.append(
            f"  asymmetric B->A:           {report.score_b_to_a:.4f}  "
            f"(B as template, A as substrate)"
        )
        lines.append("")

        lines.append("Top compatible pairs (by similarity):")
        lines.append(
            f"  {'A_pos':>5}  {'A_hex':<6}  {'B_pos':>5}  {'B_hex':<6}  "
            f"{'sim':>6}  {'class':>6}  {'chem':>6}  {'id':>6}  compat"
        )
        lines.append("  " + "-" * 70)
        for p in report.pairs_top_k:
            lines.append(
                f"  {p.a_position:>5}  {p.a_hex:<6}  {p.b_position:>5}  {p.b_hex:<6}  "
                f"{p.similarity:>6.3f}  {p.class_match:>6.3f}  "
                f"{p.chemistry_similarity:>6.3f}  {p.residue_identity:>6.3f}  "
                f"{'YES' if p.is_compatible else 'no'}"
            )
    lines.append("")

    lines.append(f"Narrative tag:   {report.narrative_tag}")
    lines.append(f"Diagnostic:      {report.narrative_text}")
    lines.append("")
    lines.append("Note: cross-seeding compatibility reports CHEMISTRY and ")
    lines.append("CLASS match between hex hotspots only. Solvent ")
    lines.append("accessibility, native-fold protection, and disorder ")
    lines.append("propensity are not modelled. Combine with disorder ")
    lines.append("predictors and structural data for in-vivo prediction.")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# FASTA loading helper for the CLI.
# ---------------------------------------------------------------------------


def _read_fasta_records(path: Path) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    name = None
    chunks: list[str] = []
    with open(path) as f:
        for line in f:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None and chunks:
                    out.append((name, "".join(chunks)))
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name is not None and chunks:
            out.append((name, "".join(chunks)))
    return out


def _cli() -> int:
    p = argparse.ArgumentParser(
        description="PMAS co-aggregation scorer (two-sequence first pass)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  python tools/coaggregation_scorer.py "
            "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA "
            "MDVFMKGLSKAKEGVVAAAEK\n"
            "  python tools/coaggregation_scorer.py "
            "--fasta-pair pair.fasta --json\n"
        ),
    )
    p.add_argument("seq_a", nargs="?", help="sequence A (one-letter codes)")
    p.add_argument("seq_b", nargs="?", help="sequence B (one-letter codes)")
    p.add_argument("--label-a", default="seq_a", help="label for sequence A")
    p.add_argument("--label-b", default="seq_b", help="label for sequence B")
    p.add_argument("--fasta-pair",
                   help="FASTA file with exactly two records (A then B)")
    p.add_argument("--score-fn", default="amyloid_v1",
                   help=f"score function (default: amyloid_v1; "
                        f"available: {list(SCORE_FN_REGISTRY)})")
    p.add_argument("--params", default=str(DEFAULT_PARAMS_PATH),
                   help="path to parameters.yml")
    p.add_argument("--weight-class", type=float, default=WEIGHT_CLASS,
                   help=f"weight on class match (default {WEIGHT_CLASS})")
    p.add_argument("--weight-chemistry", type=float, default=WEIGHT_CHEMISTRY,
                   help=f"weight on chemistry similarity (default {WEIGHT_CHEMISTRY})")
    p.add_argument("--weight-identity", type=float, default=WEIGHT_IDENTITY,
                   help=f"weight on residue identity (default {WEIGHT_IDENTITY})")
    p.add_argument("--compat-threshold", type=float, default=COMPAT_PAIR_THRESHOLD,
                   help=f"similarity at which a pair is marked compatible "
                        f"(default {COMPAT_PAIR_THRESHOLD})")
    p.add_argument("--json", action="store_true",
                   help="emit JSON instead of human-readable output")
    args = p.parse_args()

    seq_a = args.seq_a
    seq_b = args.seq_b
    label_a = args.label_a
    label_b = args.label_b

    if args.fasta_pair:
        if seq_a or seq_b:
            p.error("provide either positional sequences or --fasta-pair, not both")
        records = _read_fasta_records(Path(args.fasta_pair))
        if len(records) != 2:
            p.error(f"--fasta-pair must contain exactly two records, found {len(records)}")
        label_a, seq_a = records[0]
        label_b, seq_b = records[1]
    else:
        if not seq_a or not seq_b:
            p.error("provide two sequences (positional) or --fasta-pair")

    params = load_parameters(args.params)
    rep = compare_pair(
        seq_a, seq_b,
        label_a=label_a, label_b=label_b,
        params=params, score_fn=args.score_fn,
        weight_class=args.weight_class,
        weight_chemistry=args.weight_chemistry,
        weight_identity=args.weight_identity,
        compat_threshold=args.compat_threshold,
    )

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
