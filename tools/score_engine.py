"""
PMAS score engine.

Loads the parameter table from release/parameters.yml and dispatches
to registered score functions. Designed for extension to sibling
predictors (folding rate, binding emission, kinetics) without
infrastructure rebuild: add a new entry under score_functions in the
YAML, register a function below, done.

CLI usage:
    python tools/score_engine.py --sequence KLVFFAE
    python tools/score_engine.py --sequence KLVFFAE --score-fn amyloid_v1
    python tools/score_engine.py --fasta sequences.fasta

Library usage:
    from tools.score_engine import load_parameters, score_sequence
    params = load_parameters()
    result = score_sequence("KLVFFAE", params, score_fn="amyloid_v1")
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import warnings
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Any

try:
    import yaml
except ImportError:
    print("PyYAML required. pip install pyyaml", file=sys.stderr)
    raise


REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_PARAMS_PATH = REPO_ROOT / "release" / "parameters.yml"

VALID_RESIDUES = set("ACDEFGHIKLMNPQRSTVWY")


@dataclass
class ScoreResult:
    sequence: str
    length: int
    score: float
    components: dict
    score_fn: str
    decision: str  # "amyloid", "not_amyloid", or "n/a"
    threshold: float

    def to_dict(self) -> dict:
        return asdict(self)


def load_parameters(path: Path | str = DEFAULT_PARAMS_PATH) -> dict:
    """Load and validate the parameter table."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Parameter file not found: {path}")
    with open(path) as f:
        params = yaml.safe_load(f)
    _validate_parameters(params)
    return params


def _validate_parameters(params: dict) -> None:
    """Sanity checks on the parameter table."""
    required_top = {"schema_version", "residues", "score_functions"}
    missing = required_top - set(params.keys())
    if missing:
        raise ValueError(f"Parameter table missing top-level keys: {missing}")

    residues = params["residues"]
    if set(residues.keys()) != VALID_RESIDUES:
        diff = VALID_RESIDUES.symmetric_difference(set(residues.keys()))
        raise ValueError(f"Residue set mismatch (expected 20 standard AAs): {diff}")

    required_fields = {"beta_propensity", "hydrophobicity", "charge_pH7", "turn_breaker"}
    for aa, entry in residues.items():
        missing_fields = required_fields - set(entry.keys())
        if missing_fields:
            raise ValueError(f"Residue {aa} missing fields: {missing_fields}")


def _validate_sequence(seq: str) -> str:
    seq = seq.upper().strip()
    invalid = set(seq) - VALID_RESIDUES
    if invalid:
        raise ValueError(f"Sequence contains non-standard residues: {invalid}")
    if not seq:
        raise ValueError("Empty sequence")
    return seq


# Score function registry. Each function takes (seq, residues, fn_params)
# and returns (score: float, components: dict).

def _amyloid_v1(seq: str, residues: dict, fn_params: dict) -> tuple[float, dict]:
    """
    v0.4 form with G/P-split interior penalty.

    S = mean(beta_propensity)
        * mean(hydrophobicity)
        * (1 - fraction_charged)
        * max(0, 1 - w_G_interior * f_G_interior
                  - w_P_interior * f_P_interior)
    """
    L = len(seq)
    charged_threshold = fn_params.get("charged_threshold", 0.5)
    interior_margin = fn_params.get("interior_margin", 2)
    w_G = fn_params.get("w_G_interior", 0.30)
    w_P = fn_params.get("w_P_interior", 1.20)

    beta = sum(residues[r]["beta_propensity"] for r in seq) / L
    hydro = sum(residues[r]["hydrophobicity"] for r in seq) / L
    f_charged = sum(1 for r in seq if abs(residues[r]["charge_pH7"]) >= charged_threshold) / L

    if L <= 2 * interior_margin:
        f_tb = 0.0
        f_G_int = 0.0
        f_P_int = 0.0
        interior_len = 0
    else:
        interior = seq[interior_margin:L - interior_margin]
        interior_len = len(interior)
        f_tb = sum(1 for r in interior if residues[r]["turn_breaker"]) / interior_len
        f_G_int = sum(1 for r in interior if r == "G") / interior_len
        f_P_int = sum(1 for r in interior if r == "P") / interior_len

    pen_tb = max(0.0, 1.0 - w_G * f_G_int - w_P * f_P_int)
    score = beta * hydro * (1.0 - f_charged) * pen_tb
    components = {
        "mean_beta_propensity": round(beta, 4),
        "mean_hydrophobicity": round(hydro, 4),
        "fraction_charged": round(f_charged, 4),
        "fraction_interior_G": round(f_G_int, 4),
        "fraction_interior_P": round(f_P_int, 4),
        "fraction_interior_turn_breaker": round(f_tb, 4),
        "interior_length": interior_len,
    }
    return score, components


def _amyloid_v1_legacy(seq: str, residues: dict, fn_params: dict) -> tuple[float, dict]:
    """
    v0.3 form, preserved for backward comparability.

    S = mean(beta_propensity)
        * mean(hydrophobicity)
        * (1 - fraction_charged)
        * (1 - fraction_interior_turn_breaker)
    """
    L = len(seq)
    charged_threshold = fn_params.get("charged_threshold", 0.5)
    interior_margin = fn_params.get("interior_margin", 2)

    beta = sum(residues[r]["beta_propensity"] for r in seq) / L
    hydro = sum(residues[r]["hydrophobicity"] for r in seq) / L
    f_charged = sum(1 for r in seq if abs(residues[r]["charge_pH7"]) >= charged_threshold) / L

    if L <= 2 * interior_margin:
        f_tb = 0.0
        interior_len = 0
    else:
        interior = seq[interior_margin:L - interior_margin]
        interior_len = len(interior)
        f_tb = sum(1 for r in interior if residues[r]["turn_breaker"]) / interior_len

    score = beta * hydro * (1.0 - f_charged) * (1.0 - f_tb)
    components = {
        "mean_beta_propensity": round(beta, 4),
        "mean_hydrophobicity": round(hydro, 4),
        "fraction_charged": round(f_charged, 4),
        "fraction_interior_turn_breaker": round(f_tb, 4),
        "interior_length": interior_len,
    }
    return score, components


def _amyloid_v1_simple(seq: str, residues: dict, fn_params: dict) -> tuple[float, dict]:
    """
    Minimal two-term amyloid baseline.
    S = mean(beta_propensity) * mean(hydrophobicity)
    """
    L = len(seq)
    beta = sum(residues[r]["beta_propensity"] for r in seq) / L
    hydro = sum(residues[r]["hydrophobicity"] for r in seq) / L
    score = beta * hydro
    components = {
        "mean_beta_propensity": round(beta, 4),
        "mean_hydrophobicity": round(hydro, 4),
    }
    return score, components


SCORE_FN_REGISTRY = {
    "amyloid_v1": _amyloid_v1,
    "amyloid_v1_simple": _amyloid_v1_simple,
    "amyloid_v1_legacy": _amyloid_v1_legacy,
}


def _resolve_threshold(fn_params: dict, length: int) -> float:
    """Length-aware threshold lookup. Falls back to decision_threshold.

    For L >= 8 the fallback fires; v0.5 calibration data has wide CIs in
    that regime (L=8-10 had insufficient sample sizes to characterize a
    Youden-J optimum). The decision_threshold default of 0.6 was set on
    the original M6 reference set (lengths 7-21) and remains usable but
    is not a tight calibration. A `UserWarning` is emitted in this
    regime so library callers and CLI users know they are outside the
    calibrated band; suppress with `warnings.filterwarnings("ignore")`.
    """
    table = fn_params.get("length_thresholds") or {}
    # YAML may parse integer keys as ints or strings depending on quoting.
    if length in table:
        return float(table[length])
    if str(length) in table:
        return float(table[str(length)])
    fallback = float(fn_params.get("decision_threshold", 0.0))
    if length >= 8:
        warnings.warn(
            f"Length {length} uses fallback threshold {fallback:.2f}; "
            f"v0.5 calibrated thresholds available only for L=6 and L=7. "
            f"See calibration_notes.md for applicability domain.",
            stacklevel=2,
        )
    return fallback


def score_sequence(seq: str, params: dict, score_fn: str = "amyloid_v1") -> ScoreResult:
    """Score a single sequence using the named score function."""
    seq = _validate_sequence(seq)
    if score_fn not in SCORE_FN_REGISTRY:
        raise ValueError(f"Unknown score function '{score_fn}'. Available: {list(SCORE_FN_REGISTRY)}")
    if score_fn not in params["score_functions"]:
        raise ValueError(f"Score function '{score_fn}' not registered in parameter table")

    fn = SCORE_FN_REGISTRY[score_fn]
    fn_params = params["score_functions"][score_fn]["parameters"]
    score, components = fn(seq, params["residues"], fn_params)
    threshold = _resolve_threshold(fn_params, len(seq))

    if score_fn in ("amyloid_v1", "amyloid_v1_simple", "amyloid_v1_legacy"):
        decision = "amyloid" if score >= threshold else "not_amyloid"
    else:
        decision = "n/a"

    return ScoreResult(
        sequence=seq,
        length=len(seq),
        score=round(score, 6),
        components=components,
        score_fn=score_fn,
        decision=decision,
        threshold=threshold,
    )


def score_fasta(fasta_path: str | Path, params: dict, score_fn: str = "amyloid_v1") -> list[ScoreResult]:
    """Score every record in a FASTA file."""
    fasta_path = Path(fasta_path)
    results = []
    name = None
    seq_chunks: list[str] = []

    def flush(name: str | None, chunks: list[str]) -> None:
        if name is None or not chunks:
            return
        seq = "".join(chunks)
        try:
            r = score_sequence(seq, params, score_fn=score_fn)
            r.sequence = name  # carry the FASTA header into output
            results.append(r)
        except ValueError as e:
            print(f"skipping {name}: {e}", file=sys.stderr)

    with open(fasta_path) as f:
        for line in f:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                flush(name, seq_chunks)
                name = line[1:].split()[0]
                seq_chunks = []
            else:
                seq_chunks.append(line.strip())
        flush(name, seq_chunks)

    return results


def _cli() -> int:
    p = argparse.ArgumentParser(
        description="PMAS score engine — single sequence or FASTA scoring",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  python tools/score_engine.py --sequence KLVFFAE\n"
            "  python tools/score_engine.py --sequence KLVFFAE --json\n"
            "  python tools/score_engine.py --sequence VVPVVV "
            "--score-fn amyloid_v1_simple\n"
            "  python tools/score_engine.py --fasta sequences.fasta --json\n"
            "\n"
            "Length-aware thresholds are calibrated for L=6 and L=7. "
            "Longer\nsequences fall back to the M6 default 0.6 (wide-CI "
            "regime).\n"
        ),
    )
    p.add_argument("--sequence", help="single peptide sequence (one-letter codes)")
    p.add_argument("--fasta", help="FASTA file path")
    p.add_argument("--score-fn", default="amyloid_v1",
                   help=f"score function name (default: amyloid_v1; available: {list(SCORE_FN_REGISTRY)})")
    p.add_argument("--params", default=str(DEFAULT_PARAMS_PATH),
                   help="path to parameters.yml")
    p.add_argument("--json", action="store_true",
                   help="output JSON instead of human-readable")
    args = p.parse_args()

    if not args.sequence and not args.fasta:
        p.error("provide --sequence or --fasta")
    if args.sequence and args.fasta:
        p.error("provide only one of --sequence or --fasta")

    params = load_parameters(args.params)

    if args.sequence:
        result = score_sequence(args.sequence, params, score_fn=args.score_fn)
        if args.json:
            print(json.dumps(result.to_dict(), indent=2))
        else:
            _print_human(result)
    else:
        results = score_fasta(args.fasta, params, score_fn=args.score_fn)
        if args.json:
            print(json.dumps([r.to_dict() for r in results], indent=2))
        else:
            for r in results:
                _print_human(r)
                print()
    return 0


def _print_human(r: ScoreResult) -> None:
    print(f"sequence:  {r.sequence}")
    print(f"length:    {r.length}")
    print(f"score_fn:  {r.score_fn}")
    print(f"score:     {r.score:.4f}  (threshold {r.threshold:.2f})")
    print(f"decision:  {r.decision}")
    print(f"components:")
    for k, v in r.components.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    try:
        sys.exit(_cli())
    except (ValueError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(1)
