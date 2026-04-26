"""
PMAS proteome scorer.

Two modes:

  --mode proteome     : per-protein summary CSV with full-sequence scores plus
                        a sliding hexapeptide window (max, mean, count above
                        the WaltzDB-calibrated hex threshold).

  --mode per-residue  : per-position CSV per protein. Walks a sliding 6-mer
                        window from position 1 and writes
                          position, hex, score_v05, score_simple, components,
                          decision_v05.

Designed for the Phase 4 deliverables:
    release/human_proteome_scores.csv          (proteome mode)
    release/canonical_amyloids/<protein>.csv   (per-residue mode)

The hex window is 6 residues. Decisions are taken against the hex-calibrated
threshold (Youden-J on WaltzDB 2.0, value 1.686 in v0.5 parameters.yml).
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tools.score_engine import (
    SCORE_FN_REGISTRY,
    DEFAULT_PARAMS_PATH,
    VALID_RESIDUES,
    load_parameters,
    _resolve_threshold,
)


HEX = 6


@dataclass
class FastaRecord:
    accession: str          # e.g. P05067
    entry_name: str         # e.g. A4_HUMAN
    description: str        # everything after the entry name on header line
    gene_name: str          # parsed from GN= if present
    organism: str           # parsed from OS= if present
    sequence: str


_HEADER_RE = re.compile(
    r"""
    ^>(?:sp|tr)\|             # database tag
    (?P<acc>[A-Z0-9]+)\|      # accession
    (?P<entry>\S+)            # entry name
    (?:\s+(?P<desc>.*))?$     # rest of header (description + key=value tokens)
    """,
    re.VERBOSE,
)


def _parse_header(header: str) -> tuple[str, str, str, str, str]:
    """
    Return (accession, entry_name, description, gene_name, organism) from a
    UniProt FASTA header. Falls back gracefully on non-UniProt headers.
    """
    m = _HEADER_RE.match(header)
    if m:
        acc = m.group("acc")
        entry = m.group("entry")
        rest = (m.group("desc") or "").strip()
    else:
        # Non-UniProt header. Use first token as accession, the rest as
        # description; leave entry/gene/organism blank.
        toks = header.lstrip(">").split(None, 1)
        acc = toks[0] if toks else ""
        entry = ""
        rest = toks[1] if len(toks) > 1 else ""

    gene = ""
    organism = ""
    desc_only = rest

    # UniProt key=value tokens after description: OS= OX= GN= PE= SV=
    kv = re.search(r"\bGN=([^=\s]+)", rest)
    if kv:
        gene = kv.group(1)
    kv = re.search(r"\bOS=(.*?)(?=\s+(?:OX=|GN=|PE=|SV=)|$)", rest)
    if kv:
        organism = kv.group(1).strip()
    # Strip the key=value tail off the description
    desc_only = re.sub(r"\s+(?:OS|OX|GN|PE|SV)=.*$", "", rest).strip()

    return acc, entry, desc_only, gene, organism


def parse_fasta(path: Path | str) -> Iterator[FastaRecord]:
    path = Path(path)
    header: str | None = None
    chunks: list[str] = []
    with open(path) as f:
        for raw in f:
            line = raw.rstrip("\n").rstrip("\r")
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    seq = "".join(chunks).upper()
                    acc, entry, desc, gene, org = _parse_header(header)
                    yield FastaRecord(acc, entry, desc, gene, org, seq)
                header = line
                chunks = []
            else:
                chunks.append(line.strip())
        if header is not None:
            seq = "".join(chunks).upper()
            acc, entry, desc, gene, org = _parse_header(header)
            yield FastaRecord(acc, entry, desc, gene, org, seq)


def _clean_sequence(seq: str) -> str:
    """
    Drop non-standard residues (U, B, Z, X, *, gaps). The PMAS engine only
    accepts the twenty standard amino acids; selenocysteine, ambiguity codes,
    and stop characters are skipped. Returns the cleaned sequence.
    """
    return "".join(c for c in seq.upper() if c in VALID_RESIDUES)


def sliding_hex_window(
    seq: str,
    params: dict,
    score_fn: str = "amyloid_v1",
) -> list[tuple[int, str, float, dict]]:
    """
    Walk a 6-residue window over the sequence. Returns one tuple per window:
        (start_position_1indexed, hex, score, components)
    """
    if len(seq) < HEX:
        return []
    fn = SCORE_FN_REGISTRY[score_fn]
    fn_params = params["score_functions"][score_fn]["parameters"]
    residues = params["residues"]

    out: list[tuple[int, str, float, dict]] = []
    for i in range(len(seq) - HEX + 1):
        hex_seq = seq[i:i + HEX]
        if any(c not in VALID_RESIDUES for c in hex_seq):
            continue
        score, components = fn(hex_seq, residues, fn_params)
        out.append((i + 1, hex_seq, score, components))
    return out


def score_full(seq: str, params: dict, score_fn: str) -> tuple[float, dict]:
    """Score the whole sequence as one. Returns (score, components)."""
    fn = SCORE_FN_REGISTRY[score_fn]
    fn_params = params["score_functions"][score_fn]["parameters"]
    score, components = fn(seq, params["residues"], fn_params)
    return score, components


def summarize_protein(rec: FastaRecord, params: dict, hex_threshold: float) -> dict:
    """
    Compute the per-protein summary row used by --mode proteome.
    """
    cleaned = _clean_sequence(rec.sequence)
    L = len(cleaned)
    out: dict = {
        "uniprot_id": rec.accession,
        "entry_name": rec.entry_name,
        "gene_name": rec.gene_name,
        "organism": rec.organism,
        "description": rec.description,
        "length_raw": len(rec.sequence),
        "length_scored": L,
        "non_standard_residues": len(rec.sequence) - L,
    }

    if L == 0:
        out.update({
            "full_score_v05": "",
            "full_score_simple": "",
            "max_hex_score_v05": "",
            "max_hex_position": "",
            "max_hex_sequence": "",
            "max_hex_decision_v05": "",
            "max_hex_components": "",
            "mean_hex_score_v05": "",
            "n_hex_windows": 0,
            "n_hex_above_threshold_v05": 0,
            "fraction_hex_above_threshold_v05": "",
        })
        return out

    full_v05, _ = score_full(cleaned, params, "amyloid_v1")
    full_simple, _ = score_full(cleaned, params, "amyloid_v1_simple")
    out["full_score_v05"] = round(full_v05, 6)
    out["full_score_simple"] = round(full_simple, 6)

    windows = sliding_hex_window(cleaned, params, "amyloid_v1")
    if not windows:
        out.update({
            "max_hex_score_v05": "",
            "max_hex_position": "",
            "max_hex_sequence": "",
            "max_hex_decision_v05": "",
            "max_hex_components": "",
            "mean_hex_score_v05": "",
            "n_hex_windows": 0,
            "n_hex_above_threshold_v05": 0,
            "fraction_hex_above_threshold_v05": "",
        })
        return out

    scores = [s for _, _, s, _ in windows]
    max_idx = max(range(len(windows)), key=lambda i: windows[i][2])
    max_pos, max_hex, max_score, max_comp = windows[max_idx]
    n = len(scores)
    n_above = sum(1 for s in scores if s >= hex_threshold)
    out["max_hex_score_v05"] = round(max_score, 6)
    out["max_hex_position"] = max_pos
    out["max_hex_sequence"] = max_hex
    out["max_hex_decision_v05"] = "amyloid" if max_score >= hex_threshold else "not_amyloid"
    out["max_hex_components"] = (
        f"beta={max_comp['mean_beta_propensity']};"
        f"hydro={max_comp['mean_hydrophobicity']};"
        f"f_charged={max_comp['fraction_charged']};"
        f"f_G_int={max_comp.get('fraction_interior_G', 0)};"
        f"f_P_int={max_comp.get('fraction_interior_P', 0)};"
        f"f_tb_int={max_comp.get('fraction_interior_turn_breaker', 0)}"
    )
    out["mean_hex_score_v05"] = round(sum(scores) / n, 6)
    out["n_hex_windows"] = n
    out["n_hex_above_threshold_v05"] = n_above
    out["fraction_hex_above_threshold_v05"] = round(n_above / n, 6)
    return out


PROTEOME_COLUMNS = [
    "uniprot_id",
    "entry_name",
    "gene_name",
    "organism",
    "description",
    "length_raw",
    "length_scored",
    "non_standard_residues",
    "full_score_v05",
    "full_score_simple",
    "max_hex_score_v05",
    "max_hex_position",
    "max_hex_sequence",
    "max_hex_decision_v05",
    "max_hex_components",
    "mean_hex_score_v05",
    "n_hex_windows",
    "n_hex_above_threshold_v05",
    "fraction_hex_above_threshold_v05",
]


def proteome_to_csv(fasta_path: Path | str, out_csv: Path | str, params: dict,
                    progress_every: int = 2500) -> dict:
    """
    Run proteome-mode summary. Returns a small stats dict for telemetry.
    """
    fasta_path = Path(fasta_path)
    out_csv = Path(out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)

    fn_params = params["score_functions"]["amyloid_v1"]["parameters"]
    hex_threshold = _resolve_threshold(fn_params, HEX)

    n_records = 0
    n_with_hex = 0
    n_max_hex_above = 0
    total_residues = 0

    with open(out_csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=PROTEOME_COLUMNS)
        writer.writeheader()
        for rec in parse_fasta(fasta_path):
            row = summarize_protein(rec, params, hex_threshold)
            writer.writerow(row)
            n_records += 1
            total_residues += int(row["length_scored"]) if row["length_scored"] != "" else 0
            if row["n_hex_windows"] not in ("", 0):
                n_with_hex += 1
                if row["max_hex_decision_v05"] == "amyloid":
                    n_max_hex_above += 1
            if progress_every and n_records % progress_every == 0:
                print(f"  scored {n_records} proteins...", file=sys.stderr, flush=True)

    return {
        "n_records": n_records,
        "n_with_hex_window": n_with_hex,
        "n_max_hex_above_threshold": n_max_hex_above,
        "total_residues_scored": total_residues,
        "hex_threshold_used": hex_threshold,
    }


PER_RESIDUE_COLUMNS = [
    "position",
    "hex_window",
    "score_v05",
    "score_simple",
    "mean_beta_propensity",
    "mean_hydrophobicity",
    "fraction_charged",
    "fraction_interior_G",
    "fraction_interior_P",
    "fraction_interior_turn_breaker",
    "decision_v05",
]


def per_residue_to_csv(rec: FastaRecord, out_csv: Path | str, params: dict) -> int:
    """Write one CSV file with per-residue sliding-hex-window scores."""
    out_csv = Path(out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)

    cleaned = _clean_sequence(rec.sequence)
    fn_params_v05 = params["score_functions"]["amyloid_v1"]["parameters"]
    fn_params_simple = params["score_functions"]["amyloid_v1_simple"]["parameters"]
    hex_threshold = _resolve_threshold(fn_params_v05, HEX)
    fn_v05 = SCORE_FN_REGISTRY["amyloid_v1"]
    fn_simple = SCORE_FN_REGISTRY["amyloid_v1_simple"]
    residues = params["residues"]

    n_rows = 0
    with open(out_csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=PER_RESIDUE_COLUMNS)
        writer.writeheader()
        if len(cleaned) < HEX:
            return 0
        for i in range(len(cleaned) - HEX + 1):
            hex_seq = cleaned[i:i + HEX]
            score_v05, comp_v05 = fn_v05(hex_seq, residues, fn_params_v05)
            score_simple, _ = fn_simple(hex_seq, residues, fn_params_simple)
            writer.writerow({
                "position": i + 1,
                "hex_window": hex_seq,
                "score_v05": round(score_v05, 6),
                "score_simple": round(score_simple, 6),
                "mean_beta_propensity": comp_v05["mean_beta_propensity"],
                "mean_hydrophobicity": comp_v05["mean_hydrophobicity"],
                "fraction_charged": comp_v05["fraction_charged"],
                "fraction_interior_G": comp_v05.get("fraction_interior_G", 0),
                "fraction_interior_P": comp_v05.get("fraction_interior_P", 0),
                "fraction_interior_turn_breaker": comp_v05.get(
                    "fraction_interior_turn_breaker", 0),
                "decision_v05": "amyloid" if score_v05 >= hex_threshold else "not_amyloid",
            })
            n_rows += 1
    return n_rows


def per_residue_batch(fasta_path: Path | str, out_dir: Path | str, params: dict) -> dict:
    """Run per-residue mode against every record in a FASTA, one CSV each."""
    fasta_path = Path(fasta_path)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    stats: dict[str, int] = {}
    for rec in parse_fasta(fasta_path):
        slug = (rec.entry_name or rec.accession or "unknown").lower()
        slug = re.sub(r"[^a-z0-9_-]+", "_", slug).strip("_") or "unknown"
        out_csv = out_dir / f"{slug}.csv"
        n = per_residue_to_csv(rec, out_csv, params)
        stats[slug] = n
    return stats


def _cli() -> int:
    p = argparse.ArgumentParser(description="PMAS proteome scorer")
    p.add_argument("--mode", choices=("proteome", "per-residue"), required=True)
    p.add_argument("--input", required=True, help="FASTA path")
    p.add_argument("--output",
                   help="CSV output path (proteome) or directory (per-residue)")
    p.add_argument("--params", default=str(DEFAULT_PARAMS_PATH))
    args = p.parse_args()

    params = load_parameters(args.params)

    if args.mode == "proteome":
        if not args.output:
            p.error("--output required in proteome mode")
        stats = proteome_to_csv(args.input, args.output, params)
        print("done.")
        for k, v in stats.items():
            print(f"  {k}: {v}")
    else:
        if not args.output:
            p.error("--output (directory) required in per-residue mode")
        stats = per_residue_batch(args.input, args.output, params)
        print("done.")
        for slug, n in stats.items():
            print(f"  {slug}: {n} hex windows")
    return 0


if __name__ == "__main__":
    sys.exit(_cli())
