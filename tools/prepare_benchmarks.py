"""
PMAS — benchmark dataset preparation.

Pulls public amyloid-prediction benchmarks, validates them, and
produces canonical-schema processed files.

Canonical schema (CSV) per dataset:
    sequence,label,source_id,origin_dataset,source_class,length,notes

  sequence:       one-letter AA code, uppercase, 20 standard residues only
  label:          1 = amyloid, 0 = non-amyloid
  source_id:      original record identifier in upstream source
  origin_dataset: short name of dataset (e.g., waltzdb_v2)
  source_class:   the original class string from upstream
  length:         len(sequence)
  notes:          any free-form notes carried forward

Storage layout per dataset:
    data/benchmarks/<name>/raw/        # exact upstream files, never modified
    data/benchmarks/<name>/processed/<name>.csv
    data/benchmarks/<name>/metadata.yml

Usage:
    python tools/prepare_benchmarks.py --dataset waltzdb_v2
    python tools/prepare_benchmarks.py --all
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import sys
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_ROOT = REPO_ROOT / "data" / "benchmarks"

VALID_RESIDUES = set("ACDEFGHIKLMNPQRSTVWY")

# User-agent helps with some servers
USER_AGENT = "PMAS-bench-fetcher/0.1 (research)"


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _http_get(url: str, dest: Path, timeout: int = 60) -> None:
    """GET a URL to a file with a useful user agent."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as response:
        with open(dest, "wb") as f:
            while True:
                chunk = response.read(65536)
                if not chunk:
                    break
                f.write(chunk)


def _validate_record(seq: str) -> str | None:
    """Return cleaned sequence or None if invalid."""
    seq = seq.upper().strip()
    if not seq:
        return None
    if set(seq) - VALID_RESIDUES:
        return None
    return seq


def _write_processed(records: list[dict], dataset: str) -> Path:
    """Write canonical-schema CSV for a dataset."""
    out_dir = DATA_ROOT / dataset / "processed"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{dataset}.csv"
    fieldnames = ["sequence", "label", "source_id", "origin_dataset",
                  "source_class", "length", "notes"]
    with open(out_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for rec in records:
            writer.writerow(rec)
    return out_path


def _write_metadata(dataset: str, source_url: str, raw_files: list[Path],
                    record_count: int, label_dist: dict, notes: str = "") -> Path:
    """Write metadata.yml for a dataset."""
    out_dir = DATA_ROOT / dataset
    out_dir.mkdir(parents=True, exist_ok=True)
    metadata = {
        "dataset": dataset,
        "source_url": source_url,
        "fetched_at": _utc_now(),
        "records": record_count,
        "label_distribution": label_dist,
        "raw_files": [
            {"path": str(p.relative_to(REPO_ROOT)), "sha256": _sha256_file(p)}
            for p in raw_files
        ],
        "notes": notes,
    }
    metadata_path = out_dir / "metadata.yml"
    with open(metadata_path, "w") as f:
        yaml.safe_dump(metadata, f, sort_keys=False)
    return metadata_path


# ---------------------------------------------------------------------------
# WaltzDB 2.0
# ---------------------------------------------------------------------------

WALTZDB_NAME = "waltzdb_v2"
WALTZDB_URL = (
    "http://waltzdb.switchlab.org/sequences/csv?"
    "field_hydrophobicity_value%5Bmin%5D=0&"
    "field_hydrophobicity_value%5Bmax%5D=100"
)
WALTZDB_REFERENCE = (
    "Louros et al. 2020. WaltzDB 2.0: an updated database "
    "containing structural information of experimentally "
    "determined amyloid-forming peptides. Nucleic Acids Res. "
    "48(D1):D389-D393. PMID 31504823."
)


def fetch_waltzdb_v2(force: bool = False) -> dict:
    """Pull WaltzDB 2.0 CSV export."""
    raw_dir = DATA_ROOT / WALTZDB_NAME / "raw"
    raw_dir.mkdir(parents=True, exist_ok=True)
    raw_path = raw_dir / "waltzdb_v2.csv"

    if raw_path.exists() and not force:
        print(f"  skip fetch (cached): {raw_path}")
    else:
        print(f"  fetching: {WALTZDB_URL}")
        _http_get(WALTZDB_URL, raw_path)
        print(f"  saved: {raw_path}")

    return {"raw_path": raw_path}


def process_waltzdb_v2(raw_path: Path) -> list[dict]:
    """Parse WaltzDB 2.0 CSV into canonical records."""
    records: list[dict] = []
    with open(raw_path, newline="") as f:
        reader = csv.DictReader(f)
        for i, row in enumerate(reader):
            seq = _validate_record(row.get("Sequence", ""))
            if seq is None:
                continue
            class_str = row.get("Classification", "").strip().lower()
            if class_str == "amyloid":
                label = 1
            elif class_str == "non-amyloid":
                label = 0
            else:
                continue  # unknown class — skip
            uniprot_id = row.get("UniProt ID", "").strip()
            position = row.get("Position", "").strip()
            source_id = f"{uniprot_id}:{position}" if uniprot_id and uniprot_id != "N.A." else f"row{i}"
            tem = row.get("TEM Staining", "").strip()
            notes_parts = []
            if tem and tem.lower() not in ("n.a.", ""):
                notes_parts.append(f"TEM={tem}")
            ref = row.get("Reference", "").strip()
            if ref:
                notes_parts.append(f"PMID={ref}")
            records.append({
                "sequence": seq,
                "label": label,
                "source_id": source_id,
                "origin_dataset": WALTZDB_NAME,
                "source_class": class_str,
                "length": len(seq),
                "notes": ";".join(notes_parts),
            })
    return records


def prepare_waltzdb_v2(force: bool = False) -> dict:
    print(f"[{WALTZDB_NAME}]")
    raw = fetch_waltzdb_v2(force=force)
    records = process_waltzdb_v2(raw["raw_path"])
    label_dist = {0: 0, 1: 0}
    for r in records:
        label_dist[r["label"]] += 1
    out_path = _write_processed(records, WALTZDB_NAME)
    meta_path = _write_metadata(
        WALTZDB_NAME,
        WALTZDB_URL,
        [raw["raw_path"]],
        len(records),
        {"non_amyloid": label_dist[0], "amyloid": label_dist[1]},
        notes=WALTZDB_REFERENCE,
    )
    print(f"  records: {len(records)}  amyloid: {label_dist[1]}  non-amyloid: {label_dist[0]}")
    print(f"  processed: {out_path}")
    print(f"  metadata: {meta_path}")
    return {
        "dataset": WALTZDB_NAME,
        "records": len(records),
        "label_distribution": label_dist,
        "processed": str(out_path),
        "metadata": str(meta_path),
    }


# ---------------------------------------------------------------------------
# Stubs for additional benchmarks (added when sources accessible)
# ---------------------------------------------------------------------------

def prepare_amyload(force: bool = False) -> dict:
    """AmyLoad — currently unreachable from this network. Stubbed."""
    print("[amyload] skipped: source unreachable as of 2026-04-25 "
          "(http://comprec-lin.iiar.pwr.edu.pl/amyload/) — "
          "Pawlicki & Bryan 2014 paper supplementary still pending")
    return {"dataset": "amyload", "skipped": True,
            "reason": "source unreachable"}


def prepare_zipperdb(force: bool = False) -> dict:
    """ZipperDB — provides only single-sequence webform submission, no
    batch export. Eisenberg lab UCLA. Stubbed."""
    print("[zipperdb] skipped: web form only, no batch export "
          "(https://zipperdb.mbi.ucla.edu)")
    return {"dataset": "zipperdb", "skipped": True,
            "reason": "single-sequence form only, no batch export"}


def prepare_cadd_hex(force: bool = False) -> dict:
    """CADD-Hex — URL needs verification; superseded by CPAD 2.0
    integration via the iAmyP repo (github.com/xialab-ahu/iAmyP)."""
    print("[cadd_hex] superseded: see cpad_v2_*aa datasets for "
          "length-extended amyloid benchmarks")
    return {"dataset": "cadd_hex", "skipped": True,
            "reason": "superseded by cpad_v2_*aa via iAmyP"}


# ---------------------------------------------------------------------------
# iAmyP train / test splits of WaltzDB 2.0 (apples-to-apples for
# Phase 2 comparison vs AggBERT, iAmyP, etc.)
# Source: github.com/xialab-ahu/iAmyP/datasets/
# ---------------------------------------------------------------------------

IAMYP_REFERENCE = (
    "Liu Y. et al. 2024. iAmyP: A Multi-view Learning for Amyloidogenic "
    "Hexapeptides Identification Based on Sequence Least Squares Programming. "
    "Interdiscip Sci Comput Life Sci. github.com/xialab-ahu/iAmyP. "
    "Test/train splits of WaltzDB 2.0 (deduplicated, 1399 hex peptides)."
)


def _process_simple_seq_label(raw_path: Path, dataset_name: str,
                              source_class_pos: str = "amyloid",
                              source_class_neg: str = "non-amyloid",
                              has_capitalized_seq_col: bool = False) -> list[dict]:
    """Generic processor for raw CSVs with columns: sequence,label."""
    records: list[dict] = []
    seq_col = "Sequence" if has_capitalized_seq_col else "sequence"
    with open(raw_path, newline="") as f:
        reader = csv.DictReader(f)
        for i, row in enumerate(reader):
            seq = _validate_record(row.get(seq_col, "") or row.get("sequence", "") or row.get("Sequence", ""))
            if seq is None:
                continue
            try:
                label = int(row.get("label", "").strip())
            except ValueError:
                continue
            if label not in (0, 1):
                continue
            records.append({
                "sequence": seq,
                "label": label,
                "source_id": f"row{i}",
                "origin_dataset": dataset_name,
                "source_class": source_class_pos if label == 1 else source_class_neg,
                "length": len(seq),
                "notes": "",
            })
    return records


def _prepare_local_csv(name: str, source_class_pos: str = "amyloid",
                      has_capitalized_seq_col: bool = False,
                      reference: str = IAMYP_REFERENCE) -> dict:
    """Run a local CSV through canonical processing. Assumes the raw
    file has already been staged under data/benchmarks/<name>/raw/."""
    print(f"[{name}]")
    raw_dir = DATA_ROOT / name / "raw"
    raw_files = sorted(raw_dir.glob("*.csv"))
    if not raw_files:
        return {"dataset": name, "skipped": True, "reason": "no raw files staged"}
    records: list[dict] = []
    for raw_path in raw_files:
        records.extend(_process_simple_seq_label(
            raw_path, name,
            source_class_pos=source_class_pos,
            has_capitalized_seq_col=has_capitalized_seq_col,
        ))
    label_dist = {0: 0, 1: 0}
    for r in records:
        label_dist[r["label"]] += 1
    out_path = _write_processed(records, name)
    meta_path = _write_metadata(
        name,
        f"local-staged: {raw_files[0].name}",
        raw_files,
        len(records),
        {"non_amyloid": label_dist[0], "amyloid": label_dist[1]},
        notes=reference,
    )
    print(f"  records: {len(records)}  amyloid: {label_dist[1]}  non-amyloid: {label_dist[0]}")
    print(f"  processed: {out_path}")
    return {
        "dataset": name,
        "records": len(records),
        "label_distribution": label_dist,
        "processed": str(out_path),
        "metadata": str(meta_path),
    }


def prepare_iamyp_test_waltzdb(force: bool = False) -> dict:
    return _prepare_local_csv("iamyp_test_waltzdb")


def prepare_iamyp_train_waltzdb(force: bool = False) -> dict:
    return _prepare_local_csv("iamyp_train_waltzdb")


CPAD_REFERENCE = (
    "CPAD 2.0 — Curated Protein Aggregation Database 2.0. "
    "Length-extended amyloid sequences (7-10 AAs) sourced from CPAD 2.0 "
    "via the iAmyP project (github.com/xialab-ahu/iAmyP). "
    "Used for length-aware threshold calibration in PMAS v0.3."
)


def prepare_cpad_v2_7aa(force: bool = False) -> dict:
    return _prepare_local_csv("cpad_v2_7aa", reference=CPAD_REFERENCE)


def prepare_cpad_v2_8aa(force: bool = False) -> dict:
    return _prepare_local_csv("cpad_v2_8aa", reference=CPAD_REFERENCE)


def prepare_cpad_v2_9aa(force: bool = False) -> dict:
    return _prepare_local_csv("cpad_v2_9aa", reference=CPAD_REFERENCE)


def prepare_cpad_v2_10aa(force: bool = False) -> dict:
    return _prepare_local_csv("cpad_v2_10aa", reference=CPAD_REFERENCE)


# ---------------------------------------------------------------------------
# Dispatcher
# ---------------------------------------------------------------------------

DATASETS = {
    "waltzdb_v2":         prepare_waltzdb_v2,
    "amyload":            prepare_amyload,
    "zipperdb":           prepare_zipperdb,
    "cadd_hex":           prepare_cadd_hex,
    "iamyp_test_waltzdb": prepare_iamyp_test_waltzdb,
    "iamyp_train_waltzdb":prepare_iamyp_train_waltzdb,
    "cpad_v2_7aa":        prepare_cpad_v2_7aa,
    "cpad_v2_8aa":        prepare_cpad_v2_8aa,
    "cpad_v2_9aa":        prepare_cpad_v2_9aa,
    "cpad_v2_10aa":       prepare_cpad_v2_10aa,
}


def main() -> int:
    p = argparse.ArgumentParser(description="PMAS benchmark dataset preparation")
    p.add_argument("--dataset", choices=list(DATASETS.keys()),
                   help="prepare a single dataset by name")
    p.add_argument("--all", action="store_true",
                   help="prepare every available dataset")
    p.add_argument("--force", action="store_true",
                   help="re-fetch even if cached")
    p.add_argument("--summary-out", default=None,
                   help="write summary JSON to this path")
    args = p.parse_args()

    if not args.dataset and not args.all:
        p.error("provide --dataset NAME or --all")

    targets = list(DATASETS.keys()) if args.all else [args.dataset]
    summary = []
    for name in targets:
        try:
            result = DATASETS[name](force=args.force)
            summary.append(result)
        except Exception as e:
            print(f"[{name}] ERROR: {type(e).__name__}: {e}", file=sys.stderr)
            summary.append({"dataset": name, "error": str(e)})

    if args.summary_out:
        with open(args.summary_out, "w") as f:
            json.dump(summary, f, indent=2)
        print(f"\nsummary: {args.summary_out}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
