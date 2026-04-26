"""
PMAS — benchmark runner.

Loads canonical-schema dataset(s) prepared by prepare_benchmarks.py,
runs PMAS amyloid_v1 over every sequence, and reports performance
metrics (AUC, MCC, sensitivity, specificity, F1, accuracy, balanced
accuracy) per dataset plus per-length and per-charge breakdowns.

Outputs:
    results/<dataset>/scores.csv          per-sequence scores
    results/<dataset>/metrics.json        headline metrics
    results/<dataset>/breakdown.json      length and charge bin breakdowns
    results/<dataset>/REPORT.md           human-readable summary

Usage:
    python tools/benchmark_runner.py --dataset waltzdb_v2
    python tools/benchmark_runner.py --all
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    matthews_corrcoef,
    roc_auc_score,
)

# Path hack so this runs from repo root without install
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from tools.score_engine import load_parameters, score_sequence

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_ROOT = REPO_ROOT / "data" / "benchmarks"
RESULTS_ROOT = REPO_ROOT / "results"


def load_dataset(name: str) -> list[dict]:
    """Load a processed canonical-schema dataset."""
    csv_path = DATA_ROOT / name / "processed" / f"{name}.csv"
    if not csv_path.exists():
        raise FileNotFoundError(
            f"Dataset {name} not prepared. Run "
            f"`python tools/prepare_benchmarks.py --dataset {name}` first.\n"
            f"Expected: {csv_path}"
        )
    records = []
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            row["label"] = int(row["label"])
            row["length"] = int(row["length"])
            records.append(row)
    return records


def score_dataset(records: list[dict], params: dict, score_fn: str = "amyloid_v1") -> list[dict]:
    """Run PMAS over every record and attach scores. Score functions
    that do not return charge / turn-breaker components have those
    fields filled with 0 so downstream breakdowns still work."""
    out = []
    for rec in records:
        try:
            r = score_sequence(rec["sequence"], params, score_fn=score_fn)
        except ValueError:
            continue
        out.append({
            **rec,
            "score": r.score,
            "decision": r.decision,
            "mean_beta_propensity": r.components.get("mean_beta_propensity", 0.0),
            "mean_hydrophobicity": r.components.get("mean_hydrophobicity", 0.0),
            "fraction_charged": r.components.get("fraction_charged", 0.0),
            "fraction_interior_turn_breaker": r.components.get("fraction_interior_turn_breaker", 0.0),
        })
    return out


def _y_pred_from_decisions(scored: list[dict]) -> np.ndarray:
    """Pull the length-aware decision from each scored row."""
    return np.array([1 if r["decision"] == "amyloid" else 0 for r in scored])


def _threshold_summary(scored: list[dict]) -> str:
    """Summarize which length-aware thresholds were applied."""
    by_len: dict[int, set] = {}
    for r in scored:
        by_len.setdefault(r["length"], set())
    # We don't have the threshold value per-row in scored output;
    # callers should look it up from params for reporting. Return a
    # human-readable summary of the lengths covered.
    return f"length-aware ({sorted(by_len.keys())})"


def compute_metrics(scored: list[dict]) -> dict:
    """Compute headline metrics, using per-row length-aware decisions."""
    y_true = np.array([r["label"] for r in scored])
    y_score = np.array([r["score"] for r in scored])
    y_pred = _y_pred_from_decisions(scored)

    auc = float(roc_auc_score(y_true, y_score))
    mcc = float(matthews_corrcoef(y_true, y_pred))
    f1 = float(f1_score(y_true, y_pred, zero_division=0))
    acc = float(accuracy_score(y_true, y_pred))
    bacc = float(balanced_accuracy_score(y_true, y_pred))

    tn, fp, fn, tp = confusion_matrix(y_true, y_pred, labels=[0, 1]).ravel()
    sensitivity = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    specificity = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    precision = tp / (tp + fp) if (tp + fp) > 0 else 0.0

    return {
        "n": int(len(scored)),
        "n_positive": int(y_true.sum()),
        "n_negative": int((1 - y_true).sum()),
        "threshold_mode": "length-aware (decisions from score engine)",
        "auc": auc,
        "mcc": mcc,
        "f1": f1,
        "accuracy": acc,
        "balanced_accuracy": bacc,
        "sensitivity": float(sensitivity),
        "specificity": float(specificity),
        "precision": float(precision),
        "confusion_matrix": {
            "tn": int(tn), "fp": int(fp), "fn": int(fn), "tp": int(tp),
        },
    }


def breakdown_by_length(scored: list[dict]) -> list[dict]:
    """Per-length-bin AUC and accuracy. Uses length-aware decisions."""
    by_len: dict[int, list[dict]] = {}
    for r in scored:
        by_len.setdefault(r["length"], []).append(r)

    out = []
    for L in sorted(by_len.keys()):
        bucket = by_len[L]
        if len(bucket) < 5:
            continue
        y_true = np.array([r["label"] for r in bucket])
        if y_true.sum() == 0 or y_true.sum() == len(bucket):
            out.append({
                "length": L, "n": len(bucket),
                "n_positive": int(y_true.sum()),
                "n_negative": int(len(bucket) - y_true.sum()),
                "auc": None, "accuracy": None,
                "note": "single-class bucket",
            })
            continue
        y_score = np.array([r["score"] for r in bucket])
        y_pred = _y_pred_from_decisions(bucket)
        out.append({
            "length": L,
            "n": len(bucket),
            "n_positive": int(y_true.sum()),
            "n_negative": int(len(bucket) - y_true.sum()),
            "auc": float(roc_auc_score(y_true, y_score)),
            "accuracy": float(accuracy_score(y_true, y_pred)),
        })
    return out


def breakdown_by_charge_fraction(scored: list[dict],
                                  bins: tuple = (0.0, 0.17, 0.34, 1.01)) -> list[dict]:
    """Per-charge-fraction-bin AUC and accuracy. Uses length-aware decisions."""
    out = []
    for low, high in zip(bins[:-1], bins[1:]):
        bucket = [r for r in scored if low <= r["fraction_charged"] < high]
        if len(bucket) < 5:
            continue
        y_true = np.array([r["label"] for r in bucket])
        if y_true.sum() == 0 or y_true.sum() == len(bucket):
            out.append({
                "fraction_charged_min": low,
                "fraction_charged_max": high,
                "n": len(bucket),
                "n_positive": int(y_true.sum()),
                "n_negative": int(len(bucket) - y_true.sum()),
                "auc": None, "accuracy": None,
                "note": "single-class bucket",
            })
            continue
        y_score = np.array([r["score"] for r in bucket])
        y_pred = _y_pred_from_decisions(bucket)
        out.append({
            "fraction_charged_min": low,
            "fraction_charged_max": high,
            "n": len(bucket),
            "n_positive": int(y_true.sum()),
            "n_negative": int(len(bucket) - y_true.sum()),
            "auc": float(roc_auc_score(y_true, y_score)),
            "accuracy": float(accuracy_score(y_true, y_pred)),
        })
    return out


def write_outputs(name: str, scored: list[dict], metrics: dict,
                  length_bd: list[dict], charge_bd: list[dict]) -> dict:
    out_dir = RESULTS_ROOT / name
    out_dir.mkdir(parents=True, exist_ok=True)

    # Per-sequence scores
    scores_path = out_dir / "scores.csv"
    fieldnames = [
        "sequence", "length", "label", "score", "decision",
        "mean_beta_propensity", "mean_hydrophobicity",
        "fraction_charged", "fraction_interior_turn_breaker",
        "source_id", "origin_dataset", "source_class", "notes",
    ]
    with open(scores_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for r in scored:
            writer.writerow(r)

    # Headline metrics
    metrics_path = out_dir / "metrics.json"
    with open(metrics_path, "w") as f:
        json.dump(metrics, f, indent=2)

    # Breakdowns
    bd_path = out_dir / "breakdown.json"
    with open(bd_path, "w") as f:
        json.dump({"by_length": length_bd, "by_charge_fraction": charge_bd}, f, indent=2)

    # Human-readable
    report_path = out_dir / "REPORT.md"
    write_report(report_path, name, metrics, length_bd, charge_bd)

    return {
        "scores_csv": str(scores_path),
        "metrics_json": str(metrics_path),
        "breakdown_json": str(bd_path),
        "report_md": str(report_path),
    }


def write_report(path: Path, name: str, metrics: dict,
                 length_bd: list[dict], charge_bd: list[dict]) -> None:
    cm = metrics["confusion_matrix"]
    lines = [
        f"# PMAS validation — {name}",
        "",
        f"Score function: amyloid_v1.  Threshold: {metrics.get('threshold_mode', 'fixed')}",
        "",
        "## Headline",
        "",
        f"- N = {metrics['n']} ({metrics['n_positive']} amyloid, {metrics['n_negative']} non-amyloid)",
        f"- AUC: **{metrics['auc']:.4f}**",
        f"- MCC: {metrics['mcc']:.4f}",
        f"- F1: {metrics['f1']:.4f}",
        f"- Accuracy: {metrics['accuracy']:.4f}",
        f"- Balanced accuracy: {metrics['balanced_accuracy']:.4f}",
        f"- Sensitivity: {metrics['sensitivity']:.4f}",
        f"- Specificity: {metrics['specificity']:.4f}",
        f"- Precision: {metrics['precision']:.4f}",
        "",
        "## Confusion matrix at threshold",
        "",
        f"|              | predicted amyloid | predicted non-amyloid |",
        f"|--------------|-------------------|-----------------------|",
        f"| true amyloid | {cm['tp']:>17d} | {cm['fn']:>21d} |",
        f"| true non-amy | {cm['fp']:>17d} | {cm['tn']:>21d} |",
        "",
    ]

    if length_bd:
        lines.extend([
            "## Breakdown by sequence length",
            "",
            "| length | n | amyloid | non-amyloid | AUC | accuracy |",
            "|-------:|--:|--------:|------------:|----:|---------:|",
        ])
        for b in length_bd:
            auc = f"{b['auc']:.4f}" if b['auc'] is not None else "n/a"
            acc = f"{b['accuracy']:.4f}" if b['accuracy'] is not None else "n/a"
            lines.append(
                f"| {b['length']} | {b['n']} | {b['n_positive']} | {b['n_negative']} | {auc} | {acc} |"
            )
        lines.append("")

    if charge_bd:
        lines.extend([
            "## Breakdown by fraction_charged bin",
            "",
            "| range | n | amyloid | non-amyloid | AUC | accuracy |",
            "|-------|--:|--------:|------------:|----:|---------:|",
        ])
        for b in charge_bd:
            auc = f"{b['auc']:.4f}" if b['auc'] is not None else "n/a"
            acc = f"{b['accuracy']:.4f}" if b['accuracy'] is not None else "n/a"
            lines.append(
                f"| [{b['fraction_charged_min']:.2f}, {b['fraction_charged_max']:.2f}) "
                f"| {b['n']} | {b['n_positive']} | {b['n_negative']} | {auc} | {acc} |"
            )
        lines.append("")

    path.write_text("\n".join(lines) + "\n")


def run_dataset(name: str, score_fn: str = "amyloid_v1") -> dict:
    """End-to-end: load, score, metric, persist."""
    print(f"[{name}]")
    params = load_parameters()
    records = load_dataset(name)
    print(f"  loaded {len(records)} records")
    scored = score_dataset(records, params, score_fn=score_fn)
    print(f"  scored {len(scored)} (skipped {len(records) - len(scored)})")
    metrics = compute_metrics(scored)
    length_bd = breakdown_by_length(scored)
    charge_bd = breakdown_by_charge_fraction(scored)
    paths = write_outputs(name, scored, metrics, length_bd, charge_bd)

    print(f"  AUC: {metrics['auc']:.4f}")
    print(f"  MCC: {metrics['mcc']:.4f}")
    print(f"  F1: {metrics['f1']:.4f}")
    print(f"  accuracy: {metrics['accuracy']:.4f}")
    print(f"  balanced_accuracy: {metrics['balanced_accuracy']:.4f}")
    print(f"  sens: {metrics['sensitivity']:.4f}  spec: {metrics['specificity']:.4f}")
    print(f"  report: {paths['report_md']}")

    return {
        "dataset": name,
        "metrics": metrics,
        "outputs": paths,
        "n_breakdown_length_bins": len(length_bd),
        "n_breakdown_charge_bins": len(charge_bd),
    }


def main() -> int:
    p = argparse.ArgumentParser(description="PMAS benchmark runner")
    p.add_argument("--dataset", help="single dataset name")
    p.add_argument("--all", action="store_true",
                   help="run every prepared dataset under data/benchmarks/")
    p.add_argument("--score-fn", default="amyloid_v1",
                   help="score function name (default amyloid_v1)")
    p.add_argument("--summary-out", default=None,
                   help="write all-dataset summary JSON to this path")
    args = p.parse_args()

    if not args.dataset and not args.all:
        p.error("provide --dataset NAME or --all")

    if args.all:
        targets = sorted([d.name for d in DATA_ROOT.iterdir()
                          if d.is_dir() and (d / "processed" / f"{d.name}.csv").exists()])
    else:
        targets = [args.dataset]

    summary = []
    for name in targets:
        try:
            result = run_dataset(name, score_fn=args.score_fn)
            summary.append(result)
        except Exception as e:
            print(f"[{name}] ERROR: {type(e).__name__}: {e}", file=sys.stderr)
            summary.append({"dataset": name, "error": str(e)})

    if args.summary_out:
        Path(args.summary_out).parent.mkdir(parents=True, exist_ok=True)
        with open(args.summary_out, "w") as f:
            json.dump(summary, f, indent=2)
        print(f"\nsummary: {args.summary_out}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
