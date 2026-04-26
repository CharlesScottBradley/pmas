"""
Phase 2 evaluation harness.

For each dataset under data/benchmarks/, score it with PMAS amyloid_v1
(and optionally amyloid_v1_simple), compute Youden-J optimal threshold
on that dataset, and report headline metrics.

Used to:
1. Confirm PMAS is apples-to-apples competitive on the AggBERT/iAmyP
   WaltzDB 2.0 test split.
2. Calibrate per-length thresholds for v0.3 on CPAD 2.0 length 7-10.
3. Generate the comparison table inputs for FINDINGS_PHASE2.md.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
from sklearn.metrics import (
    accuracy_score, balanced_accuracy_score, confusion_matrix,
    f1_score, matthews_corrcoef, roc_auc_score, roc_curve,
    precision_score, recall_score,
)

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from tools.score_engine import load_parameters, score_sequence

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_ROOT = REPO_ROOT / "data" / "benchmarks"
OUT_DIR = REPO_ROOT / "results" / "phase2"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def load_dataset(name: str) -> list[dict]:
    csv_path = DATA_ROOT / name / "processed" / f"{name}.csv"
    rows = []
    with open(csv_path, newline="") as f:
        for row in csv.DictReader(f):
            row["label"] = int(row["label"])
            row["length"] = int(row["length"])
            rows.append(row)
    return rows


def youden_thr(y, s):
    if len(np.unique(y)) < 2:
        return None, None
    fpr, tpr, thr = roc_curve(y, s)
    j = tpr - fpr
    idx = int(np.argmax(j))
    return float(thr[idx]), float(j[idx])


def metrics_at(y, s, t):
    yp = (s >= t).astype(int)
    tn, fp, fn, tp = confusion_matrix(y, yp, labels=[0, 1]).ravel()
    spec = tn / (tn + fp) if (tn + fp) else 0.0
    return {
        "threshold": float(t),
        "auc": float(roc_auc_score(y, s)) if len(np.unique(y)) >= 2 else None,
        "mcc": float(matthews_corrcoef(y, yp)),
        "f1": float(f1_score(y, yp, zero_division=0)),
        "accuracy": float(accuracy_score(y, yp)),
        "balanced_accuracy": float(balanced_accuracy_score(y, yp)),
        "sensitivity": float(recall_score(y, yp, zero_division=0)),
        "specificity": float(spec),
        "precision": float(precision_score(y, yp, zero_division=0)),
        "tp": int(tp), "fp": int(fp), "tn": int(tn), "fn": int(fn),
    }


def evaluate(name: str, score_fn: str = "amyloid_v1",
             override_threshold: float | None = None) -> dict:
    params = load_parameters()
    rows = load_dataset(name)
    seqs, ys = [], []
    for r in rows:
        try:
            sr = score_sequence(r["sequence"], params, score_fn=score_fn)
        except ValueError:
            continue
        seqs.append({
            "seq": r["sequence"], "len": r["length"], "label": r["label"],
            "score": sr.score, "decision": sr.decision, "engine_threshold": sr.threshold,
        })
        ys.append(r["label"])
    y = np.array(ys)
    s = np.array([x["score"] for x in seqs])
    out = {
        "dataset": name, "score_fn": score_fn,
        "n": len(seqs),
        "n_pos": int((y == 1).sum()),
        "n_neg": int((y == 0).sum()),
    }
    if len(np.unique(y)) < 2:
        out["note"] = "single-class dataset"
        return out
    auc = float(roc_auc_score(y, s))
    out["auc"] = auc
    yopt, j = youden_thr(y, s)
    out["youden_j_threshold"] = yopt
    out["youden_j_value"] = j
    out["metrics_at_youden"] = metrics_at(y, s, yopt)

    if override_threshold is not None:
        out["override_threshold"] = override_threshold
        out["metrics_at_override"] = metrics_at(y, s, override_threshold)

    # Engine decision (uses length-aware threshold from parameters.yml)
    yp_engine = np.array([1 if x["decision"] == "amyloid" else 0 for x in seqs])
    tn, fp, fn, tp = confusion_matrix(y, yp_engine, labels=[0, 1]).ravel()
    out["metrics_at_engine_decision"] = {
        "threshold_mode": "length-aware (engine)",
        "auc": auc,
        "mcc": float(matthews_corrcoef(y, yp_engine)),
        "f1": float(f1_score(y, yp_engine, zero_division=0)),
        "accuracy": float(accuracy_score(y, yp_engine)),
        "balanced_accuracy": float(balanced_accuracy_score(y, yp_engine)),
        "sensitivity": float(recall_score(y, yp_engine, zero_division=0)),
        "specificity": float(tn / (tn + fp)) if (tn + fp) else 0.0,
        "precision": float(precision_score(y, yp_engine, zero_division=0)),
        "tp": int(tp), "fp": int(fp), "tn": int(tn), "fn": int(fn),
    }
    return out


def main() -> int:
    targets = [
        # WaltzDB hex apples-to-apples for AggBERT/iAmyP
        ("iamyp_test_waltzdb", "amyloid_v1", None),
        ("iamyp_test_waltzdb", "amyloid_v1_simple", None),
        ("iamyp_train_waltzdb", "amyloid_v1", None),
        # Length-extended CPAD 2.0 for L>6 calibration
        ("cpad_v2_7aa", "amyloid_v1", None),
        ("cpad_v2_8aa", "amyloid_v1", None),
        ("cpad_v2_9aa", "amyloid_v1", None),
        ("cpad_v2_10aa", "amyloid_v1", None),
        # Full WaltzDB 2.0 for completeness
        ("waltzdb_v2", "amyloid_v1", None),
        ("waltzdb_v2", "amyloid_v1_simple", None),
    ]
    all_results = []
    for name, fn, override in targets:
        try:
            r = evaluate(name, fn, override)
        except Exception as e:
            r = {"dataset": name, "score_fn": fn, "error": f"{type(e).__name__}: {e}"}
        all_results.append(r)
        print(f"\n[{name}/{fn}]")
        if "error" in r:
            print(f"  ERROR: {r['error']}")
            continue
        print(f"  n={r['n']} (pos {r['n_pos']}, neg {r['n_neg']})")
        if "note" in r:
            print(f"  NOTE: {r['note']}")
            continue
        print(f"  AUC: {r['auc']:.4f}")
        print(f"  Youden-J optimal threshold: {r['youden_j_threshold']:.3f} (J={r['youden_j_value']:.3f})")
        m = r["metrics_at_youden"]
        print(f"  At Youden-J: MCC {m['mcc']:.3f}, F1 {m['f1']:.3f}, "
              f"BAcc {m['balanced_accuracy']:.3f}, Sens {m['sensitivity']:.3f}, Spec {m['specificity']:.3f}")
        m = r["metrics_at_engine_decision"]
        print(f"  At engine length-aware: MCC {m['mcc']:.3f}, F1 {m['f1']:.3f}, "
              f"BAcc {m['balanced_accuracy']:.3f}, Sens {m['sensitivity']:.3f}, Spec {m['specificity']:.3f}")

    out_path = OUT_DIR / "evaluation_results.json"
    with open(out_path, "w") as f:
        json.dump(all_results, f, indent=2)
    print(f"\nWrote {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
