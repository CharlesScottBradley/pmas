"""
PMAS Phase 5 — final v0.5 calibration: thresholds + amyloid_v1_simple
+ frozen residue values + 5-fold CV stability.

Locks in the lam_beta=0.10, lam_hydro=0.001 candidate values and
produces:

  - WaltzDB 2.0 hex L=6 Youden-J threshold + bootstrap 95% CI
  - CPAD 2.0 L=7 Youden-J threshold + bootstrap 95% CI
  - 5-fold CV threshold stability (mean ± std)
  - amyloid_v1_simple (two-term β·H, no penalties) refreshed AUC + threshold
  - per-length AUC breakdown vs v0.4

Output: results/phase5/v05_recal.json
        results/phase5/v05_values.json   (frozen residue table for parameters.yml)
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
from sklearn.metrics import (
    matthews_corrcoef, f1_score, balanced_accuracy_score, roc_auc_score,
)
from sklearn.model_selection import StratifiedKFold

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
from tools.score_engine import load_parameters

OUT_DIR = REPO_ROOT / "results" / "phase5"
OUT_DIR.mkdir(parents=True, exist_ok=True)

RESIDUES_20 = list("ACDEFGHIKLMNPQRSTVWY")
RESIDUE_IDX = {r: i for i, r in enumerate(RESIDUES_20)}

INTERIOR_MARGIN = 2
CHARGE_THRESHOLD = 0.5
W_G = 0.30
W_P = 1.20

# Frozen v0.5 fitted values (lam_beta=0.10, lam_hydro=0.001, seed=0)
V05_BETA = {
    "A": 0.5800, "C": 0.7492, "D": 0.3383, "E": 0.3882, "F": 0.7245,
    "G": 0.2819, "H": 0.5703, "I": 0.7791, "K": 0.4783, "L": 0.6191,
    "M": 0.5818, "N": 0.4119, "P": 0.0532, "Q": 0.6283, "R": 0.4637,
    "S": 0.4930, "T": 0.7972, "V": 0.9129, "W": 0.6912, "Y": 0.8747,
}
V05_HYDRO = {
    "A": 1.6996, "C": 2.9912, "D": 1.0671, "E": 2.4913, "F": 4.6585,
    "G": 1.9208, "H": 1.9469, "I": 6.0285, "K": 3.0507, "L": 5.7576,
    "M": 3.0441, "N": 1.5142, "P": 1.5366, "Q": 1.2999, "R": 1.0875,
    "S": 1.7593, "T": 0.0000, "V": 5.2878, "W": 6.4244, "Y": 2.7432,
}


def encode_with_values(seqs: list[str], beta_map: dict, hydro_map: dict,
                       residues_meta: dict) -> dict:
    n = len(seqs)
    counts = np.zeros((n, 20))
    f_charged = np.zeros(n)
    f_G_int = np.zeros(n)
    f_P_int = np.zeros(n)
    L_arr = np.zeros(n)
    for i, s in enumerate(seqs):
        L = len(s)
        L_arr[i] = L
        for r in s:
            if r in RESIDUE_IDX:
                counts[i, RESIDUE_IDX[r]] += 1.0
        f_charged[i] = sum(1 for r in s
                           if r in residues_meta and
                           abs(residues_meta[r]["charge_pH7"]) >= CHARGE_THRESHOLD) / L
        if L > 2 * INTERIOR_MARGIN:
            interior = s[INTERIOR_MARGIN:L - INTERIOR_MARGIN]
            n_int = max(1, len(interior))
            f_G_int[i] = sum(1 for r in interior if r == "G") / n_int
            f_P_int[i] = sum(1 for r in interior if r == "P") / n_int
    return {
        "counts": counts, "L": L_arr,
        "f_charged": f_charged, "f_G_int": f_G_int, "f_P_int": f_P_int,
    }


def score_v05_full(enc: dict, beta_map: dict, hydro_map: dict) -> np.ndarray:
    beta_vec = np.array([beta_map[r] for r in RESIDUES_20])
    hydro_vec = np.array([hydro_map[r] for r in RESIDUES_20])
    mean_beta = enc["counts"] @ beta_vec / enc["L"]
    mean_hydro = enc["counts"] @ hydro_vec / enc["L"]
    pen_tb = np.maximum(0.0, 1.0 - W_G * enc["f_G_int"] - W_P * enc["f_P_int"])
    return mean_beta * mean_hydro * (1.0 - enc["f_charged"]) * pen_tb


def score_v05_simple(enc: dict, beta_map: dict, hydro_map: dict) -> np.ndarray:
    beta_vec = np.array([beta_map[r] for r in RESIDUES_20])
    hydro_vec = np.array([hydro_map[r] for r in RESIDUES_20])
    mean_beta = enc["counts"] @ beta_vec / enc["L"]
    mean_hydro = enc["counts"] @ hydro_vec / enc["L"]
    return mean_beta * mean_hydro


def youden_threshold(y: np.ndarray, scores: np.ndarray) -> float:
    cands = np.sort(np.unique(scores))
    best_t, best_j = float(np.median(scores)), -1.0
    for t in cands:
        pred = (scores >= t).astype(int)
        tp = int(((pred == 1) & (y == 1)).sum())
        fn = int(((pred == 0) & (y == 1)).sum())
        fp = int(((pred == 1) & (y == 0)).sum())
        tn = int(((pred == 0) & (y == 0)).sum())
        sens = tp / (tp + fn) if (tp + fn) > 0 else 0.0
        spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0
        j = sens + spec - 1.0
        if j > best_j:
            best_j = j
            best_t = float(t)
    return best_t


def bootstrap_threshold_ci(y: np.ndarray, scores: np.ndarray,
                           n_boot: int = 1000, seed: int = 0) -> dict:
    rng = np.random.default_rng(seed)
    thrs = []
    n = len(y)
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        if len(np.unique(y[idx])) < 2:
            continue
        thrs.append(youden_threshold(y[idx], scores[idx]))
    thrs = np.asarray(thrs)
    return {
        "mean": float(np.mean(thrs)),
        "std": float(np.std(thrs)),
        "ci_low_95": float(np.quantile(thrs, 0.025)),
        "ci_high_95": float(np.quantile(thrs, 0.975)),
        "median": float(np.median(thrs)),
    }


def metrics_at(y: np.ndarray, s: np.ndarray, t: float) -> dict:
    pred = (s >= t).astype(int)
    tp = int(((pred == 1) & (y == 1)).sum())
    fn = int(((pred == 0) & (y == 1)).sum())
    fp = int(((pred == 1) & (y == 0)).sum())
    tn = int(((pred == 0) & (y == 0)).sum())
    return {
        "auc": float(roc_auc_score(y, s)),
        "mcc": float(matthews_corrcoef(y, pred)),
        "f1": float(f1_score(y, pred)),
        "bal_acc": float(balanced_accuracy_score(y, pred)),
        "sens": tp / (tp + fn) if (tp + fn) else 0.0,
        "spec": tn / (tn + fp) if (tn + fp) else 0.0,
        "tp": tp, "fn": fn, "fp": fp, "tn": tn,
        "n": int(len(y)),
        "threshold": float(t),
    }


def cv_threshold_stability(seqs: list[str], y: np.ndarray, residues_meta: dict,
                            beta_map: dict, hydro_map: dict,
                            n_splits: int = 5, seed: int = 42) -> dict:
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    enc_full = encode_with_values(seqs, beta_map, hydro_map, residues_meta)
    aucs, mccs, thrs = [], [], []
    for tr, te in skf.split(seqs, y):
        enc_tr = {k: enc_full[k][tr] for k in enc_full}
        enc_te = {k: enc_full[k][te] for k in enc_full}
        s_tr = score_v05_full(enc_tr, beta_map, hydro_map)
        s_te = score_v05_full(enc_te, beta_map, hydro_map)
        t = youden_threshold(y[tr], s_tr)
        thrs.append(t)
        aucs.append(roc_auc_score(y[te], s_te))
        pred_te = (s_te >= t).astype(int)
        mccs.append(matthews_corrcoef(y[te], pred_te))
    return {
        "auc_mean": float(np.mean(aucs)), "auc_std": float(np.std(aucs)),
        "mcc_mean": float(np.mean(mccs)), "mcc_std": float(np.std(mccs)),
        "threshold_mean": float(np.mean(thrs)), "threshold_std": float(np.std(thrs)),
    }


def load_csv(path: Path) -> tuple[list[str], np.ndarray]:
    seqs, y = [], []
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            seqs.append(row["sequence"])
            y.append(int(row["label"]))
    return seqs, np.array(y)


def load_csv_filtered(path: Path, length: int) -> tuple[list[str], np.ndarray]:
    seqs, y = [], []
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            if int(row["length"]) != length:
                continue
            seqs.append(row["sequence"])
            y.append(int(row["label"]))
    return seqs, np.array(y)


def main() -> int:
    params = load_parameters()
    residues_meta = params["residues"]

    print("=== WaltzDB 2.0 hex (L=6) v0.5 calibration ===")
    waltz_path = REPO_ROOT / "results" / "waltzdb_v2" / "scores.csv"
    seqs_w, y_w = load_csv_filtered(waltz_path, 6)
    print(f"  n={len(seqs_w)}, n_pos={int(y_w.sum())}, n_neg={int((y_w==0).sum())}")

    enc_w = encode_with_values(seqs_w, V05_BETA, V05_HYDRO, residues_meta)
    s_w = score_v05_full(enc_w, V05_BETA, V05_HYDRO)
    thr_w = youden_threshold(y_w, s_w)
    boot_w = bootstrap_threshold_ci(y_w, s_w, n_boot=1000, seed=0)
    print(f"  Youden-J threshold: {thr_w:.3f}")
    print(f"  Bootstrap 95% CI: [{boot_w['ci_low_95']:.3f}, {boot_w['ci_high_95']:.3f}]")
    print(f"  Bootstrap mean ± std: {boot_w['mean']:.3f} ± {boot_w['std']:.3f}")

    m_w = metrics_at(y_w, s_w, thr_w)
    print(f"  AUC={m_w['auc']:.4f} MCC={m_w['mcc']:.4f} F1={m_w['f1']:.4f}")
    print(f"  TP={m_w['tp']} FN={m_w['fn']} FP={m_w['fp']} TN={m_w['tn']}")

    cv_w = cv_threshold_stability(seqs_w, y_w, residues_meta, V05_BETA, V05_HYDRO)
    print(f"  5-fold CV: AUC {cv_w['auc_mean']:.4f}±{cv_w['auc_std']:.4f}  "
          f"MCC {cv_w['mcc_mean']:.4f}±{cv_w['mcc_std']:.4f}  "
          f"thr {cv_w['threshold_mean']:.3f}±{cv_w['threshold_std']:.3f}")

    # amyloid_v1_simple refresh
    print("\n=== amyloid_v1_simple (β · H) v0.5 ===")
    s_simple = score_v05_simple(enc_w, V05_BETA, V05_HYDRO)
    thr_simple = youden_threshold(y_w, s_simple)
    boot_simple = bootstrap_threshold_ci(y_w, s_simple, n_boot=1000, seed=1)
    m_simple = metrics_at(y_w, s_simple, thr_simple)
    print(f"  Youden-J threshold: {thr_simple:.3f}")
    print(f"  CI 95: [{boot_simple['ci_low_95']:.3f}, {boot_simple['ci_high_95']:.3f}]")
    print(f"  AUC={m_simple['auc']:.4f} MCC={m_simple['mcc']:.4f} F1={m_simple['f1']:.4f}")

    print("\n=== CPAD 2.0 L=7 v0.5 calibration ===")
    cpad7 = REPO_ROOT / "results" / "cpad_v2_7aa" / "scores.csv"
    seqs_7, y_7 = load_csv(cpad7)
    print(f"  n={len(seqs_7)}, n_pos={int(y_7.sum())}, n_neg={int((y_7==0).sum())}")
    enc_7 = encode_with_values(seqs_7, V05_BETA, V05_HYDRO, residues_meta)
    s_7 = score_v05_full(enc_7, V05_BETA, V05_HYDRO)
    thr_7 = youden_threshold(y_7, s_7)
    boot_7 = bootstrap_threshold_ci(y_7, s_7, n_boot=1000, seed=2)
    m_7 = metrics_at(y_7, s_7, thr_7)
    print(f"  Youden-J threshold: {thr_7:.3f}")
    print(f"  Bootstrap 95% CI: [{boot_7['ci_low_95']:.3f}, {boot_7['ci_high_95']:.3f}]")
    print(f"  AUC={m_7['auc']:.4f} MCC={m_7['mcc']:.4f}")

    # Per-length AUC breakdown on CPAD
    print("\n=== Per-length CPAD breakdown ===")
    per_length = {}
    for L in [7, 8, 9, 10]:
        path = REPO_ROOT / "results" / f"cpad_v2_{L}aa" / "scores.csv"
        if not path.exists():
            continue
        seqs_L, y_L = load_csv(path)
        if len(seqs_L) < 5:
            continue
        enc_L = encode_with_values(seqs_L, V05_BETA, V05_HYDRO, residues_meta)
        s_L = score_v05_full(enc_L, V05_BETA, V05_HYDRO)
        try:
            auc = float(roc_auc_score(y_L, s_L))
        except ValueError:
            auc = float("nan")
        per_length[f"L={L}"] = {"n": len(seqs_L), "auc": auc}
        print(f"  L={L}: n={len(seqs_L)}, AUC={auc:.4f}")

    # iAmyP test split
    print("\n=== iAmyP test split (held-out) ===")
    iamyp = REPO_ROOT / "results" / "iamyp_test_waltzdb" / "scores.csv"
    seqs_i, y_i = load_csv(iamyp)
    enc_i = encode_with_values(seqs_i, V05_BETA, V05_HYDRO, residues_meta)
    s_i = score_v05_full(enc_i, V05_BETA, V05_HYDRO)
    thr_i = youden_threshold(y_i, s_i)
    m_i = metrics_at(y_i, s_i, thr_i)
    print(f"  n={len(seqs_i)}, AUC={m_i['auc']:.4f} MCC={m_i['mcc']:.4f} F1={m_i['f1']:.4f}")

    out = {
        "v05_residue_values": {
            "residues_order": RESIDUES_20,
            "beta_propensity": V05_BETA,
            "hydrophobicity": V05_HYDRO,
        },
        "amyloid_v1": {
            "waltzdb_hex": {
                **m_w,
                "bootstrap_threshold": boot_w,
                "cv_5fold": cv_w,
            },
            "iamyp_test": m_i,
            "cpad_v2_7aa": {**m_7, "bootstrap_threshold": boot_7},
            "cpad_v2_per_length": per_length,
        },
        "amyloid_v1_simple": {
            "waltzdb_hex": {**m_simple, "bootstrap_threshold": boot_simple},
        },
    }
    with open(OUT_DIR / "v05_recal.json", "w") as f:
        json.dump(out, f, indent=2)

    # Frozen values for parameters.yml
    with open(OUT_DIR / "v05_values.json", "w") as f:
        json.dump({
            "residues_order": RESIDUES_20,
            "beta_propensity": V05_BETA,
            "hydrophobicity": V05_HYDRO,
            "thresholds": {
                "amyloid_v1": {
                    "L6": round(float(thr_w), 3),
                    "L6_ci_95": [round(boot_w['ci_low_95'], 3),
                                 round(boot_w['ci_high_95'], 3)],
                    "L7": round(float(thr_7), 3),
                    "L7_ci_95": [round(boot_7['ci_low_95'], 3),
                                 round(boot_7['ci_high_95'], 3)],
                    "fallback": 0.6,
                },
                "amyloid_v1_simple": {
                    "L6": round(float(thr_simple), 3),
                    "fallback": 1.5,
                },
            },
        }, f, indent=2)
    print(f"\nWrote {OUT_DIR / 'v05_recal.json'} and v05_values.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
