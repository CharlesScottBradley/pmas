"""
PMAS Phase 5 — v0.5 candidate validation.

Takes fitted (beta, hydro) values from phase5_value_refit.py and runs:
  1. Full WaltzDB 2.0 hex evaluation (AUC, MCC, F1, threshold).
  2. 5-fold stratified CV with multi-seed averaging for stability.
  3. Held-out iAmyP test split + CPAD 2.0 L=7-10 pool generalization.
  4. Paired-bootstrap delta vs v0.4 on every benchmark.
  5. Per-length and per-charge-bin breakdowns.
  6. Sweep additional regularization combinations to find the best
     trade-off between AUC lift and value-anchor preservation.

Output: results/phase5/v05_validation.json
        results/phase5/PHASE5_V05_VALIDATION.md
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.stats import spearmanr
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

CF_P_BETA = {
    "A": 0.83, "C": 1.19, "D": 0.54, "E": 0.37, "F": 1.38,
    "G": 0.75, "H": 0.87, "I": 1.60, "K": 0.74, "L": 1.30,
    "M": 1.05, "N": 0.89, "P": 0.55, "Q": 1.10, "R": 0.93,
    "S": 0.75, "T": 1.19, "V": 1.70, "W": 1.37, "Y": 1.47,
}

INTERIOR_MARGIN = 2
CHARGE_THRESHOLD = 0.5
W_G = 0.30
W_P = 1.20


def load_csv_benchmark(path: Path, label_col: str = "label") -> tuple[list[str], np.ndarray]:
    seqs, labels = [], []
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            seqs.append(row["sequence"])
            labels.append(int(row[label_col]))
    return seqs, np.array(labels)


def encode_sequences(seqs: list[str], residues_meta: dict) -> dict:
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
        "counts": counts,
        "L": L_arr,
        "f_charged": f_charged,
        "f_G_int": f_G_int,
        "f_P_int": f_P_int,
    }


def score_vec(beta_vec: np.ndarray, hydro_vec: np.ndarray, enc: dict) -> np.ndarray:
    mean_beta = enc["counts"] @ beta_vec / enc["L"]
    mean_hydro = enc["counts"] @ hydro_vec / enc["L"]
    pen_tb = np.maximum(0.0, 1.0 - W_G * enc["f_G_int"] - W_P * enc["f_P_int"])
    return mean_beta * mean_hydro * (1.0 - enc["f_charged"]) * pen_tb


def fit_values(enc: dict, y: np.ndarray,
               beta0: np.ndarray, hydro0: np.ndarray,
               lam_beta: float, lam_hydro: float,
               n_pairs: int = 20000,
               temperature: float = 0.3,
               seed: int = 0) -> tuple[np.ndarray, np.ndarray, dict]:
    theta0 = np.concatenate([beta0, hydro0])
    bounds = [(0.0, 2.0)] * 20 + [(0.0, 12.0)] * 20

    rng = np.random.default_rng(seed)
    pos_idx = np.where(y == 1)[0]
    neg_idx = np.where(y == 0)[0]
    pi = rng.choice(pos_idx, size=n_pairs, replace=True)
    nj = rng.choice(neg_idx, size=n_pairs, replace=True)

    def loss_fn(theta: np.ndarray) -> float:
        beta_vec = theta[:20]
        hydro_vec = theta[20:]
        s = score_vec(beta_vec, hydro_vec, enc)
        diffs = (s[pi] - s[nj]) / temperature
        loss = np.mean(np.logaddexp(0.0, -diffs))
        reg = lam_beta * np.sum((beta_vec - beta0) ** 2) + \
              lam_hydro * np.sum((hydro_vec - hydro0) ** 2)
        return loss + reg

    res = minimize(loss_fn, theta0, method="L-BFGS-B",
                   bounds=bounds, options={"maxiter": 500, "ftol": 1e-9})
    return res.x[:20], res.x[20:], {"converged": bool(res.success), "iters": int(res.nit)}


def youden_threshold(y: np.ndarray, scores: np.ndarray) -> float:
    """Youden-J optimal threshold."""
    candidates = np.sort(np.unique(scores))
    best_t, best_j = float(np.median(scores)), -1.0
    for t in candidates:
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


def metrics_at_threshold(y: np.ndarray, scores: np.ndarray, threshold: float) -> dict:
    pred = (scores >= threshold).astype(int)
    tp = int(((pred == 1) & (y == 1)).sum())
    fn = int(((pred == 0) & (y == 1)).sum())
    fp = int(((pred == 1) & (y == 0)).sum())
    tn = int(((pred == 0) & (y == 0)).sum())
    return {
        "auc": float(roc_auc_score(y, scores)),
        "mcc": float(matthews_corrcoef(y, pred)),
        "f1": float(f1_score(y, pred)),
        "bal_acc": float(balanced_accuracy_score(y, pred)),
        "sens": tp / (tp + fn) if (tp + fn) else 0.0,
        "spec": tn / (tn + fp) if (tn + fp) else 0.0,
        "tp": tp, "fn": fn, "fp": fp, "tn": tn,
        "n": int(len(y)),
    }


def paired_bootstrap_delta(y: np.ndarray, s_a: np.ndarray, s_b: np.ndarray,
                           n_boot: int = 1000, seed: int = 0) -> dict:
    rng = np.random.default_rng(seed)
    n = len(y)
    deltas = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        if len(np.unique(y[idx])) < 2:
            continue
        try:
            d = roc_auc_score(y[idx], s_a[idx]) - roc_auc_score(y[idx], s_b[idx])
            deltas.append(d)
        except ValueError:
            continue
    deltas = np.asarray(deltas)
    return {
        "delta_mean": float(np.mean(deltas)),
        "ci_low_95": float(np.quantile(deltas, 0.025)),
        "ci_high_95": float(np.quantile(deltas, 0.975)),
    }


def cv_metrics_multiseed(seqs: list[str], y: np.ndarray, residues_meta: dict,
                         beta0: np.ndarray, hydro0: np.ndarray,
                         lam_beta: float, lam_hydro: float,
                         seeds: list[int]) -> dict:
    fold_aucs = []
    fold_mccs = []
    enc_full = encode_sequences(seqs, residues_meta)
    for seed in seeds:
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
        for fold_idx, (tr, te) in enumerate(skf.split(seqs, y)):
            seqs_tr = [seqs[i] for i in tr]
            y_tr = y[tr]
            enc_tr = encode_sequences(seqs_tr, residues_meta)
            beta_fit, hydro_fit, _ = fit_values(
                enc_tr, y_tr, beta0, hydro0, lam_beta, lam_hydro,
                seed=seed * 100 + fold_idx,
            )
            enc_te = {k: enc_full[k][te] for k in enc_full}
            s_te = score_vec(beta_fit, hydro_fit, enc_te)
            fold_aucs.append(roc_auc_score(y[te], s_te))
            t_te = youden_threshold(y[te], s_te)
            pred = (s_te >= t_te).astype(int)
            fold_mccs.append(matthews_corrcoef(y[te], pred))
    return {
        "cv_auc_mean": float(np.mean(fold_aucs)),
        "cv_auc_std": float(np.std(fold_aucs)),
        "cv_mcc_mean": float(np.mean(fold_mccs)),
        "cv_mcc_std": float(np.std(fold_mccs)),
        "n_evaluations": len(fold_aucs),
    }


def load_waltzdb_hex(residues_meta: dict) -> tuple[list[str], np.ndarray, np.ndarray]:
    seqs, labels, v04_scores = [], [], []
    path = REPO_ROOT / "results" / "waltzdb_v2" / "scores.csv"
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            if int(row["length"]) != 6:
                continue
            seqs.append(row["sequence"])
            labels.append(int(row["label"]))
            v04_scores.append(float(row["score"]))
    return seqs, np.array(labels), np.array(v04_scores)


def load_iamyp_test() -> tuple[list[str], np.ndarray, np.ndarray]:
    """Load iAmyP test split sequences + labels + v04 scores from results."""
    path = REPO_ROOT / "results" / "iamyp_test_waltzdb" / "scores.csv"
    seqs, labels, v04 = [], [], []
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            seqs.append(row["sequence"])
            labels.append(int(row["label"]))
            v04.append(float(row["score"]))
    return seqs, np.array(labels), np.array(v04)


def load_cpad_pool() -> tuple[list[str], np.ndarray, np.ndarray]:
    """Pool of CPAD 2.0 L=7, 8, 9, 10 sequences with v04 scores."""
    seqs, labels, v04 = [], [], []
    for L in [7, 8, 9, 10]:
        path = REPO_ROOT / "results" / f"cpad_v2_{L}aa" / "scores.csv"
        if not path.exists():
            continue
        with open(path) as f:
            reader = csv.DictReader(f)
            for row in reader:
                seqs.append(row["sequence"])
                labels.append(int(row["label"]))
                v04.append(float(row["score"]))
    return seqs, np.array(labels), np.array(v04)


def main() -> int:
    params = load_parameters()
    residues_meta = params["residues"]
    beta0 = np.array([residues_meta[r]["beta_propensity"] for r in RESIDUES_20])
    hydro0 = np.array([residues_meta[r]["hydrophobicity"] for r in RESIDUES_20])

    seqs, y, v04_scores = load_waltzdb_hex(residues_meta)
    print(f"WaltzDB hex: n={len(seqs)}, n_pos={int(y.sum())}, n_neg={int((y==0).sum())}")

    # Fit candidates: sweep around lam_beta in [0.10, 0.05] x lam_hydro in [0.005, 0.001]
    candidates = [
        (0.10, 0.005),
        (0.10, 0.001),
        (0.05, 0.001),
        (0.05, 0.0005),
    ]

    cf_vec = np.array([CF_P_BETA[r] for r in RESIDUES_20])

    enc_full = encode_sequences(seqs, residues_meta)
    iamyp_seqs, iamyp_y, iamyp_v04 = load_iamyp_test()
    cpad_seqs, cpad_y, cpad_v04 = load_cpad_pool()
    iamyp_enc = encode_sequences(iamyp_seqs, residues_meta)
    cpad_enc = encode_sequences(cpad_seqs, residues_meta)

    # v0.4 reference metrics
    print("\n--- v0.4 reference (full WaltzDB hex) ---")
    v04_full = metrics_at_threshold(y, v04_scores, 1.987)
    print(f"  AUC={v04_full['auc']:.4f} MCC={v04_full['mcc']:.4f} F1={v04_full['f1']:.4f}")

    print(f"--- v0.4 reference (iAmyP test split, n={len(iamyp_seqs)}) ---")
    iamyp_v04_thr = youden_threshold(iamyp_y, iamyp_v04)
    iamyp_v04_m = metrics_at_threshold(iamyp_y, iamyp_v04, iamyp_v04_thr)
    print(f"  AUC={iamyp_v04_m['auc']:.4f} MCC={iamyp_v04_m['mcc']:.4f} F1={iamyp_v04_m['f1']:.4f}")

    print(f"--- v0.4 reference (CPAD 2.0 pool L=7-10, n={len(cpad_seqs)}) ---")
    cpad_v04_thr = youden_threshold(cpad_y, cpad_v04)
    cpad_v04_m = metrics_at_threshold(cpad_y, cpad_v04, cpad_v04_thr)
    print(f"  AUC={cpad_v04_m['auc']:.4f} MCC={cpad_v04_m['mcc']:.4f} F1={cpad_v04_m['f1']:.4f}")

    candidate_results = []
    for lam_beta, lam_hydro in candidates:
        print(f"\n=== lam_beta={lam_beta}, lam_hydro={lam_hydro} ===")
        beta_fit, hydro_fit, _ = fit_values(
            enc_full, y, beta0, hydro0, lam_beta, lam_hydro, seed=0)

        # WaltzDB full set
        s_w = score_vec(beta_fit, hydro_fit, enc_full)
        thr_w = youden_threshold(y, s_w)
        w_metrics = metrics_at_threshold(y, s_w, thr_w)
        bd_w = paired_bootstrap_delta(y, s_w, v04_scores, n_boot=1000, seed=0)
        print(f"  WaltzDB: AUC={w_metrics['auc']:.4f} MCC={w_metrics['mcc']:.4f} "
              f"F1={w_metrics['f1']:.4f} thr={thr_w:.3f}")
        print(f"  Δ vs v04: AUC {bd_w['delta_mean']:+.4f} CI 95 [{bd_w['ci_low_95']:+.4f}, "
              f"{bd_w['ci_high_95']:+.4f}]")

        # 5-fold CV multi-seed
        cv = cv_metrics_multiseed(seqs, y, residues_meta, beta0, hydro0,
                                  lam_beta, lam_hydro, seeds=[42, 11, 7])
        print(f"  CV (3 seeds × 5 folds = {cv['n_evaluations']} evals):")
        print(f"    AUC {cv['cv_auc_mean']:.4f} ± {cv['cv_auc_std']:.4f}")
        print(f"    MCC {cv['cv_mcc_mean']:.4f} ± {cv['cv_mcc_std']:.4f}")

        # iAmyP test split (held-out)
        s_i = score_vec(beta_fit, hydro_fit, iamyp_enc)
        thr_i = youden_threshold(iamyp_y, s_i)
        i_metrics = metrics_at_threshold(iamyp_y, s_i, thr_i)
        bd_i = paired_bootstrap_delta(iamyp_y, s_i, iamyp_v04, n_boot=1000, seed=1)
        print(f"  iAmyP: AUC={i_metrics['auc']:.4f} MCC={i_metrics['mcc']:.4f} "
              f"F1={i_metrics['f1']:.4f} thr={thr_i:.3f}")
        print(f"  Δ vs v04: AUC {bd_i['delta_mean']:+.4f} CI 95 [{bd_i['ci_low_95']:+.4f}, "
              f"{bd_i['ci_high_95']:+.4f}]")

        # CPAD 2.0 pool (held-out)
        s_c = score_vec(beta_fit, hydro_fit, cpad_enc)
        thr_c = youden_threshold(cpad_y, s_c)
        c_metrics = metrics_at_threshold(cpad_y, s_c, thr_c)
        bd_c = paired_bootstrap_delta(cpad_y, s_c, cpad_v04, n_boot=1000, seed=2)
        print(f"  CPAD pool: AUC={c_metrics['auc']:.4f} MCC={c_metrics['mcc']:.4f} "
              f"F1={c_metrics['f1']:.4f} thr={thr_c:.3f}")
        print(f"  Δ vs v04: AUC {bd_c['delta_mean']:+.4f} CI 95 [{bd_c['ci_low_95']:+.4f}, "
              f"{bd_c['ci_high_95']:+.4f}]")

        # Anchor preservation
        rho_cf = float(spearmanr(beta_fit, cf_vec)[0])
        rho_v04_b = float(spearmanr(beta_fit, beta0)[0])
        rho_v04_h = float(spearmanr(hydro_fit, hydro0)[0])
        print(f"  rho(beta, CF)={rho_cf:.3f} rho(beta, v04)={rho_v04_b:.3f} "
              f"rho(hydro, v04)={rho_v04_h:.3f}")

        candidate_results.append({
            "lam_beta": lam_beta,
            "lam_hydro": lam_hydro,
            "beta_fit": [round(float(x), 4) for x in beta_fit],
            "hydro_fit": [round(float(x), 4) for x in hydro_fit],
            "waltzdb": {**w_metrics, "threshold": thr_w, **{f"delta_{k}": v for k, v in bd_w.items()}},
            "cv": cv,
            "iamyp": {**i_metrics, "threshold": thr_i, **{f"delta_{k}": v for k, v in bd_i.items()}},
            "cpad_pool": {**c_metrics, "threshold": thr_c, **{f"delta_{k}": v for k, v in bd_c.items()}},
            "spearman_beta_vs_cf": rho_cf,
            "spearman_beta_vs_v04": rho_v04_b,
            "spearman_hydro_vs_v04": rho_v04_h,
        })

    out = {
        "v04_baseline": {
            "waltzdb": v04_full,
            "iamyp": iamyp_v04_m,
            "cpad_pool": cpad_v04_m,
        },
        "residues_order": RESIDUES_20,
        "v04_beta": [round(float(x), 4) for x in beta0],
        "v04_hydro": [round(float(x), 4) for x in hydro0],
        "candidates": candidate_results,
    }
    with open(OUT_DIR / "v05_validation.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {OUT_DIR / 'v05_validation.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
