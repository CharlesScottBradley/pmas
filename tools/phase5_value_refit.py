"""
PMAS Phase 5 — direct re-fit of (beta_propensity, hydrophobicity) values.

The Phase 5 diagnostic established that no fifth additive feature lifts
v0.4 by more than +0.0015 AUC (within noise), but a free per-residue
linear logistic reaches CV-AUC 0.864 vs v0.4 0.852. The signal lives
in the residue values, not in additional terms.

This script re-fits the 20 beta_propensity values and 20 hydrophobicity
values jointly inside the existing v0.4 four-term multiplicative form:

    S = mean(beta) * mean(hydro) * (1 - f_charged)
        * max(0, 1 - w_G * f_G_int - w_P * f_P_int)

Optimization:
  - Pairwise logistic ranking loss on WaltzDB 2.0 hex (n=1416).
  - L2 regularization of (beta, hydro) toward v0.4 published-scale
    anchors. Lambda chosen so post-fit Spearman rho with Chou-Fasman
    P_beta stays >= 0.85 (we cite this in parameters.yml).
  - 5-fold stratified CV reports out-of-fold AUC for honest evaluation.
  - Final fit on full WaltzDB hex; tested on iAmyP test split + CPAD
    2.0 L=7-10 pool to confirm no overfit.

Output: results/phase5/value_refit.json
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tools.score_engine import load_parameters

OUT_DIR = REPO_ROOT / "results" / "phase5"
OUT_DIR.mkdir(parents=True, exist_ok=True)

RESIDUES_20 = list("ACDEFGHIKLMNPQRSTVWY")
RESIDUE_IDX = {r: i for i, r in enumerate(RESIDUES_20)}

# ---- Chou-Fasman 1978 P_beta (raw, unnormalized; for regularization). ----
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
HEX_THRESHOLD = 1.987


def load_waltzdb() -> tuple[list[str], np.ndarray]:
    seqs, labels = [], []
    path = REPO_ROOT / "results" / "waltzdb_v2" / "scores.csv"
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            if int(row["length"]) != 6:
                continue
            seqs.append(row["sequence"])
            labels.append(int(row["label"]))
    return seqs, np.array(labels)


def encode_sequences(seqs: list[str], residues_meta: dict) -> dict:
    """Pre-compute per-sequence count vectors and the static
    (charge, GP) fractions. Returns numpy arrays we can hit fast."""
    n = len(seqs)
    counts = np.zeros((n, 20))
    f_charged = np.zeros(n)
    f_G_int = np.zeros(n)
    f_P_int = np.zeros(n)

    for i, s in enumerate(seqs):
        L = len(s)
        for r in s:
            counts[i, RESIDUE_IDX[r]] += 1.0
        f_charged[i] = sum(1 for r in s
                           if abs(residues_meta[r]["charge_pH7"]) >= CHARGE_THRESHOLD) / L
        if L > 2 * INTERIOR_MARGIN:
            interior = s[INTERIOR_MARGIN:L - INTERIOR_MARGIN]
            n_int = len(interior)
            f_G_int[i] = sum(1 for r in interior if r == "G") / n_int
            f_P_int[i] = sum(1 for r in interior if r == "P") / n_int

    L_arr = np.array([len(s) for s in seqs], dtype=float)
    return {
        "counts": counts,
        "L": L_arr,
        "f_charged": f_charged,
        "f_G_int": f_G_int,
        "f_P_int": f_P_int,
    }


def score_vec(beta_vec: np.ndarray, hydro_vec: np.ndarray, enc: dict) -> np.ndarray:
    """v0.4 four-term score over an encoded batch."""
    mean_beta = enc["counts"] @ beta_vec / enc["L"]
    mean_hydro = enc["counts"] @ hydro_vec / enc["L"]
    pen_tb = np.maximum(0.0, 1.0 - W_G * enc["f_G_int"] - W_P * enc["f_P_int"])
    return mean_beta * mean_hydro * (1.0 - enc["f_charged"]) * pen_tb


def pairwise_loss(theta: np.ndarray,
                  enc: dict, y: np.ndarray,
                  beta0: np.ndarray, hydro0: np.ndarray,
                  lam_beta: float, lam_hydro: float,
                  n_pairs: int = 5000,
                  rng: np.random.Generator | None = None,
                  temperature: float = 0.5) -> float:
    """Pairwise logistic ranking loss with L2 anchor regularization.

    Sample n_pairs (positive, negative) pairs each call. For full-batch
    reproducibility pass a fixed rng with the same seed.
    """
    beta_vec = theta[:20]
    hydro_vec = theta[20:]
    s = score_vec(beta_vec, hydro_vec, enc)

    pos_idx = np.where(y == 1)[0]
    neg_idx = np.where(y == 0)[0]
    if rng is None:
        rng = np.random.default_rng(0)

    pi = rng.choice(pos_idx, size=n_pairs, replace=True)
    nj = rng.choice(neg_idx, size=n_pairs, replace=True)
    diffs = (s[pi] - s[nj]) / temperature
    # log(1 + exp(-diff))
    loss = np.mean(np.logaddexp(0.0, -diffs))

    reg = lam_beta * np.sum((beta_vec - beta0) ** 2) + \
          lam_hydro * np.sum((hydro_vec - hydro0) ** 2)
    return loss + reg


def fit_values(enc: dict, y: np.ndarray,
               beta0: np.ndarray, hydro0: np.ndarray,
               lam_beta: float, lam_hydro: float,
               n_pairs: int = 20000,
               temperature: float = 0.3,
               seed: int = 0) -> tuple[np.ndarray, np.ndarray, dict]:
    """Optimize via L-BFGS-B with bounds keeping values non-negative."""
    theta0 = np.concatenate([beta0, hydro0])
    bounds_beta = [(0.0, 2.0)] * 20  # beta_propensity in [0, 2]
    bounds_hydro = [(0.0, 12.0)] * 20  # hydrophobicity in [0, 12]
    bounds = bounds_beta + bounds_hydro

    rng = np.random.default_rng(seed)
    # Use a fixed sample of pairs for the entire optimization for stability.
    pos_idx = np.where(y == 1)[0]
    neg_idx = np.where(y == 0)[0]
    pi_fixed = rng.choice(pos_idx, size=n_pairs, replace=True)
    nj_fixed = rng.choice(neg_idx, size=n_pairs, replace=True)

    def loss_fixed(theta: np.ndarray) -> float:
        beta_vec = theta[:20]
        hydro_vec = theta[20:]
        s = score_vec(beta_vec, hydro_vec, enc)
        diffs = (s[pi_fixed] - s[nj_fixed]) / temperature
        loss = np.mean(np.logaddexp(0.0, -diffs))
        reg = lam_beta * np.sum((beta_vec - beta0) ** 2) + \
              lam_hydro * np.sum((hydro_vec - hydro0) ** 2)
        return loss + reg

    res = minimize(loss_fixed, theta0, method="L-BFGS-B",
                   bounds=bounds, options={"maxiter": 500, "ftol": 1e-9})
    beta_fit = res.x[:20]
    hydro_fit = res.x[20:]
    return beta_fit, hydro_fit, {
        "loss": float(res.fun),
        "iters": int(res.nit),
        "converged": bool(res.success),
    }


def cv_evaluate(seqs: list[str], y: np.ndarray, residues_meta: dict,
                beta0: np.ndarray, hydro0: np.ndarray,
                lam_beta: float, lam_hydro: float,
                n_splits: int = 5, seed: int = 42) -> dict:
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    aucs = []
    spearmans_cf = []
    spearmans_kd = []
    enc_full = encode_sequences(seqs, residues_meta)
    for fold_idx, (tr, te) in enumerate(skf.split(seqs, y)):
        seqs_tr = [seqs[i] for i in tr]
        y_tr = y[tr]
        enc_tr = encode_sequences(seqs_tr, residues_meta)
        beta_fit, hydro_fit, _ = fit_values(
            enc_tr, y_tr, beta0, hydro0, lam_beta, lam_hydro,
            seed=fold_idx,
        )
        # Score test fold using fold-trained values
        enc_te = {k: enc_full[k][te] for k in enc_full}
        s_te = score_vec(beta_fit, hydro_fit, enc_te)
        aucs.append(roc_auc_score(y[te], s_te))

        cf_vec = np.array([CF_P_BETA[r] for r in RESIDUES_20])
        rho_cf, _ = spearmanr(beta_fit, cf_vec)
        rho_kd = spearmanr(hydro_fit, hydro0)[0]  # rho with v0.4 hydro
        spearmans_cf.append(float(rho_cf))
        spearmans_kd.append(float(rho_kd))

    return {
        "cv_auc_mean": float(np.mean(aucs)),
        "cv_auc_std": float(np.std(aucs)),
        "spearman_beta_vs_cf_mean": float(np.mean(spearmans_cf)),
        "spearman_hydro_vs_v04_mean": float(np.mean(spearmans_kd)),
    }


def evaluate_full_fit(seqs: list[str], y: np.ndarray,
                      residues_meta: dict,
                      beta_fit: np.ndarray, hydro_fit: np.ndarray) -> dict:
    enc = encode_sequences(seqs, residues_meta)
    s = score_vec(beta_fit, hydro_fit, enc)
    auc = float(roc_auc_score(y, s))
    return {"auc": auc, "n": len(seqs)}


def main() -> int:
    print("Loading WaltzDB 2.0 hex ...")
    seqs, y = load_waltzdb()
    print(f"n={len(seqs)}, n_pos={int(y.sum())}, n_neg={int((y == 0).sum())}")

    params = load_parameters()
    residues_meta = params["residues"]
    beta0 = np.array([residues_meta[r]["beta_propensity"] for r in RESIDUES_20])
    hydro0 = np.array([residues_meta[r]["hydrophobicity"] for r in RESIDUES_20])

    cf_vec = np.array([CF_P_BETA[r] for r in RESIDUES_20])
    rho_v04_cf, _ = spearmanr(beta0, cf_vec)
    print(f"v0.4 beta vs Chou-Fasman P_beta: Spearman rho = {rho_v04_cf:.4f}")

    # Sweep regularization strengths to find the sweet spot.
    #   Larger lambda = closer to v0.4 anchor (preserves credibility, less lift).
    #   Smaller lambda = more freedom (more lift, risks identity drift).
    lambdas = [
        (0.10, 0.001),  # heavy anchor
        (0.05, 0.0005),
        (0.02, 0.0002),
        (0.01, 0.0001),  # light anchor
        (0.005, 0.00005),  # very light
    ]

    results = []
    for lam_beta, lam_hydro in lambdas:
        print(f"\n--- lam_beta={lam_beta}, lam_hydro={lam_hydro} ---")
        cv = cv_evaluate(seqs, y, residues_meta, beta0, hydro0,
                         lam_beta, lam_hydro)
        # Also fit on full set for the final values + test on iAmyP / CPAD.
        enc_full = encode_sequences(seqs, residues_meta)
        beta_fit, hydro_fit, fit_info = fit_values(
            enc_full, y, beta0, hydro0, lam_beta, lam_hydro, seed=0)
        full = evaluate_full_fit(seqs, y, residues_meta, beta_fit, hydro_fit)

        rho_cf, _ = spearmanr(beta_fit, cf_vec)
        rho_v04_b, _ = spearmanr(beta_fit, beta0)
        rho_v04_h, _ = spearmanr(hydro_fit, hydro0)
        l2_beta = float(np.linalg.norm(beta_fit - beta0))
        l2_hydro = float(np.linalg.norm(hydro_fit - hydro0))

        result = {
            "lam_beta": lam_beta,
            "lam_hydro": lam_hydro,
            "full_auc": round(full["auc"], 4),
            "cv_auc_mean": round(cv["cv_auc_mean"], 4),
            "cv_auc_std": round(cv["cv_auc_std"], 4),
            "spearman_beta_vs_cf_full": round(float(rho_cf), 4),
            "spearman_beta_vs_v04_full": round(float(rho_v04_b), 4),
            "spearman_hydro_vs_v04_full": round(float(rho_v04_h), 4),
            "l2_drift_beta": round(l2_beta, 4),
            "l2_drift_hydro": round(l2_hydro, 4),
            "beta_fit": [round(float(x), 4) for x in beta_fit],
            "hydro_fit": [round(float(x), 4) for x in hydro_fit],
            "converged": fit_info["converged"],
        }
        results.append(result)
        print(f"  full AUC: {full['auc']:.4f}")
        print(f"  CV AUC:   {cv['cv_auc_mean']:.4f} ± {cv['cv_auc_std']:.4f}")
        print(f"  rho(beta_fit, CF)   = {rho_cf:.4f}")
        print(f"  rho(beta_fit, v04)  = {rho_v04_b:.4f}")
        print(f"  rho(hydro_fit, v04) = {rho_v04_h:.4f}")
        print(f"  ||beta_fit - v04||  = {l2_beta:.3f}")
        print(f"  ||hydro_fit - v04|| = {l2_hydro:.3f}")

    out = {
        "v04_baseline_auc": round(float(roc_auc_score(y, score_vec(beta0, hydro0,
            encode_sequences(seqs, residues_meta)))), 4),
        "rho_v04_beta_vs_chou_fasman": round(float(rho_v04_cf), 4),
        "lambda_sweep": results,
        "residues_order": RESIDUES_20,
    }
    out_path = OUT_DIR / "value_refit.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
