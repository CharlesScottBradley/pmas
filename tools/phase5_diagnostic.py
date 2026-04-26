"""
PMAS Phase 5 (v0.5 push) — diagnostic on residual signal beyond v0.4.

Tests candidate features for fifth-term inclusion or value re-fit
direction. For each candidate it computes:

  (a) Standalone AUC of the feature vs label on WaltzDB 2.0 hex.
  (b) Marginal AUC lift over v0.4 score when stacked as a logistic
      combination (does it add discriminative info beyond v0.4?).
  (c) FN/FP rescue counts at the v0.4 hex threshold using a simple
      additive shift.

Also fits two ceiling probes:
  - Free 20-d residue-count linear logistic (cross-validated).
  - Free (beta, hydro) joint product fit (warm-start from v0.4 values).

Outputs:
  results/phase5/diagnostic.json
  results/phase5/PHASE5_DIAGNOSTIC.md
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tools.score_engine import load_parameters

OUT_DIR = REPO_ROOT / "results" / "phase5"
OUT_DIR.mkdir(parents=True, exist_ok=True)

RESIDUES_20 = "ACDEFGHIKLMNPQRSTVWY"
RESIDUE_IDX = {r: i for i, r in enumerate(RESIDUES_20)}
AROMATIC = set("FYW")
ALIPHATIC = set("VILA")
POLAR_NQ = set("NQ")
POSITIVE_CHARGE = set("KR")
NEGATIVE_CHARGE = set("DE")
HEX_THRESHOLD_V04 = 1.987


def load_waltzdb_scores() -> tuple[list[str], np.ndarray, np.ndarray]:
    path = REPO_ROOT / "results" / "waltzdb_v2" / "scores.csv"
    seqs: list[str] = []
    labels: list[int] = []
    scores: list[float] = []
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            if int(row["length"]) != 6:
                continue
            seqs.append(row["sequence"])
            labels.append(int(row["label"]))
            scores.append(float(row["score"]))
    return seqs, np.array(labels), np.array(scores)


# ---- candidate features ----

def feat_aromatic_count(seq: str) -> float:
    return sum(1 for r in seq if r in AROMATIC) / len(seq)


def feat_aromatic_max_run(seq: str) -> float:
    best = run = 0
    for r in seq:
        run = run + 1 if r in AROMATIC else 0
        best = max(best, run)
    return float(best)


def feat_aromatic_adjacency(seq: str) -> float:
    """Count of i,i+1 AND i,i+2 aromatic pairs, normalized."""
    L = len(seq)
    if L < 2:
        return 0.0
    pairs = 0
    for i in range(L - 1):
        if seq[i] in AROMATIC and seq[i + 1] in AROMATIC:
            pairs += 1
    for i in range(L - 2):
        if seq[i] in AROMATIC and seq[i + 2] in AROMATIC:
            pairs += 0.5
    return pairs / max(1, L - 1)


def feat_register_period2(seq: str, residues: dict) -> float:
    """Hydro periodicity at lag 2: |mean(hydro at even) - mean(hydro at odd)|.
    High = strong i,i+2 pattern (cross-beta register lock signal)."""
    L = len(seq)
    even = [residues[seq[i]]["hydrophobicity"] for i in range(0, L, 2)]
    odd = [residues[seq[i]]["hydrophobicity"] for i in range(1, L, 2)]
    if not even or not odd:
        return 0.0
    return abs(float(np.mean(even)) - float(np.mean(odd)))


def feat_hydro_variance(seq: str, residues: dict) -> float:
    h = [residues[r]["hydrophobicity"] for r in seq]
    return float(np.var(h))


def feat_hydro_max_window2(seq: str, residues: dict) -> float:
    """Max sum of hydro over any consecutive 2-residue window.
    Captures local hydrophobic bursts that bulk mean smooths over."""
    L = len(seq)
    if L < 2:
        return 0.0
    return max(residues[seq[i]]["hydrophobicity"] + residues[seq[i + 1]]["hydrophobicity"]
               for i in range(L - 1))


def feat_hydro_max_window3(seq: str, residues: dict) -> float:
    L = len(seq)
    if L < 3:
        return 0.0
    return max(sum(residues[seq[i + k]]["hydrophobicity"] for k in range(3))
               for i in range(L - 2))


def feat_charge_pair_count(seq: str) -> float:
    """Adjacent or i,i+2 oppositely-charged pairs. Pairing neutralizes
    the (1-f_charged) penalty, so this should reduce FN on charged amyloids."""
    L = len(seq)
    pairs = 0.0
    for i in range(L - 1):
        if (seq[i] in POSITIVE_CHARGE and seq[i + 1] in NEGATIVE_CHARGE) or \
           (seq[i] in NEGATIVE_CHARGE and seq[i + 1] in POSITIVE_CHARGE):
            pairs += 1
    for i in range(L - 2):
        if (seq[i] in POSITIVE_CHARGE and seq[i + 2] in NEGATIVE_CHARGE) or \
           (seq[i] in NEGATIVE_CHARGE and seq[i + 2] in POSITIVE_CHARGE):
            pairs += 0.5
    return pairs


def feat_NQ_count(seq: str) -> float:
    return sum(1 for r in seq if r in POLAR_NQ) / len(seq)


def feat_NQ_run(seq: str) -> float:
    best = run = 0
    for r in seq:
        run = run + 1 if r in POLAR_NQ else 0
        best = max(best, run)
    return float(best)


def feat_aliphatic_run(seq: str) -> float:
    best = run = 0
    for r in seq:
        run = run + 1 if r in ALIPHATIC else 0
        best = max(best, run)
    return float(best)


def feat_top_residue_score(seq: str, residues: dict) -> float:
    """Max single-residue beta * hydro across positions.
    Captures the existence of a strong amyloidogenic anchor."""
    return max(residues[r]["beta_propensity"] * residues[r]["hydrophobicity"] for r in seq)


def feat_aromatic_aliphatic_mix(seq: str) -> float:
    """Co-presence: 1 if at least one aromatic AND at least one aliphatic."""
    has_a = any(r in AROMATIC for r in seq)
    has_l = any(r in ALIPHATIC for r in seq)
    return 1.0 if (has_a and has_l) else 0.0


# ---- residue-count linear ceiling ----

def residue_count_matrix(seqs: list[str]) -> np.ndarray:
    X = np.zeros((len(seqs), 20))
    for i, s in enumerate(seqs):
        for r in s:
            X[i, RESIDUE_IDX[r]] += 1.0
    # Normalize to fractions to be length-invariant.
    row_sum = X.sum(axis=1, keepdims=True)
    row_sum[row_sum == 0] = 1.0
    X /= row_sum
    return X


def cv_logistic_auc(X: np.ndarray, y: np.ndarray, C: float = 1.0,
                    n_splits: int = 5, seed: int = 42) -> tuple[float, float]:
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    aucs = []
    for tr, te in skf.split(X, y):
        clf = LogisticRegression(C=C, max_iter=5000, solver="lbfgs")
        clf.fit(X[tr], y[tr])
        p = clf.predict_proba(X[te])[:, 1]
        aucs.append(roc_auc_score(y[te], p))
    return float(np.mean(aucs)), float(np.std(aucs))


# ---- main ----

def main() -> int:
    print("Loading WaltzDB 2.0 hex scores ...")
    seqs, y, v04 = load_waltzdb_scores()
    n = len(seqs)
    print(f"n={n}, n_pos={int(y.sum())}, n_neg={int(n - y.sum())}")

    params = load_parameters()
    residues = params["residues"]

    feature_specs = [
        ("aromatic_count", lambda s: feat_aromatic_count(s)),
        ("aromatic_max_run", lambda s: feat_aromatic_max_run(s)),
        ("aromatic_adjacency", lambda s: feat_aromatic_adjacency(s)),
        ("register_period2", lambda s: feat_register_period2(s, residues)),
        ("hydro_variance", lambda s: feat_hydro_variance(s, residues)),
        ("hydro_max_w2", lambda s: feat_hydro_max_window2(s, residues)),
        ("hydro_max_w3", lambda s: feat_hydro_max_window3(s, residues)),
        ("charge_pair_count", lambda s: feat_charge_pair_count(s)),
        ("NQ_count", lambda s: feat_NQ_count(s)),
        ("NQ_run", lambda s: feat_NQ_run(s)),
        ("aliphatic_run", lambda s: feat_aliphatic_run(s)),
        ("top_residue_score", lambda s: feat_top_residue_score(s, residues)),
        ("aromatic_aliphatic_mix", lambda s: feat_aromatic_aliphatic_mix(s)),
    ]

    feat_results = []
    for name, fn in feature_specs:
        f = np.array([fn(s) for s in seqs])
        # standalone AUC (handle direction)
        try:
            auc_pos = roc_auc_score(y, f)
            standalone = max(auc_pos, 1.0 - auc_pos)
            direction = "+" if auc_pos >= 0.5 else "-"
        except ValueError:
            standalone = float("nan")
            direction = "?"

        # marginal AUC lift via logistic combination of [v04, f]
        X2 = np.column_stack([v04, f])
        cv_auc, cv_std = cv_logistic_auc(X2, y)

        # baseline: v04 alone via logistic
        cv_auc_base, _ = cv_logistic_auc(v04.reshape(-1, 1), y)
        marginal_lift = cv_auc - cv_auc_base

        # FN/FP rescue counts under additive shift +0.05*sigma(f)*sign
        fn_mask = (y == 1) & (v04 < HEX_THRESHOLD_V04)
        fp_mask = (y == 0) & (v04 >= HEX_THRESHOLD_V04)
        # Top quartile of feature among FNs (vs all population)
        if fn_mask.sum() > 0:
            fn_feat_top_q = float(np.quantile(f[fn_mask], 0.75))
            fn_pop_top_q = float(np.quantile(f, 0.75))
        else:
            fn_feat_top_q = 0.0
            fn_pop_top_q = 0.0

        feat_results.append({
            "name": name,
            "standalone_auc": round(standalone, 4),
            "direction": direction,
            "cv_auc_v04_plus_feat": round(cv_auc, 4),
            "cv_std": round(cv_std, 4),
            "marginal_lift_vs_v04_logit": round(marginal_lift, 4),
            "fn_feat_q75": round(fn_feat_top_q, 4),
            "pop_feat_q75": round(fn_pop_top_q, 4),
        })

    feat_results.sort(key=lambda d: d["marginal_lift_vs_v04_logit"], reverse=True)
    print("\nFeature ranking by marginal AUC lift over v0.4 (5-fold CV):")
    print(f"{'feature':<24} {'stand':<7} {'dir':<3} {'cv':<7} {'lift':<8}")
    for r in feat_results:
        print(f"{r['name']:<24} {r['standalone_auc']:<7} {r['direction']:<3} "
              f"{r['cv_auc_v04_plus_feat']:<7} {r['marginal_lift_vs_v04_logit']:<+8.4f}")

    # Residue-count linear ceiling
    print("\nResidue-count linear ceiling probe ...")
    X_count = residue_count_matrix(seqs)
    res_auc, res_std = cv_logistic_auc(X_count, y, C=1.0)
    res_auc_strong, _ = cv_logistic_auc(X_count, y, C=10.0)
    res_auc_weak, _ = cv_logistic_auc(X_count, y, C=0.1)
    print(f"5-fold CV AUC, residue-count logistic:")
    print(f"  C=10.0: {res_auc_strong:.4f}")
    print(f"  C=1.0 : {res_auc:.4f} (std {res_std:.4f})")
    print(f"  C=0.1 : {res_auc_weak:.4f}")

    # v04 baseline reference
    v04_auc = roc_auc_score(y, v04)
    print(f"\nv0.4 raw AUC on full set: {v04_auc:.4f}")

    out = {
        "n": int(n),
        "n_positive": int(y.sum()),
        "n_negative": int(n - y.sum()),
        "v04_auc_full": round(float(v04_auc), 4),
        "feature_ranking": feat_results,
        "residue_count_ceiling": {
            "C=10.0": round(res_auc_strong, 4),
            "C=1.0": round(res_auc, 4),
            "C=0.1": round(res_auc_weak, 4),
        },
    }
    out_path = OUT_DIR / "diagnostic.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
