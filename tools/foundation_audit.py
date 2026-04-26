"""
PMAS Foundation Audit (Phase 1.5)

Runs ten diagnostics against scores.csv from Phase 1, plus a
score-function-form trial harness, to determine whether each Phase 1
honest finding is calibration-fixable, form-fixable, parameter-fixable,
or a real applicability boundary. Outputs JSON results plus the input
material for FOUNDATION_AUDIT.md.

The script does NOT modify parameters.yml. It produces evidence; the
audit doc decides what makes the v0.2 cut.
"""

from __future__ import annotations

import csv
import json
import math
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import yaml
from sklearn.metrics import (
    roc_auc_score, matthews_corrcoef, f1_score, balanced_accuracy_score,
    confusion_matrix, accuracy_score, precision_score, recall_score, roc_curve,
)
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold

REPO_ROOT = Path(__file__).resolve().parent.parent
SCORES_CSV = REPO_ROOT / "results" / "waltzdb_v2" / "scores.csv"
PARAMS_YAML = REPO_ROOT / "release" / "parameters.yml"
OUT_DIR = REPO_ROOT / "results" / "foundation_audit"
OUT_DIR.mkdir(parents=True, exist_ok=True)

VALID_RESIDUES = set("ACDEFGHIKLMNPQRSTVWY")


def load_scores() -> list[dict]:
    rows = []
    with open(SCORES_CSV) as f:
        reader = csv.DictReader(f)
        for row in reader:
            for k in ("length", "label"):
                row[k] = int(row[k])
            for k in ("score", "mean_beta_propensity", "mean_hydrophobicity",
                      "fraction_charged", "fraction_interior_turn_breaker"):
                row[k] = float(row[k])
            rows.append(row)
    return rows


def load_params() -> dict:
    with open(PARAMS_YAML) as f:
        return yaml.safe_load(f)


def youdens_j_threshold(y_true: np.ndarray, y_score: np.ndarray) -> tuple[float, float]:
    """Return (optimal_threshold, J_at_optimum) using Youden's J = sens + spec - 1."""
    fpr, tpr, thr = roc_curve(y_true, y_score)
    j = tpr - fpr
    idx = int(np.argmax(j))
    return float(thr[idx]), float(j[idx])


def metrics_at(y_true: np.ndarray, y_score: np.ndarray, thr: float) -> dict:
    y_pred = (y_score >= thr).astype(int)
    tn, fp, fn, tp = confusion_matrix(y_true, y_pred, labels=[0, 1]).ravel()
    return {
        "threshold": float(thr),
        "auc": float(roc_auc_score(y_true, y_score)),
        "mcc": float(matthews_corrcoef(y_true, y_pred)),
        "f1": float(f1_score(y_true, y_pred, zero_division=0)),
        "accuracy": float(accuracy_score(y_true, y_pred)),
        "balanced_accuracy": float(balanced_accuracy_score(y_true, y_pred)),
        "sensitivity": float(recall_score(y_true, y_pred, zero_division=0)),
        "specificity": float(tn / (tn + fp)) if (tn + fp) > 0 else 0.0,
        "precision": float(precision_score(y_true, y_pred, zero_division=0)),
        "tp": int(tp), "fp": int(fp), "tn": int(tn), "fn": int(fn),
    }


# =========================================================================
# AUDIT 1: Component contribution
# =========================================================================
def audit_component_contribution(rows: list[dict]) -> dict:
    """For each multiplicative term, report its solo AUC and the AUC of
    the score with that term ablated (set to its inert value)."""
    y = np.array([r["label"] for r in rows])
    components = {
        "mean_beta_propensity": np.array([r["mean_beta_propensity"] for r in rows]),
        "mean_hydrophobicity": np.array([r["mean_hydrophobicity"] for r in rows]),
        "fraction_charged": np.array([r["fraction_charged"] for r in rows]),
        "fraction_interior_turn_breaker": np.array([r["fraction_interior_turn_breaker"] for r in rows]),
    }
    score_full = np.array([r["score"] for r in rows])

    # Solo AUC of each component (note: charge/tb want negation since higher = less amyloid)
    solo = {
        "mean_beta_propensity": float(roc_auc_score(y, components["mean_beta_propensity"])),
        "mean_hydrophobicity": float(roc_auc_score(y, components["mean_hydrophobicity"])),
        "fraction_charged_inverted": float(roc_auc_score(y, -components["fraction_charged"])),
        "fraction_interior_turn_breaker_inverted": float(roc_auc_score(y, -components["fraction_interior_turn_breaker"])),
    }

    # Drop-one ablation: rebuild score without each multiplicative term
    full = (
        components["mean_beta_propensity"]
        * components["mean_hydrophobicity"]
        * (1.0 - components["fraction_charged"])
        * (1.0 - components["fraction_interior_turn_breaker"])
    )
    auc_full = float(roc_auc_score(y, full))

    no_beta = (
        components["mean_hydrophobicity"]
        * (1.0 - components["fraction_charged"])
        * (1.0 - components["fraction_interior_turn_breaker"])
    )
    no_hydro = (
        components["mean_beta_propensity"]
        * (1.0 - components["fraction_charged"])
        * (1.0 - components["fraction_interior_turn_breaker"])
    )
    no_charge = (
        components["mean_beta_propensity"]
        * components["mean_hydrophobicity"]
        * (1.0 - components["fraction_interior_turn_breaker"])
    )
    no_tb = (
        components["mean_beta_propensity"]
        * components["mean_hydrophobicity"]
        * (1.0 - components["fraction_charged"])
    )
    only_beta_hydro = components["mean_beta_propensity"] * components["mean_hydrophobicity"]

    drop_one = {
        "no_beta": float(roc_auc_score(y, no_beta)),
        "no_hydro": float(roc_auc_score(y, no_hydro)),
        "no_charge": float(roc_auc_score(y, no_charge)),
        "no_tb": float(roc_auc_score(y, no_tb)),
        "only_beta_hydro": float(roc_auc_score(y, only_beta_hydro)),
    }

    # Spearman correlation of each raw component with label
    from scipy.stats import spearmanr
    corr = {}
    for name, vals in components.items():
        rho, p = spearmanr(vals, y)
        corr[name] = {"rho": float(rho), "p": float(p)}

    return {
        "auc_full_score": auc_full,
        "solo_auc": solo,
        "drop_one_auc": drop_one,
        "spearman_corr_with_label": corr,
        "interpretation_keys": [
            "If drop_one_auc.no_X >= auc_full_score, term X is dead weight",
            "If solo_auc[X] >> 0.5, term X carries discriminative signal",
            "only_beta_hydro is the minimum two-term baseline",
        ],
    }


# =========================================================================
# AUDIT 2: Score distribution + overlap
# =========================================================================
def audit_distribution(rows: list[dict]) -> dict:
    y = np.array([r["label"] for r in rows])
    s = np.array([r["score"] for r in rows])
    pos = s[y == 1]
    neg = s[y == 0]

    from scipy.stats import ks_2samp
    ks_stat, ks_p = ks_2samp(pos, neg)

    quantiles = [0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95]
    return {
        "n_positive": int(len(pos)),
        "n_negative": int(len(neg)),
        "positive_mean": float(np.mean(pos)),
        "positive_median": float(np.median(pos)),
        "positive_iqr": [float(np.quantile(pos, 0.25)), float(np.quantile(pos, 0.75))],
        "positive_quantiles": {f"q{int(q*100)}": float(np.quantile(pos, q)) for q in quantiles},
        "negative_mean": float(np.mean(neg)),
        "negative_median": float(np.median(neg)),
        "negative_iqr": [float(np.quantile(neg, 0.25)), float(np.quantile(neg, 0.75))],
        "negative_quantiles": {f"q{int(q*100)}": float(np.quantile(neg, q)) for q in quantiles},
        "ks_statistic": float(ks_stat),
        "ks_p_value": float(ks_p),
        "median_separation": float(np.median(pos) - np.median(neg)),
        "min_pos_max_neg_overlap_count": int(np.sum(pos < np.max(neg))) + int(np.sum(neg > np.min(pos))),
        "overlap_zone": [float(np.min(pos)), float(np.max(neg))],
    }


# =========================================================================
# AUDIT 3 + 4: FN/FP pattern analysis at hex-optimal threshold
# =========================================================================
def audit_error_patterns(rows: list[dict], threshold: float) -> dict:
    pos_above = []
    pos_below = []
    neg_above = []
    neg_below = []
    for r in rows:
        if r["label"] == 1:
            (pos_above if r["score"] >= threshold else pos_below).append(r)
        else:
            (neg_above if r["score"] >= threshold else neg_below).append(r)

    def composition(records: list[dict]) -> dict:
        if not records:
            return {"n": 0}
        seqs = [r["sequence"] for r in records]
        counter: Counter = Counter()
        for s in seqs:
            counter.update(s)
        total = sum(counter.values())
        return {
            "n": len(records),
            "residue_freq_pct": {aa: round(100 * counter.get(aa, 0) / total, 2) for aa in sorted(VALID_RESIDUES)},
            "mean_components": {
                "mean_beta_propensity": round(float(np.mean([r["mean_beta_propensity"] for r in records])), 3),
                "mean_hydrophobicity": round(float(np.mean([r["mean_hydrophobicity"] for r in records])), 3),
                "fraction_charged": round(float(np.mean([r["fraction_charged"] for r in records])), 3),
                "fraction_interior_turn_breaker": round(float(np.mean([r["fraction_interior_turn_breaker"] for r in records])), 3),
            },
            "score_quantiles": {
                "q10": round(float(np.quantile([r["score"] for r in records], 0.10)), 3),
                "q50": round(float(np.quantile([r["score"] for r in records], 0.50)), 3),
                "q90": round(float(np.quantile([r["score"] for r in records], 0.90)), 3),
            },
        }

    fn_rec = pos_below  # amyloid below threshold (false negative)
    fp_rec = neg_above  # non-amyloid above threshold (false positive)

    fn = composition(fn_rec)
    fp = composition(fp_rec)
    tp = composition(pos_above)
    tn = composition(neg_below)

    # Compositional bias: which residues are enriched in FN vs TP, FP vs TN
    def enrichment(set_a: dict, set_b: dict) -> dict:
        if set_a.get("n", 0) == 0 or set_b.get("n", 0) == 0:
            return {}
        out = {}
        for aa in sorted(VALID_RESIDUES):
            a = set_a["residue_freq_pct"].get(aa, 0.0)
            b = set_b["residue_freq_pct"].get(aa, 0.0)
            if b == 0:
                ratio = float("inf") if a > 0 else 1.0
            else:
                ratio = round(a / b, 2)
            out[aa] = {"a_pct": a, "b_pct": b, "ratio_a_over_b": ratio}
        return out

    fn_vs_tp = enrichment(fn, tp)
    fp_vs_tn = enrichment(fp, tn)

    # Sample sequences of each error class for inspection
    def sample(records: list[dict], n: int = 20) -> list[dict]:
        s = sorted(records, key=lambda r: r["score"])
        if len(s) <= n:
            return [{"seq": r["sequence"], "score": round(r["score"], 3),
                     "f_charged": r["fraction_charged"],
                     "f_tb": r["fraction_interior_turn_breaker"]} for r in s]
        idxs = np.linspace(0, len(s) - 1, n).astype(int)
        return [{"seq": s[i]["sequence"], "score": round(s[i]["score"], 3),
                 "f_charged": s[i]["fraction_charged"],
                 "f_tb": s[i]["fraction_interior_turn_breaker"]} for i in idxs]

    return {
        "threshold": threshold,
        "fn_count": fn["n"], "fp_count": fp["n"],
        "tp_count": tp["n"], "tn_count": tn["n"],
        "false_negatives": {"composition": fn, "vs_true_positives": fn_vs_tp,
                            "samples": sample(fn_rec)},
        "false_positives": {"composition": fp, "vs_true_negatives": fp_vs_tn,
                            "samples": sample(fp_rec)},
    }


# =========================================================================
# AUDIT 5: Length-aware threshold table
# =========================================================================
def audit_length_thresholds(rows: list[dict]) -> dict:
    by_len: dict[int, list[dict]] = defaultdict(list)
    for r in rows:
        by_len[r["length"]].append(r)
    out = {}
    for L, records in sorted(by_len.items()):
        if len(records) < 30:
            out[L] = {"n": len(records), "skipped": "too few records (< 30)"}
            continue
        y = np.array([r["label"] for r in records])
        s = np.array([r["score"] for r in records])
        if len(np.unique(y)) < 2:
            out[L] = {"n": len(records), "skipped": "single class"}
            continue
        thr, j = youdens_j_threshold(y, s)
        m = metrics_at(y, s, thr)
        out[L] = {"n": len(records), "n_pos": int(np.sum(y == 1)), "n_neg": int(np.sum(y == 0)),
                  "youden_optimal_threshold": thr, "youden_j": j, "metrics_at_optimal": m}
    return out


# =========================================================================
# AUDIT 6: Charge-degradation root cause
# =========================================================================
def audit_charge_degradation(rows: list[dict]) -> dict:
    bins = [(0.0, 0.17), (0.17, 0.34), (0.34, 1.01)]
    rng = np.random.default_rng(42)
    out = []
    components = {
        "beta": np.array([r["mean_beta_propensity"] for r in rows]),
        "hydro": np.array([r["mean_hydrophobicity"] for r in rows]),
        "fc": np.array([r["fraction_charged"] for r in rows]),
        "ftb": np.array([r["fraction_interior_turn_breaker"] for r in rows]),
    }
    y = np.array([r["label"] for r in rows])
    s_full = np.array([r["score"] for r in rows])
    s_no_charge = components["beta"] * components["hydro"] * (1.0 - components["ftb"])
    s_beta_hydro_only = components["beta"] * components["hydro"]
    fc = components["fc"]

    for lo, hi in bins:
        mask = (fc >= lo) & (fc < hi)
        n = int(np.sum(mask))
        if n < 30 or len(np.unique(y[mask])) < 2:
            out.append({"range": [lo, hi], "n": n, "skipped": True})
            continue

        def boot_auc(score_vec: np.ndarray, n_boot: int = 1000) -> dict:
            ys = y[mask]
            ss = score_vec[mask]
            base = float(roc_auc_score(ys, ss))
            boot = []
            for _ in range(n_boot):
                idx = rng.integers(0, len(ys), len(ys))
                if len(np.unique(ys[idx])) < 2:
                    continue
                boot.append(roc_auc_score(ys[idx], ss[idx]))
            boot = np.array(boot)
            return {
                "auc": base,
                "ci_low_95": float(np.quantile(boot, 0.025)) if len(boot) else None,
                "ci_high_95": float(np.quantile(boot, 0.975)) if len(boot) else None,
                "n_bootstrap": int(len(boot)),
            }

        out.append({
            "range": [lo, hi], "n": n,
            "n_pos": int(np.sum(y[mask] == 1)),
            "n_neg": int(np.sum(y[mask] == 0)),
            "auc_full_score": boot_auc(s_full),
            "auc_no_charge_term": boot_auc(s_no_charge),
            "auc_beta_hydro_only": boot_auc(s_beta_hydro_only),
        })
    return {"bins": out, "interpretation": "If auc_no_charge_term > auc_full_score in high-fc bins, charge-multiplier is the structural culprit (over-penalizing). If both fall together, it's intrinsic information loss / sample size."}


# =========================================================================
# AUDIT 7: Score function form trials (5-fold CV)
# =========================================================================
def audit_form_trials(rows: list[dict]) -> dict:
    y = np.array([r["label"] for r in rows])
    X = np.column_stack([
        np.array([r["mean_beta_propensity"] for r in rows]),
        np.array([r["mean_hydrophobicity"] for r in rows]),
        np.array([r["fraction_charged"] for r in rows]),
        np.array([r["fraction_interior_turn_breaker"] for r in rows]),
    ])
    beta, hydro, fc, ftb = X[:, 0], X[:, 1], X[:, 2], X[:, 3]

    # Six candidate forms
    forms = {
        "v1_multiplicative": beta * hydro * (1.0 - fc) * (1.0 - ftb),
        "additive_negation": beta + 0.3 * hydro - 1.0 * fc - 0.5 * ftb,  # heuristic weights
        "log_product": np.log(np.clip(beta, 1e-6, None)) + np.log(np.clip(hydro, 1e-6, None)) + np.log(np.clip(1.0 - fc, 1e-6, None)) + np.log(np.clip(1.0 - ftb, 1e-6, None)),
        "powered_v2": (beta ** 1.0) * (hydro ** 0.5) * ((1.0 - fc) ** 1.5) * ((1.0 - ftb) ** 0.5),
        "additive_charge_penalty_mult_tb": beta * hydro * (1.0 - ftb) - 5.0 * fc,
        "beta_hydro_only": beta * hydro,
    }
    auc_oneshot = {name: float(roc_auc_score(y, s)) for name, s in forms.items()}

    # Logistic-regression on raw 4 components with 5-fold CV (reports CV AUC)
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    aucs_lr = []
    coefs = []
    for train, test in skf.split(X, y):
        lr = LogisticRegression(max_iter=2000)
        lr.fit(X[train], y[train])
        score = lr.decision_function(X[test])
        aucs_lr.append(roc_auc_score(y[test], score))
        coefs.append(lr.coef_[0].tolist())
    aucs_lr_arr = np.array(aucs_lr)
    coefs_arr = np.array(coefs)

    # Same with feature engineering: beta*hydro, fc, ftb, beta, hydro
    X_eng = np.column_stack([
        beta * hydro,
        fc, ftb, beta, hydro,
    ])
    aucs_lr_eng = []
    for train, test in skf.split(X_eng, y):
        lr = LogisticRegression(max_iter=2000)
        lr.fit(X_eng[train], y[train])
        aucs_lr_eng.append(roc_auc_score(y[test], lr.decision_function(X_eng[test])))
    aucs_lr_eng_arr = np.array(aucs_lr_eng)

    # Log-form, with logistic regression on the four logged features
    eps = 1e-6
    X_log = np.column_stack([
        np.log(np.clip(beta, eps, None)),
        np.log(np.clip(hydro, eps, None)),
        np.log(np.clip(1.0 - fc, eps, None)),
        np.log(np.clip(1.0 - ftb, eps, None)),
    ])
    aucs_log = []
    coefs_log = []
    for train, test in skf.split(X_log, y):
        lr = LogisticRegression(max_iter=2000)
        lr.fit(X_log[train], y[train])
        score = lr.decision_function(X_log[test])
        aucs_log.append(roc_auc_score(y[test], score))
        coefs_log.append(lr.coef_[0].tolist())
    aucs_log_arr = np.array(aucs_log)
    coefs_log_arr = np.array(coefs_log)

    return {
        "oneshot_auc_by_form": auc_oneshot,
        "logistic_regression_4_components": {
            "cv_auc_mean": float(aucs_lr_arr.mean()),
            "cv_auc_std": float(aucs_lr_arr.std()),
            "mean_coefs_in_order_beta_hydro_fc_ftb": coefs_arr.mean(axis=0).tolist(),
        },
        "logistic_regression_engineered_betaXhydro_fc_ftb_beta_hydro": {
            "cv_auc_mean": float(aucs_lr_eng_arr.mean()),
            "cv_auc_std": float(aucs_lr_eng_arr.std()),
        },
        "logistic_regression_log_form": {
            "cv_auc_mean": float(aucs_log_arr.mean()),
            "cv_auc_std": float(aucs_log_arr.std()),
            "mean_coefs_in_order_log_beta_log_hydro_log_inv_fc_log_inv_ftb": coefs_log_arr.mean(axis=0).tolist(),
            "interpretation": "If log_inv_fc coef << 1, the (1-fc) term is over-penalizing in v1 (which has implicit coef = 1).",
        },
    }


# =========================================================================
# AUDIT 8: Parameter table literature audit
# =========================================================================
def audit_parameter_table(params: dict) -> dict:
    """Compare PMAS values to standard scales. Sources, all public:

    - Chou-Fasman P_β (1978) — beta-sheet propensity, normalized so
      mean ~ 1.0 across 20 AAs.
    - Kyte-Doolittle hydropathy (1982) — range -4.5 to +4.5.
    - Eisenberg-Schwarz consensus hydrophobicity, normalized 0-1.

    PMAS internally normalized differently; we look at rank correlation
    plus per-residue z-score deviation rather than raw value match.
    """
    chou_fasman_pbeta = {
        "A": 0.83, "R": 0.93, "N": 0.89, "D": 0.54, "C": 1.19, "E": 0.37,
        "Q": 1.10, "G": 0.75, "H": 0.87, "I": 1.60, "L": 1.30, "K": 0.74,
        "M": 1.05, "F": 1.38, "P": 0.55, "S": 0.75, "T": 1.19, "W": 1.37,
        "Y": 1.47, "V": 1.70,
    }
    kyte_doolittle = {
        "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "E": -3.5,
        "Q": -3.5, "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9,
        "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9,
        "Y": -1.3, "V": 4.2,
    }

    pmas_residues = params["residues"]
    pmas_beta = {aa: pmas_residues[aa]["beta_propensity"] for aa in chou_fasman_pbeta}
    pmas_hydro = {aa: pmas_residues[aa]["hydrophobicity"] for aa in kyte_doolittle}

    from scipy.stats import spearmanr, pearsonr
    aas = sorted(pmas_beta.keys())
    pmas_beta_arr = np.array([pmas_beta[a] for a in aas])
    cf_arr = np.array([chou_fasman_pbeta[a] for a in aas])
    pmas_hydro_arr = np.array([pmas_hydro[a] for a in aas])
    kd_arr = np.array([kyte_doolittle[a] for a in aas])

    sp_beta, _ = spearmanr(pmas_beta_arr, cf_arr)
    pe_beta, _ = pearsonr(pmas_beta_arr, cf_arr)
    sp_hydro, _ = spearmanr(pmas_hydro_arr, kd_arr)
    pe_hydro, _ = pearsonr(pmas_hydro_arr, kd_arr)

    # z-score the two scales separately, compare per-residue
    def z(x):
        return (x - x.mean()) / x.std()
    z_pmas_beta = z(pmas_beta_arr)
    z_cf = z(cf_arr)
    z_pmas_hydro = z(pmas_hydro_arr)
    z_kd = z(kd_arr)

    flags_beta = []
    flags_hydro = []
    for i, aa in enumerate(aas):
        if abs(z_pmas_beta[i] - z_cf[i]) > 1.0:
            flags_beta.append({
                "aa": aa,
                "pmas_beta": float(pmas_beta_arr[i]),
                "chou_fasman_pbeta": float(cf_arr[i]),
                "z_diff": float(z_pmas_beta[i] - z_cf[i]),
            })
        if abs(z_pmas_hydro[i] - z_kd[i]) > 1.0:
            flags_hydro.append({
                "aa": aa,
                "pmas_hydro": float(pmas_hydro_arr[i]),
                "kyte_doolittle": float(kd_arr[i]),
                "z_diff": float(z_pmas_hydro[i] - z_kd[i]),
            })

    return {
        "beta_propensity": {
            "spearman_rho_vs_chou_fasman": float(sp_beta),
            "pearson_r_vs_chou_fasman": float(pe_beta),
            "z_score_outliers_gt_1sd": flags_beta,
        },
        "hydrophobicity": {
            "spearman_rho_vs_kyte_doolittle": float(sp_hydro),
            "pearson_r_vs_kyte_doolittle": float(pe_hydro),
            "z_score_outliers_gt_1sd": flags_hydro,
        },
    }


# =========================================================================
# AUDIT 9: Data leakage check (substring of M6 reference inside WaltzDB hex)
# =========================================================================
def audit_data_leakage(rows: list[dict]) -> dict:
    """Check whether any WaltzDB hex sequence appears as a substring of
    an M6 reference peptide. If so, that hex was implicit training
    data and Phase 1 AUC may be biased upward by that overlap.
    """
    m6_reference = {
        "amyloid": [
            "KLVFFAE",          # Aβ16-22
            "GSNKGAIIGLM",      # Aβ25-35
            "NFGAILSS",         # IAPP22-28
            "YTIAALLSPYS",      # TTR105-115
            "FVNQHLCGSH",       # Insulin B1-10
            "KTNMKHMAGAAAAGAVVGGLG",  # PrP106-126
            "AAAAAAAAAA",       # Poly-A 10
        ],
        "control": [
            "AEAAAKAEAAAKA",    # helix
            "GPGPGPGPGP",       # polar PG
            "KEKEKEKEKE",       # charged KE
        ],
    }

    overlap = []
    waltzdb_seqs = set()
    label_by_seq = {}
    for r in rows:
        waltzdb_seqs.add(r["sequence"])
        label_by_seq[r["sequence"]] = r["label"]

    # Direct sequence match
    direct_amyloid = [s for s in m6_reference["amyloid"] if s in waltzdb_seqs]
    direct_control = [s for s in m6_reference["control"] if s in waltzdb_seqs]

    # Substring match: any 6-mer window of an M6 peptide that lands in WaltzDB
    for peptide in m6_reference["amyloid"]:
        for i in range(len(peptide) - 5):
            window = peptide[i:i + 6]
            if window in waltzdb_seqs:
                overlap.append({
                    "m6_peptide": peptide,
                    "m6_class": "amyloid",
                    "window": window,
                    "waltzdb_label": int(label_by_seq[window]),
                })
    for peptide in m6_reference["control"]:
        for i in range(len(peptide) - 5):
            window = peptide[i:i + 6]
            if window in waltzdb_seqs:
                overlap.append({
                    "m6_peptide": peptide,
                    "m6_class": "control",
                    "window": window,
                    "waltzdb_label": int(label_by_seq[window]),
                })

    return {
        "direct_match_amyloid": direct_amyloid,
        "direct_match_control": direct_control,
        "substring_window_overlap_count": len(overlap),
        "substring_overlap_examples": overlap[:30],
    }


# =========================================================================
# AUDIT 10: Cross-validated threshold robustness
# =========================================================================
def audit_threshold_cv(rows: list[dict]) -> dict:
    y = np.array([r["label"] for r in rows])
    s = np.array([r["score"] for r in rows])
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    fold_results = []
    for fold_idx, (train, test) in enumerate(skf.split(s.reshape(-1, 1), y)):
        thr, j = youdens_j_threshold(y[train], s[train])
        m = metrics_at(y[test], s[test], thr)
        fold_results.append({"fold": fold_idx, "train_optimal_threshold": thr,
                             "train_youden_j": j, "test_metrics": m})

    test_aucs = [f["test_metrics"]["auc"] for f in fold_results]
    test_mccs = [f["test_metrics"]["mcc"] for f in fold_results]
    test_baccs = [f["test_metrics"]["balanced_accuracy"] for f in fold_results]
    test_thresholds = [f["train_optimal_threshold"] for f in fold_results]

    return {
        "n_folds": 5,
        "folds": fold_results,
        "summary": {
            "test_auc_mean": float(np.mean(test_aucs)),
            "test_auc_std": float(np.std(test_aucs)),
            "test_mcc_mean": float(np.mean(test_mccs)),
            "test_mcc_std": float(np.std(test_mccs)),
            "test_bacc_mean": float(np.mean(test_baccs)),
            "test_bacc_std": float(np.std(test_baccs)),
            "threshold_mean": float(np.mean(test_thresholds)),
            "threshold_std": float(np.std(test_thresholds)),
        },
    }


# =========================================================================
# Driver
# =========================================================================
def main() -> int:
    rows = load_scores()
    params = load_params()
    print(f"Loaded {len(rows)} scored sequences")

    # Hex-optimal threshold from Phase 1: 1.987
    hex_thr = 1.987

    results = {
        "input_n_sequences": len(rows),
        "hex_optimal_threshold": hex_thr,
        "audit_1_component_contribution": audit_component_contribution(rows),
        "audit_2_score_distribution": audit_distribution(rows),
        "audit_3_4_error_patterns": audit_error_patterns(rows, hex_thr),
        "audit_5_length_thresholds": audit_length_thresholds(rows),
        "audit_6_charge_degradation": audit_charge_degradation(rows),
        "audit_7_form_trials": audit_form_trials(rows),
        "audit_8_parameter_table": audit_parameter_table(params),
        "audit_9_data_leakage": audit_data_leakage(rows),
        "audit_10_threshold_cv": audit_threshold_cv(rows),
    }

    out_path = OUT_DIR / "audit_results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2, default=str)
    print(f"Wrote {out_path}")

    # Print compact summary to stdout
    print()
    print("=" * 60)
    print("FOUNDATION AUDIT SUMMARY")
    print("=" * 60)
    a1 = results["audit_1_component_contribution"]
    print(f"Audit 1 — Components | full AUC: {a1['auc_full_score']:.4f}")
    for k, v in a1["solo_auc"].items():
        print(f"   solo {k}: {v:.4f}")
    for k, v in a1["drop_one_auc"].items():
        print(f"   {k}: {v:.4f}")

    a2 = results["audit_2_score_distribution"]
    print(f"\nAudit 2 — Distribution | KS={a2['ks_statistic']:.4f}, p={a2['ks_p_value']:.2e}")
    print(f"   pos median {a2['positive_median']:.3f}, neg median {a2['negative_median']:.3f}, sep {a2['median_separation']:.3f}")

    a34 = results["audit_3_4_error_patterns"]
    print(f"\nAudit 3+4 — Errors at thr={hex_thr}: FN={a34['fn_count']}, FP={a34['fp_count']}, TP={a34['tp_count']}, TN={a34['tn_count']}")

    a6 = results["audit_6_charge_degradation"]
    print(f"\nAudit 6 — Charge degradation:")
    for b in a6["bins"]:
        if "skipped" in b:
            continue
        print(f"   range {b['range']} | full {b['auc_full_score']['auc']:.3f} [{b['auc_full_score']['ci_low_95']:.3f},{b['auc_full_score']['ci_high_95']:.3f}] | no-charge {b['auc_no_charge_term']['auc']:.3f}")

    a7 = results["audit_7_form_trials"]
    print(f"\nAudit 7 — Form trials (oneshot AUC):")
    for k, v in a7["oneshot_auc_by_form"].items():
        print(f"   {k}: {v:.4f}")
    print(f"   LR 4-comp CV: {a7['logistic_regression_4_components']['cv_auc_mean']:.4f} ± {a7['logistic_regression_4_components']['cv_auc_std']:.4f}")
    print(f"   LR log-form CV: {a7['logistic_regression_log_form']['cv_auc_mean']:.4f} ± {a7['logistic_regression_log_form']['cv_auc_std']:.4f}")

    a8 = results["audit_8_parameter_table"]
    print(f"\nAudit 8 — Parameter table:")
    print(f"   beta vs Chou-Fasman: rho={a8['beta_propensity']['spearman_rho_vs_chou_fasman']:.3f}, r={a8['beta_propensity']['pearson_r_vs_chou_fasman']:.3f}")
    print(f"   hydro vs Kyte-Doolittle: rho={a8['hydrophobicity']['spearman_rho_vs_kyte_doolittle']:.3f}, r={a8['hydrophobicity']['pearson_r_vs_kyte_doolittle']:.3f}")
    print(f"   beta outliers: {[f['aa'] for f in a8['beta_propensity']['z_score_outliers_gt_1sd']]}")
    print(f"   hydro outliers: {[f['aa'] for f in a8['hydrophobicity']['z_score_outliers_gt_1sd']]}")

    a9 = results["audit_9_data_leakage"]
    print(f"\nAudit 9 — Data leakage:")
    print(f"   direct match amyloid: {a9['direct_match_amyloid']}")
    print(f"   direct match control: {a9['direct_match_control']}")
    print(f"   substring overlap windows: {a9['substring_window_overlap_count']}")

    a10 = results["audit_10_threshold_cv"]
    s = a10["summary"]
    print(f"\nAudit 10 — CV threshold:")
    print(f"   test AUC: {s['test_auc_mean']:.4f} ± {s['test_auc_std']:.4f}")
    print(f"   test MCC: {s['test_mcc_mean']:.4f} ± {s['test_mcc_std']:.4f}")
    print(f"   threshold: {s['threshold_mean']:.4f} ± {s['threshold_std']:.4f}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
