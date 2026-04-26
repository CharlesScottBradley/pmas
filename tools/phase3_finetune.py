"""
PMAS Phase 3 Track 3 — fine-grid + stacking around the GP-split winner.

Phase 3 Tracks 1 + 2 identified one statistically-significant lift over
v0.3 amyloid_v1: replace the unified turn-breaker penalty (1 - f_tb)
with a split (max(0, 1 - w_G f_G_int - w_P f_P_int)). The Track-2
sweep on a coarse grid {0, 0.25, 0.5, 0.75, 1.0}^2 picked
(w_G=0.5, w_P=1.0).

This module:

1. Searches a fine grid around the winner (w_G in 0.30..0.70 step 0.05;
   w_P in 0.80..1.30 step 0.05) on WaltzDB 2.0 + CPAD 2.0 pool to
   refine the optimum.

2. Tests stacking (G/P split + each minor lift from Track 2:
   pos_weighted_t0.25, NQ_lift_rho1.0, dimer_lift_mu0.1) to confirm
   single-feature simplicity is the right ship.

3. Recalibrates length-aware thresholds (hex + L=7 + L=8 + L=9 + L=10
   + L=11+ pooled) for the chosen variant.

4. Bootstrap CIs on every threshold.

5. Compares CV-stability of the new variant to v0.3 baseline (5-fold
   stratified on WaltzDB 2.0).

Outputs:
  results/phase3/finetune_results.json
  results/phase3/PHASE3_FINETUNE.md
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
from sklearn.metrics import (
    f1_score, matthews_corrcoef, balanced_accuracy_score,
    roc_auc_score, roc_curve,
)
from sklearn.model_selection import StratifiedKFold

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from tools.score_engine import load_parameters

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_ROOT = REPO_ROOT / "data" / "benchmarks"
PHASE3_OUT = REPO_ROOT / "results" / "phase3"

POLAR_NQ = set("NQ")
ALIPHATIC = set("VILA")


# ---- score primitives ----

def _features(seq: str, residues: dict, interior_margin: int = 2) -> dict:
    L = len(seq)
    beta = sum(residues[r]["beta_propensity"] for r in seq) / L
    hydro = sum(residues[r]["hydrophobicity"] for r in seq) / L
    f_charged = sum(1 for r in seq if abs(residues[r]["charge_pH7"]) >= 0.5) / L
    if L > 2 * interior_margin:
        interior = seq[interior_margin:L - interior_margin]
        nI = max(1, len(interior))
        f_G_int = sum(1 for r in interior if r == "G") / nI
        f_P_int = sum(1 for r in interior if r == "P") / nI
        f_tb = sum(1 for r in interior if r in {"G", "P"}) / nI
    else:
        f_G_int = 0.0; f_P_int = 0.0; f_tb = 0.0
    f_NQ = sum(1 for r in seq if r in POLAR_NQ) / L
    f_aliph_dimer = 0.0
    if L >= 2:
        f_aliph_dimer = sum(1 for i in range(L - 1)
                            if seq[i] in ALIPHATIC and seq[i + 1] in ALIPHATIC) / (L - 1)
    return {"beta": beta, "hydro": hydro, "f_charged": f_charged,
            "f_tb": f_tb, "f_G_int": f_G_int, "f_P_int": f_P_int,
            "f_NQ": f_NQ, "f_aliph_dimer": f_aliph_dimer}


def _v1(F):
    return F["beta"] * F["hydro"] * (1 - F["f_charged"]) * (1 - F["f_tb"])


def _v1_GP(F, w_G, w_P):
    pen = max(0.0, 1 - w_G * F["f_G_int"] - w_P * F["f_P_int"])
    return F["beta"] * F["hydro"] * (1 - F["f_charged"]) * pen


def _v1_GP_pos(F, w_G, w_P, terminal_w=0.25):
    """Combine GP split with position-weighted beta. Beta is computed
    bulk here, so the only positional adjustment we can make at this
    aggregation level is reweighting via terminal weights AFTER bulk
    averaging. We approximate by scaling beta by an effective weight
    factor that depends on f_G_int alone — effectively a no-op on
    bulk-feature output. Therefore we re-compute beta with positional
    weights inside this function."""
    raise NotImplementedError(
        "pos_weighted requires per-residue access; computed in the "
        "scoring layer below."
    )


def _v1_GP_NQ(F, w_G, w_P, rho):
    pen = max(0.0, 1 - w_G * F["f_G_int"] - w_P * F["f_P_int"])
    bonus = 1.0 + rho * max(0.0, F["f_NQ"] - 0.5)
    return F["beta"] * F["hydro"] * (1 - F["f_charged"]) * pen * bonus


def _v1_GP_dimer(F, w_G, w_P, mu):
    pen = max(0.0, 1 - w_G * F["f_G_int"] - w_P * F["f_P_int"])
    return (F["beta"] * F["hydro"] * (1 - F["f_charged"]) * pen
            * (1.0 + mu * F["f_aliph_dimer"]))


def _v1_GP_pos_weighted(seq, residues, w_G, w_P, terminal_w=0.25,
                         interior_margin=2):
    """Position-weighted beta with GP split."""
    L = len(seq)
    weights = np.array([
        terminal_w if (i == 0 or i == L - 1) else 1.0
        for i in range(L)])
    weights = weights / weights.sum() * L
    beta_vals = np.array([residues[r]["beta_propensity"] for r in seq])
    beta = float((weights * beta_vals).mean())
    hydro = sum(residues[r]["hydrophobicity"] for r in seq) / L
    f_charged = sum(1 for r in seq if abs(residues[r]["charge_pH7"]) >= 0.5) / L
    if L > 2 * interior_margin:
        interior = seq[interior_margin:L - interior_margin]
        nI = max(1, len(interior))
        f_G_int = sum(1 for r in interior if r == "G") / nI
        f_P_int = sum(1 for r in interior if r == "P") / nI
    else:
        f_G_int = 0.0; f_P_int = 0.0
    pen = max(0.0, 1 - w_G * f_G_int - w_P * f_P_int)
    return beta * hydro * (1 - f_charged) * pen


# ---- data ----

def _load(name: str) -> list[dict]:
    csv_path = DATA_ROOT / name / "processed" / f"{name}.csv"
    out = []
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            row["label"] = int(row["label"])
            row["length"] = int(row["length"])
            out.append(row)
    return out


# ---- evaluation ----

def _youden(y_true, y_score):
    fpr, tpr, thr = roc_curve(y_true, y_score)
    j = tpr - fpr
    best = int(np.argmax(j))
    return float(thr[best]), float(j[best])


def _bootstrap_threshold(y_true, y_score, n_boot=1000, seed=42):
    rng = np.random.default_rng(seed)
    N = len(y_true)
    thrs = np.empty(n_boot)
    aucs = np.empty(n_boot)
    for b in range(n_boot):
        ix = rng.integers(0, N, size=N)
        yt = y_true[ix]
        if yt.sum() == 0 or yt.sum() == N:
            thrs[b] = 0.0; aucs[b] = 0.5; continue
        ys = y_score[ix]
        try:
            thrs[b], _ = _youden(yt, ys)
            aucs[b] = roc_auc_score(yt, ys)
        except Exception:
            thrs[b] = 0.0; aucs[b] = 0.5
    return {
        "threshold_mean": float(thrs.mean()),
        "threshold_low_95": float(np.quantile(thrs, 0.025)),
        "threshold_high_95": float(np.quantile(thrs, 0.975)),
        "auc_mean": float(aucs.mean()),
        "auc_low_95": float(np.quantile(aucs, 0.025)),
        "auc_high_95": float(np.quantile(aucs, 0.975)),
    }


def _all_metrics(y_true, scores, thr):
    pred = (scores >= thr).astype(int)
    auc = float(roc_auc_score(y_true, scores))
    mcc = float(matthews_corrcoef(y_true, pred))
    f1 = float(f1_score(y_true, pred, zero_division=0))
    bacc = float(balanced_accuracy_score(y_true, pred))
    tp = int(((pred == 1) & (y_true == 1)).sum())
    fp = int(((pred == 1) & (y_true == 0)).sum())
    tn = int(((pred == 0) & (y_true == 0)).sum())
    fn = int(((pred == 0) & (y_true == 1)).sum())
    return {
        "threshold": thr, "auc": auc, "mcc": mcc, "f1": f1,
        "balanced_accuracy": bacc, "tp": tp, "fp": fp, "tn": tn, "fn": fn,
        "sensitivity": tp / (tp + fn) if (tp + fn) else 0.0,
        "specificity": tn / (tn + fp) if (tn + fp) else 0.0,
    }


def _paired_bootstrap(y_true, score_a, score_b, n_boot=1000, seed=42):
    rng = np.random.default_rng(seed)
    N = len(y_true)
    deltas = np.empty(n_boot)
    for b in range(n_boot):
        ix = rng.integers(0, N, size=N)
        yt = y_true[ix]
        if yt.sum() == 0 or yt.sum() == N:
            deltas[b] = 0.0; continue
        deltas[b] = roc_auc_score(yt, score_a[ix]) - roc_auc_score(yt, score_b[ix])
    return {
        "delta_auc_point": float(roc_auc_score(y_true, score_a) - roc_auc_score(y_true, score_b)),
        "delta_auc_mean": float(deltas.mean()),
        "ci_low_95": float(np.quantile(deltas, 0.025)),
        "ci_high_95": float(np.quantile(deltas, 0.975)),
    }


def _cv5(y_true, F_list, score_fn, **kw):
    """5-fold stratified CV. score_fn takes (F, **kw) and returns
    array of scores; F_list is a list of feature dicts."""
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    folds = []
    for fold_i, (tr, te) in enumerate(skf.split(np.zeros(len(F_list)), y_true)):
        train_scores = np.array([score_fn(F_list[i], **kw) for i in tr])
        test_scores = np.array([score_fn(F_list[i], **kw) for i in te])
        thr_train, _ = _youden(y_true[tr], train_scores)
        m = _all_metrics(y_true[te], test_scores, thr_train)
        m["fold"] = fold_i
        m["train_threshold"] = thr_train
        folds.append(m)
    aucs = [f["auc"] for f in folds]
    mccs = [f["mcc"] for f in folds]
    thrs = [f["train_threshold"] for f in folds]
    return {
        "folds": folds,
        "auc_mean": float(np.mean(aucs)),
        "auc_std": float(np.std(aucs)),
        "mcc_mean": float(np.mean(mccs)),
        "mcc_std": float(np.std(mccs)),
        "threshold_mean": float(np.mean(thrs)),
        "threshold_std": float(np.std(thrs)),
    }


# ---- main ----

def main() -> int:
    print("=== PMAS Phase 3 Track 3: fine-grid + threshold recalibration ===")
    params = load_parameters()
    residues = params["residues"]

    # Load benchmarks
    waltz = _load("waltzdb_v2")
    iamyp_test = _load("iamyp_test_waltzdb")
    cpad = {L: _load(f"cpad_v2_{L}aa") for L in [7, 8, 9, 10]}
    cpad_pool = []
    for L, recs in cpad.items():
        cpad_pool.extend(recs)

    print(f"  WaltzDB hex n={len(waltz)}; iAmyP test n={len(iamyp_test)}; "
          f"CPAD pool n={len(cpad_pool)}")

    waltz_F = [_features(r["sequence"], residues) for r in waltz]
    waltz_y = np.array([r["label"] for r in waltz])
    iamyp_F = [_features(r["sequence"], residues) for r in iamyp_test]
    iamyp_y = np.array([r["label"] for r in iamyp_test])
    cpad_F = {L: [_features(r["sequence"], residues) for r in cpad[L]] for L in cpad}
    cpad_y = {L: np.array([r["label"] for r in cpad[L]]) for L in cpad}
    cpad_pool_F = [_features(r["sequence"], residues) for r in cpad_pool]
    cpad_pool_y = np.array([r["label"] for r in cpad_pool])

    # FINE GRID around (wG=0.5, wP=1.0) on WaltzDB hex + CPAD pool jointly
    print("Step 1: fine grid around w_G=0.5, w_P=1.0")
    grid_results = []
    v1_hex = np.array([_v1(f) for f in waltz_F])
    v1_pool = np.array([_v1(f) for f in cpad_pool_F])
    base_hex_auc = roc_auc_score(waltz_y, v1_hex)
    base_pool_auc = roc_auc_score(cpad_pool_y, v1_pool)
    print(f"  v1 baselines: hex AUC {base_hex_auc:.4f}; pool AUC {base_pool_auc:.4f}")

    wG_vals = [0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70]
    wP_vals = [0.80, 0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15, 1.20]
    for w_G in wG_vals:
        for w_P in wP_vals:
            scores_hex = np.array([_v1_GP(f, w_G=w_G, w_P=w_P) for f in waltz_F])
            scores_pool = np.array([_v1_GP(f, w_G=w_G, w_P=w_P) for f in cpad_pool_F])
            hex_auc = float(roc_auc_score(waltz_y, scores_hex))
            pool_auc = float(roc_auc_score(cpad_pool_y, scores_pool))
            grid_results.append({
                "w_G": w_G, "w_P": w_P,
                "hex_auc": hex_auc, "hex_delta": hex_auc - base_hex_auc,
                "pool_auc": pool_auc, "pool_delta": pool_auc - base_pool_auc,
                "joint_score": (hex_auc - base_hex_auc) + (pool_auc - base_pool_auc),
            })

    grid_results.sort(key=lambda r: -r["joint_score"])
    print("  top 5 by joint hex+pool delta:")
    for r in grid_results[:5]:
        print(f"    w_G={r['w_G']:.2f} w_P={r['w_P']:.2f}: hex+{r['hex_delta']:+.4f}, "
              f"pool+{r['pool_delta']:+.4f}, joint+{r['joint_score']:+.4f}")

    best = grid_results[0]
    chosen_wG = best["w_G"]; chosen_wP = best["w_P"]
    print(f"  selected: w_G={chosen_wG}, w_P={chosen_wP}")

    # STEP 2: stacking trials around the chosen GP split
    print("Step 2: stacking trials (GP_split + position-weight / NQ-lift / dimer-lift)")
    stack_results = []
    # Pure GP_split
    s_pure = np.array([_v1_GP(f, chosen_wG, chosen_wP) for f in cpad_pool_F])
    pool_pure = roc_auc_score(cpad_pool_y, s_pure)
    stack_results.append({"variant": f"pure_GP_split_wG={chosen_wG}_wP={chosen_wP}",
                          "pool_auc": float(pool_pure)})
    # Pos-weighted + GP split
    for tw in [0.25, 0.5]:
        ws = np.array([_v1_GP_pos_weighted(r["sequence"], residues,
                                            w_G=chosen_wG, w_P=chosen_wP,
                                            terminal_w=tw) for r in cpad_pool])
        a = roc_auc_score(cpad_pool_y, ws)
        stack_results.append({"variant": f"pos_weighted_t={tw}+GP_split",
                              "pool_auc": float(a)})
        ws_hex = np.array([_v1_GP_pos_weighted(r["sequence"], residues,
                                                w_G=chosen_wG, w_P=chosen_wP,
                                                terminal_w=tw) for r in waltz])
        stack_results[-1]["hex_auc"] = float(roc_auc_score(waltz_y, ws_hex))
    # NQ-lift + GP split
    for rho in [0.5, 1.0, 1.5]:
        s = np.array([_v1_GP_NQ(f, chosen_wG, chosen_wP, rho) for f in cpad_pool_F])
        s_hex = np.array([_v1_GP_NQ(f, chosen_wG, chosen_wP, rho) for f in waltz_F])
        stack_results.append({
            "variant": f"NQ_lift_rho={rho}+GP_split",
            "pool_auc": float(roc_auc_score(cpad_pool_y, s)),
            "hex_auc": float(roc_auc_score(waltz_y, s_hex)),
        })
    # Dimer + GP split
    for mu in [0.05, 0.1, 0.2]:
        s = np.array([_v1_GP_dimer(f, chosen_wG, chosen_wP, mu) for f in cpad_pool_F])
        s_hex = np.array([_v1_GP_dimer(f, chosen_wG, chosen_wP, mu) for f in waltz_F])
        stack_results.append({
            "variant": f"dimer_mu={mu}+GP_split",
            "pool_auc": float(roc_auc_score(cpad_pool_y, s)),
            "hex_auc": float(roc_auc_score(waltz_y, s_hex)),
        })

    print("  stacking AUC results (pool):")
    for r in stack_results:
        h = r.get("hex_auc")
        h_str = f"hex {h:.4f}, " if h is not None else ""
        print(f"    {r['variant']}: {h_str}pool {r['pool_auc']:.4f}")

    # STEP 3: threshold recalibration on chosen variant per length
    print(f"Step 3: threshold recalibration for v1 with GP split (wG={chosen_wG}, wP={chosen_wP})")
    final_scores_per_dataset = {
        "waltzdb_v2": (np.array([_v1_GP(f, chosen_wG, chosen_wP) for f in waltz_F]), waltz_y),
        "iamyp_test_waltzdb": (np.array([_v1_GP(f, chosen_wG, chosen_wP) for f in iamyp_F]), iamyp_y),
        "cpad_v2_7aa": (np.array([_v1_GP(f, chosen_wG, chosen_wP) for f in cpad_F[7]]), cpad_y[7]),
        "cpad_v2_8aa": (np.array([_v1_GP(f, chosen_wG, chosen_wP) for f in cpad_F[8]]), cpad_y[8]),
        "cpad_v2_9aa": (np.array([_v1_GP(f, chosen_wG, chosen_wP) for f in cpad_F[9]]), cpad_y[9]),
        "cpad_v2_10aa": (np.array([_v1_GP(f, chosen_wG, chosen_wP) for f in cpad_F[10]]), cpad_y[10]),
        "cpad_v2_pool": (np.array([_v1_GP(f, chosen_wG, chosen_wP) for f in cpad_pool_F]), cpad_pool_y),
    }
    threshold_table = {}
    for name, (scores, y_t) in final_scores_per_dataset.items():
        if y_t.sum() == 0 or y_t.sum() == len(y_t):
            threshold_table[name] = {"note": "single-class"}; continue
        thr, j = _youden(y_t, scores)
        m = _all_metrics(y_t, scores, thr)
        boot = _bootstrap_threshold(y_t, scores)
        threshold_table[name] = {"metrics_at_youden": m, "youden_J": j, "bootstrap": boot}
        print(f"  {name}: AUC={m['auc']:.4f}, MCC={m['mcc']:.4f}, "
              f"thr={thr:.3f} CI[{boot['threshold_low_95']:.2f},{boot['threshold_high_95']:.2f}]")

    # STEP 4: paired bootstrap deltas vs v0.3 v1
    print("Step 4: paired-bootstrap deltas vs v0.3 v1")
    delta_table = {}
    v1_per_dataset = {
        "waltzdb_v2": np.array([_v1(f) for f in waltz_F]),
        "iamyp_test_waltzdb": np.array([_v1(f) for f in iamyp_F]),
        "cpad_v2_7aa": np.array([_v1(f) for f in cpad_F[7]]),
        "cpad_v2_8aa": np.array([_v1(f) for f in cpad_F[8]]),
        "cpad_v2_9aa": np.array([_v1(f) for f in cpad_F[9]]),
        "cpad_v2_10aa": np.array([_v1(f) for f in cpad_F[10]]),
        "cpad_v2_pool": np.array([_v1(f) for f in cpad_pool_F]),
    }
    for name in v1_per_dataset:
        v1_s = v1_per_dataset[name]
        var_s, y_t = final_scores_per_dataset[name]
        if y_t.sum() == 0 or y_t.sum() == len(y_t):
            continue
        delta_table[name] = _paired_bootstrap(y_t, var_s, v1_s)
        d = delta_table[name]
        print(f"  {name}: delta_AUC={d['delta_auc_point']:+.4f} CI [{d['ci_low_95']:+.4f}, {d['ci_high_95']:+.4f}]")

    # STEP 5: 5-fold CV stability on WaltzDB hex
    print("Step 5: 5-fold CV stability comparison")
    cv_v1 = _cv5(waltz_y, waltz_F, _v1)
    cv_var = _cv5(waltz_y, waltz_F, _v1_GP, w_G=chosen_wG, w_P=chosen_wP)
    print(f"  v1: AUC {cv_v1['auc_mean']:.4f}+/-{cv_v1['auc_std']:.4f}, "
          f"MCC {cv_v1['mcc_mean']:.4f}+/-{cv_v1['mcc_std']:.4f}, "
          f"thr {cv_v1['threshold_mean']:.3f}+/-{cv_v1['threshold_std']:.3f}")
    print(f"  GP split: AUC {cv_var['auc_mean']:.4f}+/-{cv_var['auc_std']:.4f}, "
          f"MCC {cv_var['mcc_mean']:.4f}+/-{cv_var['mcc_std']:.4f}, "
          f"thr {cv_var['threshold_mean']:.3f}+/-{cv_var['threshold_std']:.3f}")

    # PERSIST
    out = {
        "fine_grid_results": grid_results,
        "fine_grid_top5": grid_results[:5],
        "chosen_wG": chosen_wG,
        "chosen_wP": chosen_wP,
        "stacking_trials": stack_results,
        "threshold_table": threshold_table,
        "paired_bootstrap_vs_v1": delta_table,
        "cv5_v1_baseline": cv_v1,
        "cv5_GP_split": cv_var,
    }
    out_json = PHASE3_OUT / "finetune_results.json"
    with open(out_json, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n  results: {out_json}")

    # MD writeup
    md = ["# PMAS Phase 3 Track 3 — fine-grid + threshold recalibration\n"]
    md.append("Date: 2026-04-25\n")
    md.append(f"Selected variant: amyloid_v1 with G/P split, w_G={chosen_wG}, w_P={chosen_wP}\n")

    md.append("## Fine grid (top 10) joint hex+pool delta\n")
    md.append("| w_G | w_P | hex AUC | hex delta | pool AUC | pool delta | joint |")
    md.append("|---:|---:|---:|---:|---:|---:|---:|")
    for r in grid_results[:10]:
        md.append(f"| {r['w_G']:.2f} | {r['w_P']:.2f} | {r['hex_auc']:.4f} | "
                  f"{r['hex_delta']:+.4f} | {r['pool_auc']:.4f} | {r['pool_delta']:+.4f} | "
                  f"{r['joint_score']:+.4f} |")
    md.append("\n")

    md.append("## Stacking trials (chosen GP split + extra terms)\n")
    md.append("| variant | hex AUC | pool AUC |")
    md.append("|---|---:|---:|")
    for r in stack_results:
        h = r.get("hex_auc"); h_str = f"{h:.4f}" if h else "n/a"
        md.append(f"| {r['variant']} | {h_str} | {r['pool_auc']:.4f} |")
    md.append("\n")

    md.append("## Recalibrated thresholds (chosen variant)\n")
    md.append("| dataset | n | AUC | MCC | F1 | Youden thr | thr CI 95 |")
    md.append("|---|---:|---:|---:|---:|---:|---|")
    for name, t in threshold_table.items():
        if "metrics_at_youden" not in t:
            continue
        m = t["metrics_at_youden"]; b = t["bootstrap"]
        md.append(f"| {name} | {m['tp']+m['fn']+m['tn']+m['fp']} | {m['auc']:.4f} | "
                  f"{m['mcc']:.4f} | {m['f1']:.4f} | {m['threshold']:.3f} | "
                  f"[{b['threshold_low_95']:.2f}, {b['threshold_high_95']:.2f}] |")
    md.append("\n")

    md.append("## Paired-bootstrap delta AUC vs v0.3 v1\n")
    md.append("| dataset | delta point | CI 95 |")
    md.append("|---|---:|---|")
    for name, d in delta_table.items():
        md.append(f"| {name} | {d['delta_auc_point']:+.4f} | "
                  f"[{d['ci_low_95']:+.4f}, {d['ci_high_95']:+.4f}] |")
    md.append("\n")

    md.append("## 5-fold CV stability on WaltzDB hex\n")
    md.append(f"- v1 baseline:  AUC {cv_v1['auc_mean']:.4f}+/-{cv_v1['auc_std']:.4f}; "
              f"MCC {cv_v1['mcc_mean']:.4f}+/-{cv_v1['mcc_std']:.4f}; "
              f"thr {cv_v1['threshold_mean']:.3f}+/-{cv_v1['threshold_std']:.3f}")
    md.append(f"- GP split:     AUC {cv_var['auc_mean']:.4f}+/-{cv_var['auc_std']:.4f}; "
              f"MCC {cv_var['mcc_mean']:.4f}+/-{cv_var['mcc_std']:.4f}; "
              f"thr {cv_var['threshold_mean']:.3f}+/-{cv_var['threshold_std']:.3f}\n")

    out_md = PHASE3_OUT / "PHASE3_FINETUNE.md"
    out_md.write_text("\n".join(md) + "\n")
    print(f"  writeup: {out_md}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
