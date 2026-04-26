"""
PMAS Phase 3 Track 2 — length-extended score variants.

Hypothesis: amyloid_v1 hits an information ceiling on hex peptides
(0.85 AUC) because the score is a 4-feature bulk score over a 6-residue
window. Longer peptides lose discriminative power because the bulk
average dilutes the aggregation-prone core. Standard amyloid predictors
(TANGO, PASTA, AggreScan, ...) address this with a sliding-window
approach.

This module tests four families of length-aware score functions on
CPAD 2.0 L=7-10 plus the M6 reference set:

  V_max_hex:     max over hex windows of amyloid_v1
  V_mean_hex:    mean over hex windows of amyloid_v1
  V_lse_hex:     log-sum-exp over hex windows (smooth-max)
  V_topk_hex:    average of top-k hex windows (k=2 or 3)

Also tested as bulk-feature additions on top of v1:
  V_dimer:       v1 + a small lift per V-V / I-I / V-I dimer
  V_NQ_lift:     v1 + a small lift per N or Q (polar amyloid rescue)
  V_pos_weighted: position-weighted beta (interior weighted up)

For each variant, evaluates AUC and Youden-J optimal metrics on:
  - WaltzDB 2.0 hex (must not regress)
  - iAmyP test split (apples-to-apples with AggBERT)
  - CPAD 2.0 length 7, 8, 9, 10 (each individually + pooled)
  - M6 reference (separation must hold)

Outputs:
  results/phase3/length_extended_trials.json
  results/phase3/PHASE3_LENGTH.md
"""

from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    f1_score,
    matthews_corrcoef,
    roc_auc_score,
    roc_curve,
)

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from tools.score_engine import load_parameters

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_ROOT = REPO_ROOT / "data" / "benchmarks"
PHASE3_OUT = REPO_ROOT / "results" / "phase3"
PHASE3_OUT.mkdir(parents=True, exist_ok=True)

ALIPHATIC = set("VILA")
AROMATIC = set("FYW")
POLAR_NQ = set("NQ")


# ---- score primitives ----

def _bulk_v1_score(seq: str, residues: dict, interior_margin: int = 2,
                    w_G: float = 1.0, w_P: float = 1.0) -> float:
    """v0.3 amyloid_v1 with optional G/P split applied to the
    turn-breaker term. w_G=w_P=1.0 reproduces v0.3 exactly."""
    L = len(seq)
    beta = sum(residues[r]["beta_propensity"] for r in seq) / L
    hydro = sum(residues[r]["hydrophobicity"] for r in seq) / L
    f_charged = sum(1 for r in seq if abs(residues[r]["charge_pH7"]) >= 0.5) / L
    if L > 2 * interior_margin:
        interior = seq[interior_margin:L - interior_margin]
        nI = max(1, len(interior))
        f_G_int = sum(1 for r in interior if r == "G") / nI
        f_P_int = sum(1 for r in interior if r == "P") / nI
    else:
        f_G_int = 0.0
        f_P_int = 0.0
    pen_tb = max(0.0, 1.0 - w_G * f_G_int - w_P * f_P_int)
    return beta * hydro * (1.0 - f_charged) * pen_tb


def _hex_windows(seq: str, w: int = 6) -> list[str]:
    L = len(seq)
    if L < w:
        return [seq]  # treat short sequences as a single window
    return [seq[i:i + w] for i in range(L - w + 1)]


# ---- variant score functions ----

def V_v1(seq: str, residues: dict) -> float:
    return _bulk_v1_score(seq, residues, w_G=1.0, w_P=1.0)


def V_v1_GP_split(seq: str, residues: dict, w_G: float = 0.5, w_P: float = 1.0) -> float:
    return _bulk_v1_score(seq, residues, w_G=w_G, w_P=w_P)


def V_max_hex(seq: str, residues: dict, w: int = 6,
              w_G: float = 1.0, w_P: float = 1.0) -> float:
    """Max over hex windows."""
    if len(seq) <= w:
        return _bulk_v1_score(seq, residues, w_G=w_G, w_P=w_P)
    return max(_bulk_v1_score(s, residues, w_G=w_G, w_P=w_P)
               for s in _hex_windows(seq, w))


def V_mean_hex(seq: str, residues: dict, w: int = 6,
               w_G: float = 1.0, w_P: float = 1.0) -> float:
    if len(seq) <= w:
        return _bulk_v1_score(seq, residues, w_G=w_G, w_P=w_P)
    ws = [_bulk_v1_score(s, residues, w_G=w_G, w_P=w_P)
          for s in _hex_windows(seq, w)]
    return sum(ws) / len(ws)


def V_topk_hex(seq: str, residues: dict, w: int = 6, k: int = 2,
               w_G: float = 1.0, w_P: float = 1.0) -> float:
    """Average of top-k hex windows. k=1 -> max."""
    if len(seq) <= w:
        return _bulk_v1_score(seq, residues, w_G=w_G, w_P=w_P)
    ws = sorted([_bulk_v1_score(s, residues, w_G=w_G, w_P=w_P)
                 for s in _hex_windows(seq, w)], reverse=True)
    use = ws[:max(1, min(k, len(ws)))]
    return sum(use) / len(use)


def V_lse_hex(seq: str, residues: dict, w: int = 6, beta: float = 2.0,
              w_G: float = 1.0, w_P: float = 1.0) -> float:
    """Log-sum-exp soft-max over hex windows. beta controls sharpness;
    beta -> infinity gives plain max."""
    if len(seq) <= w:
        return _bulk_v1_score(seq, residues, w_G=w_G, w_P=w_P)
    ws = [_bulk_v1_score(s, residues, w_G=w_G, w_P=w_P)
          for s in _hex_windows(seq, w)]
    return (1.0 / beta) * math.log(sum(math.exp(beta * x) for x in ws))


def V_dimer_lift(seq: str, residues: dict, mu: float = 0.05) -> float:
    """v1 plus mu * count(VV|II|VI|IV|LL) per length unit."""
    base = _bulk_v1_score(seq, residues)
    L = len(seq)
    if L < 2:
        return base
    n_dimer = sum(1 for i in range(L - 1)
                  if (seq[i] in ALIPHATIC and seq[i + 1] in ALIPHATIC))
    return base * (1.0 + mu * n_dimer / max(1, L - 1))


def V_NQ_lift(seq: str, residues: dict, rho: float = 1.0) -> float:
    """v1 plus rho * (f_NQ above 0.5)."""
    base = _bulk_v1_score(seq, residues)
    L = len(seq)
    f_NQ = sum(1 for r in seq if r in POLAR_NQ) / L
    return base * (1.0 + rho * max(0.0, f_NQ - 0.5))


def V_pos_weighted(seq: str, residues: dict,
                    interior_weight: float = 1.0,
                    terminal_weight: float = 0.5) -> float:
    """Beta-propensity weighted by position. Terminals reduced.
    Hydrophobicity, charge, turn-breaker keep their v1 forms."""
    L = len(seq)
    weights = np.array(
        [terminal_weight if (i == 0 or i == L - 1) else interior_weight
         for i in range(L)]
    )
    weights = weights / weights.sum() * L  # normalize so mean weight = 1
    beta_w = np.array([residues[r]["beta_propensity"] for r in seq])
    beta = float((weights * beta_w).mean())
    hydro = sum(residues[r]["hydrophobicity"] for r in seq) / L
    f_charged = sum(1 for r in seq if abs(residues[r]["charge_pH7"]) >= 0.5) / L
    if L > 4:
        interior = seq[2:L - 2]
        f_tb = sum(1 for r in interior if residues[r]["turn_breaker"]) / max(1, len(interior))
    else:
        f_tb = 0.0
    return beta * hydro * (1 - f_charged) * (1 - f_tb)


# ---- evaluation helpers ----

def _load_dataset(name: str) -> list[dict]:
    csv_path = DATA_ROOT / name / "processed" / f"{name}.csv"
    out = []
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            row["label"] = int(row["label"])
            row["length"] = int(row["length"])
            out.append(row)
    return out


def _score_all(records: list[dict], score_fn, residues, **kwargs) -> tuple:
    seqs = [r["sequence"] for r in records]
    y_true = np.array([r["label"] for r in records])
    scores = np.array([score_fn(s, residues, **kwargs) for s in seqs])
    return seqs, scores, y_true


def _youden_threshold(y_true, y_score):
    fpr, tpr, thr = roc_curve(y_true, y_score)
    j = tpr - fpr
    best = int(np.argmax(j))
    return float(thr[best]), float(j[best])


def _eval_block(scores, y_true, thr=None) -> dict:
    if y_true.sum() == 0 or y_true.sum() == len(y_true):
        return {"n": int(len(y_true)), "n_pos": int(y_true.sum()),
                "n_neg": int(len(y_true) - y_true.sum()),
                "auc": None, "note": "single-class"}
    auc = float(roc_auc_score(y_true, scores))
    if thr is None:
        thr, _ = _youden_threshold(y_true, scores)
    pred = (scores >= thr).astype(int)
    tp = int(((pred == 1) & (y_true == 1)).sum())
    fp = int(((pred == 1) & (y_true == 0)).sum())
    tn = int(((pred == 0) & (y_true == 0)).sum())
    fn = int(((pred == 0) & (y_true == 1)).sum())
    return {
        "n": int(len(y_true)),
        "n_pos": int(y_true.sum()),
        "n_neg": int(len(y_true) - y_true.sum()),
        "threshold": thr,
        "auc": auc,
        "mcc": float(matthews_corrcoef(y_true, pred)),
        "f1": float(f1_score(y_true, pred, zero_division=0)),
        "balanced_accuracy": float(balanced_accuracy_score(y_true, pred)),
        "accuracy": float(accuracy_score(y_true, pred)),
        "tp": tp, "fp": fp, "tn": tn, "fn": fn,
        "sensitivity": tp / (tp + fn) if (tp + fn) else 0.0,
        "specificity": tn / (tn + fp) if (tn + fp) else 0.0,
    }


def _bootstrap_auc_delta(y_true, score_a, score_b, n_boot=1000, seed=42):
    rng = np.random.default_rng(seed)
    N = len(y_true)
    deltas = np.empty(n_boot)
    for b in range(n_boot):
        ix = rng.integers(0, N, size=N)
        yt = y_true[ix]
        if yt.sum() == 0 or yt.sum() == N:
            deltas[b] = 0.0
            continue
        deltas[b] = roc_auc_score(yt, score_a[ix]) - roc_auc_score(yt, score_b[ix])
    return {
        "delta_auc_point": float(roc_auc_score(y_true, score_a) - roc_auc_score(y_true, score_b)),
        "delta_auc_mean": float(deltas.mean()),
        "ci_low_95": float(np.quantile(deltas, 0.025)),
        "ci_high_95": float(np.quantile(deltas, 0.975)),
    }


# ---- main ----

REFERENCE_AMYLOIDS = [
    ("KLVFFAE", "Abeta(16-22)"),
    ("GSNKGAIIGLM", "Abeta(25-35)"),
    ("NFGAILSS", "IAPP(22-28)"),
    ("YTIAALLSPYS", "TTR(105-115)"),
    ("FVNQHLCGSH", "Insulin B(1-10)"),
    ("KTNMKHMAGAAAAGAVVGGLG", "PrP(106-126)"),
    ("AAAAAAAAAA", "PolyA10"),
]
REFERENCE_CONTROLS = [
    ("AEAAAKAEAAAKA", "Helix-AEAAAKA"),
    ("GPGPGPGPGP", "Polar-GP"),
    ("KEKEKEKEKE", "Charged-KE"),
]

VARIANT_GRID = [
    ("v0.3_v1", V_v1, {}),
    ("v0.3_v1_GP_split", V_v1_GP_split, {"w_G": 0.5, "w_P": 1.0}),
    ("max_hex", V_max_hex, {}),
    ("max_hex_GP_split", V_max_hex, {"w_G": 0.5, "w_P": 1.0}),
    ("mean_hex", V_mean_hex, {}),
    ("mean_hex_GP_split", V_mean_hex, {"w_G": 0.5, "w_P": 1.0}),
    ("topk2_hex", V_topk_hex, {"k": 2}),
    ("topk2_hex_GP_split", V_topk_hex, {"k": 2, "w_G": 0.5, "w_P": 1.0}),
    ("topk3_hex", V_topk_hex, {"k": 3}),
    ("lse_hex_b2", V_lse_hex, {"beta": 2.0}),
    ("lse_hex_b5", V_lse_hex, {"beta": 5.0}),
    ("dimer_lift_mu0.05", V_dimer_lift, {"mu": 0.05}),
    ("dimer_lift_mu0.1", V_dimer_lift, {"mu": 0.1}),
    ("NQ_lift_rho1.0", V_NQ_lift, {"rho": 1.0}),
    ("pos_weighted_t0.5", V_pos_weighted, {"terminal_weight": 0.5}),
    ("pos_weighted_t0.25", V_pos_weighted, {"terminal_weight": 0.25}),
]


def main() -> int:
    print("=== PMAS Phase 3 Track 2: length-extended trials ===")
    params = load_parameters()
    residues = params["residues"]

    # Load all benchmarks
    benchmarks = {}
    for name in ["waltzdb_v2", "iamyp_test_waltzdb",
                 "cpad_v2_7aa", "cpad_v2_8aa",
                 "cpad_v2_9aa", "cpad_v2_10aa"]:
        try:
            benchmarks[name] = _load_dataset(name)
            print(f"  {name}: n={len(benchmarks[name])}")
        except FileNotFoundError:
            print(f"  {name}: missing")

    # Pooled CPAD 7-10
    cpad_pool = []
    for k in ["cpad_v2_7aa", "cpad_v2_8aa", "cpad_v2_9aa", "cpad_v2_10aa"]:
        if k in benchmarks:
            cpad_pool.extend(benchmarks[k])
    benchmarks["cpad_v2_pool"] = cpad_pool
    print(f"  cpad_v2_pool: n={len(cpad_pool)}")

    # Score every variant on every benchmark
    out = {"variants": {}}
    v1_cache = {}  # for paired bootstrap
    for variant_name, fn, kw in VARIANT_GRID:
        print(f"  evaluating {variant_name}")
        per_dataset = {}
        for ds_name, recs in benchmarks.items():
            seqs, scores, y_true = _score_all(recs, fn, residues, **kw)
            per_dataset[ds_name] = {
                "scores_summary": {
                    "min": float(scores.min()), "max": float(scores.max()),
                    "mean_pos": float(scores[y_true == 1].mean()) if y_true.sum() else None,
                    "mean_neg": float(scores[y_true == 0].mean()) if (y_true == 0).sum() else None,
                },
                "metrics_at_youden": _eval_block(scores, y_true),
            }
            # store v1 baseline scores for pairwise bootstrap
            if variant_name == "v0.3_v1":
                v1_cache[ds_name] = (scores, y_true)
        out["variants"][variant_name] = {"by_dataset": per_dataset, "kwargs": kw}

    # M6 reference separation check
    print("  M6 reference separation check")
    m6_check = {}
    amy_seqs = [s for s, _ in REFERENCE_AMYLOIDS]
    ctrl_seqs = [s for s, _ in REFERENCE_CONTROLS]
    for variant_name, fn, kw in VARIANT_GRID:
        amy_scores = [fn(s, residues, **kw) for s in amy_seqs]
        ctrl_scores = [fn(s, residues, **kw) for s in ctrl_seqs]
        sep = min(amy_scores) - max(ctrl_scores)
        m6_check[variant_name] = {
            "min_amyloid": float(min(amy_scores)),
            "max_control": float(max(ctrl_scores)),
            "separation": float(sep),
            "amyloid_scores": [round(s, 4) for s in amy_scores],
            "control_scores": [round(s, 4) for s in ctrl_scores],
            "preserves_separation": bool(sep > 0),
        }
    out["m6_separation"] = m6_check

    # Paired bootstrap for top variants on key datasets
    print("  paired bootstrap deltas vs v0.3_v1 on each dataset")
    boot_block = {}
    for variant_name, _, _ in VARIANT_GRID:
        if variant_name == "v0.3_v1":
            continue
        boot_block[variant_name] = {}
        for ds_name, (v1_scores, y_true) in v1_cache.items():
            # We need this variant's scores to compare. Recompute.
            fn, kw = next((f, k) for n, f, k in VARIANT_GRID if n == variant_name)
            recs = benchmarks[ds_name]
            seqs, var_scores, y2 = _score_all(recs, fn, residues, **kw)
            assert (y2 == y_true).all()
            if y_true.sum() == 0 or y_true.sum() == len(y_true):
                boot_block[variant_name][ds_name] = None
            else:
                boot_block[variant_name][ds_name] = _bootstrap_auc_delta(
                    y_true, var_scores, v1_scores, n_boot=1000)
    out["paired_bootstrap_vs_v1"] = boot_block

    out_json = PHASE3_OUT / "length_extended_trials.json"
    with open(out_json, "w") as f:
        json.dump(out, f, indent=2)
    print(f"  results: {out_json}")

    # Markdown writeup
    md_lines = ["# PMAS Phase 3 Track 2 — length-extended score trials\n"]
    md_lines.append("Date: 2026-04-25")
    md_lines.append("Benchmarks: WaltzDB 2.0 hex, iAmyP test split, CPAD 2.0 L=7,8,9,10\n")

    md_lines.append("## AUC by variant by benchmark\n")
    keys = ["waltzdb_v2", "iamyp_test_waltzdb",
            "cpad_v2_7aa", "cpad_v2_8aa", "cpad_v2_9aa", "cpad_v2_10aa",
            "cpad_v2_pool"]
    md_lines.append("| variant | " + " | ".join(keys) + " |")
    md_lines.append("|---|" + "|".join(["---:"] * len(keys)) + "|")
    for variant_name, fn, kw in VARIANT_GRID:
        row = [variant_name]
        for k in keys:
            m = out["variants"][variant_name]["by_dataset"][k]["metrics_at_youden"]
            if m.get("auc") is None:
                row.append("n/a")
            else:
                row.append(f"{m['auc']:.4f}")
        md_lines.append("| " + " | ".join(row) + " |")
    md_lines.append("")

    md_lines.append("## Headline lifts vs v0.3 baseline\n")
    md_lines.append("| variant | hex AUC delta | iAmyP delta | L=7 delta | L=8 delta | L=9 delta | L=10 delta | M6 sep |")
    md_lines.append("|---|---:|---:|---:|---:|---:|---:|---:|")
    base = {k: out["variants"]["v0.3_v1"]["by_dataset"][k]["metrics_at_youden"]["auc"]
            for k in keys}
    for variant_name, fn, kw in VARIANT_GRID:
        if variant_name == "v0.3_v1":
            continue
        row = [variant_name]
        for k in ["waltzdb_v2", "iamyp_test_waltzdb",
                  "cpad_v2_7aa", "cpad_v2_8aa", "cpad_v2_9aa", "cpad_v2_10aa"]:
            cur = out["variants"][variant_name]["by_dataset"][k]["metrics_at_youden"]["auc"]
            if cur is None or base[k] is None:
                row.append("n/a")
            else:
                d = cur - base[k]
                row.append(f"{d:+.4f}")
        sep = out["m6_separation"][variant_name]["separation"]
        row.append(f"{sep:+.3f}")
        md_lines.append("| " + " | ".join(row) + " |")
    md_lines.append("")

    md_lines.append("## L=10 detail (CPAD 2.0, n=133, 34 pos / 99 neg) — the bottleneck\n")
    md_lines.append("| variant | AUC | MCC | F1 | sens | spec | thr |")
    md_lines.append("|---|---:|---:|---:|---:|---:|---:|")
    for variant_name, fn, kw in VARIANT_GRID:
        m = out["variants"][variant_name]["by_dataset"]["cpad_v2_10aa"]["metrics_at_youden"]
        if m.get("auc") is None:
            continue
        md_lines.append(
            f"| {variant_name} | {m['auc']:.4f} | {m['mcc']:.4f} | {m['f1']:.4f} | "
            f"{m['sensitivity']:.4f} | {m['specificity']:.4f} | {m['threshold']:.3f} |"
        )
    md_lines.append("")

    md_lines.append("## CPAD pool (L=7-10 combined, n=242)\n")
    md_lines.append("| variant | AUC | MCC | F1 | thr | bootstrap delta vs v1 (point) | CI 95 |")
    md_lines.append("|---|---:|---:|---:|---:|---:|---|")
    for variant_name, fn, kw in VARIANT_GRID:
        m = out["variants"][variant_name]["by_dataset"]["cpad_v2_pool"]["metrics_at_youden"]
        if m.get("auc") is None:
            continue
        if variant_name == "v0.3_v1":
            md_lines.append(
                f"| {variant_name} | {m['auc']:.4f} | {m['mcc']:.4f} | {m['f1']:.4f} | "
                f"{m['threshold']:.3f} | (baseline) | |"
            )
        else:
            b = out["paired_bootstrap_vs_v1"][variant_name].get("cpad_v2_pool")
            if b:
                md_lines.append(
                    f"| {variant_name} | {m['auc']:.4f} | {m['mcc']:.4f} | {m['f1']:.4f} | "
                    f"{m['threshold']:.3f} | {b['delta_auc_point']:+.4f} | "
                    f"[{b['ci_low_95']:+.4f}, {b['ci_high_95']:+.4f}] |"
                )
    md_lines.append("")

    md_lines.append("## M6 reference separation\n")
    md_lines.append("| variant | min amyloid | max control | separation | preserves |")
    md_lines.append("|---|---:|---:|---:|:---:|")
    for variant_name, _, _ in VARIANT_GRID:
        s = out["m6_separation"][variant_name]
        md_lines.append(
            f"| {variant_name} | {s['min_amyloid']:.4f} | {s['max_control']:.4f} | "
            f"{s['separation']:.4f} | {'YES' if s['preserves_separation'] else 'NO'} |"
        )
    md_lines.append("")

    out_md = PHASE3_OUT / "PHASE3_LENGTH.md"
    out_md.write_text("\n".join(md_lines) + "\n")
    print(f"  writeup: {out_md}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
