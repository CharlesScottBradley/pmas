"""
PMAS Phase 3 — failure analysis + variant score-function trials.

Two halves:

PART 1.  FN / FP root-cause classification.

Loads WaltzDB 2.0 scores.csv, identifies false negatives and false
positives at the v0.3 hex Youden threshold (1.987), classifies each by
residue-composition sub-pattern (interior G vs interior P, high
charge, aliphatic-rich, aromatic-rich, dipeptide repeats, polar-rich),
and produces a per-row CSV plus an aggregate summary.

PART 2.  Variant score function trials.

Tests four families of small modifications to amyloid_v1, each with a
small grid of free parameters:

  Family A (charge term):
    A1   charge exponent k:       (1 - fc)^k                  k in 0.5..1.5
    A2   charge cap c_thresh:     (1 - max(0, fc - c_thresh))   c_thresh 0..0.33

  Family B (turn-breaker term):
    B1   turn-breaker exponent t: (1 - ftb)^t                t 0.5..1.5
    B2   G/P split:               max(0, 1 - w_G f_G_int - w_P f_P_int)
                                  grid w_G,w_P in {0.0..1.0}

  Family C (FP suppression):
    C1   aliphatic-dimer penalty: extra factor (1 - lambda * f_aliph_dimer)
                                  lambda in {0..0.3}

  Family D (FN rescue):
    D1   polar (N+Q) bonus:       extra factor (1 + rho * max(0, f_NQ - 0.5))
                                  rho in {0..1.5}

  Family E:
    Combine the best parameter from each family if any individual lift
    is significant (paired-bootstrap delta AUC > 0 with p < 0.05).

Per variant, computes:
  - AUC over WaltzDB 2.0 (n=1416 hex)
  - Youden-J optimal threshold + MCC, F1, BAcc at that threshold
  - Paired-bootstrap delta AUC vs amyloid_v1 (1000 resamples)
  - FN reduction count vs v0.3 at each variant's own Youden threshold
  - FP reduction count vs v0.3
  - L=7-10 AUC on CPAD 2.0 (each length individually, plus pooled)

Outputs:
  results/phase3/failure_inventory.csv     per FN/FP row classification
  results/phase3/variant_trials.json       all variant trial metrics
  results/phase3/PHASE3_FAILURE.md         human-readable writeup
"""

from __future__ import annotations

import csv
import json
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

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
RESULTS_ROOT = REPO_ROOT / "results"
PHASE3_OUT = RESULTS_ROOT / "phase3"
PHASE3_OUT.mkdir(parents=True, exist_ok=True)

WALTZDB_HEX_THRESHOLD = 1.987

ALIPHATIC = set("VILA")
AROMATIC = set("FYW")
POLAR_NQ = set("NQ")
POLAR_BROAD = set("NQST")
CHARGED = set("DEKR")  # charge_pH7 absolute >= 0.5


# ---- shared helpers ----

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


def _residue_arrays(params: dict) -> dict[str, np.ndarray]:
    """Vectorize residue lookups for fast batch scoring."""
    aa_order = "ACDEFGHIKLMNPQRSTVWY"
    aa_to_idx = {a: i for i, a in enumerate(aa_order)}
    beta = np.array([params["residues"][a]["beta_propensity"] for a in aa_order])
    hydro = np.array([params["residues"][a]["hydrophobicity"] for a in aa_order])
    charge = np.array([abs(params["residues"][a]["charge_pH7"]) for a in aa_order])
    is_charged = (charge >= 0.5).astype(float)
    is_tb = np.array([1.0 if params["residues"][a]["turn_breaker"] else 0.0
                      for a in aa_order])
    is_G = np.array([1.0 if a == "G" else 0.0 for a in aa_order])
    is_P = np.array([1.0 if a == "P" else 0.0 for a in aa_order])
    is_aliph = np.array([1.0 if a in ALIPHATIC else 0.0 for a in aa_order])
    is_aromatic = np.array([1.0 if a in AROMATIC else 0.0 for a in aa_order])
    is_NQ = np.array([1.0 if a in POLAR_NQ else 0.0 for a in aa_order])
    return {
        "aa_to_idx": aa_to_idx,
        "beta": beta, "hydro": hydro,
        "is_charged": is_charged, "is_tb": is_tb,
        "is_G": is_G, "is_P": is_P,
        "is_aliph": is_aliph, "is_aromatic": is_aromatic,
        "is_NQ": is_NQ,
    }


def _seq_to_indices(seqs: list[str], aa_to_idx: dict) -> list[np.ndarray]:
    return [np.array([aa_to_idx[a] for a in s], dtype=int) for s in seqs]


def _compute_features(seqs_idx: list[np.ndarray], R: dict, interior_margin: int = 2):
    """Compute the bulk features needed by every variant. Returns
    parallel arrays of shape (N,)."""
    N = len(seqs_idx)
    beta_mean = np.zeros(N); hydro_mean = np.zeros(N)
    f_charged = np.zeros(N); f_tb = np.zeros(N)
    f_G_int = np.zeros(N); f_P_int = np.zeros(N)
    f_aliph_dimer = np.zeros(N); f_aromatic_dimer = np.zeros(N)
    f_NQ = np.zeros(N); f_polar_broad = np.zeros(N)

    for i, idx in enumerate(seqs_idx):
        L = len(idx)
        beta_mean[i] = R["beta"][idx].mean()
        hydro_mean[i] = R["hydro"][idx].mean()
        f_charged[i] = R["is_charged"][idx].mean()
        f_NQ[i] = R["is_NQ"][idx].mean()
        # polar broad uses NQST; precompute on the fly
        # interior region
        if L > 2 * interior_margin:
            interior = idx[interior_margin:L - interior_margin]
            f_tb[i] = R["is_tb"][interior].mean() if len(interior) else 0.0
            f_G_int[i] = R["is_G"][interior].mean() if len(interior) else 0.0
            f_P_int[i] = R["is_P"][interior].mean() if len(interior) else 0.0
        # dimer counts (positions i, i+1 both aliphatic / aromatic)
        if L >= 2:
            aliph = R["is_aliph"][idx]
            aromatic = R["is_aromatic"][idx]
            f_aliph_dimer[i] = (aliph[:-1] * aliph[1:]).sum() / (L - 1)
            f_aromatic_dimer[i] = (aromatic[:-1] * aromatic[1:]).sum() / (L - 1)
    return {
        "beta": beta_mean, "hydro": hydro_mean,
        "f_charged": f_charged, "f_tb": f_tb,
        "f_G_int": f_G_int, "f_P_int": f_P_int,
        "f_aliph_dimer": f_aliph_dimer,
        "f_aromatic_dimer": f_aromatic_dimer,
        "f_NQ": f_NQ,
    }


# ---- variant score functions (vectorized over feature arrays) ----

def variant_v1(F: dict) -> np.ndarray:
    return F["beta"] * F["hydro"] * (1 - F["f_charged"]) * (1 - F["f_tb"])


def variant_A1(F: dict, k: float) -> np.ndarray:
    """Charge exponent."""
    return F["beta"] * F["hydro"] * np.power(1 - F["f_charged"], k) * (1 - F["f_tb"])


def variant_A2(F: dict, c_thresh: float) -> np.ndarray:
    """Hard charge cap."""
    eff = np.maximum(0.0, F["f_charged"] - c_thresh)
    return F["beta"] * F["hydro"] * (1 - eff) * (1 - F["f_tb"])


def variant_B1(F: dict, t: float) -> np.ndarray:
    """Turn-breaker exponent."""
    return F["beta"] * F["hydro"] * (1 - F["f_charged"]) * np.power(1 - F["f_tb"], t)


def variant_B2(F: dict, w_G: float, w_P: float) -> np.ndarray:
    """G/P split with weights."""
    pen = np.maximum(0.0, 1.0 - w_G * F["f_G_int"] - w_P * F["f_P_int"])
    return F["beta"] * F["hydro"] * (1 - F["f_charged"]) * pen


def variant_C1(F: dict, lam: float) -> np.ndarray:
    """Aliphatic dimer penalty (FP suppression)."""
    return (F["beta"] * F["hydro"] * (1 - F["f_charged"]) * (1 - F["f_tb"]) *
            np.maximum(0.0, 1 - lam * F["f_aliph_dimer"]))


def variant_D1(F: dict, rho: float) -> np.ndarray:
    """N+Q polar bonus when f_NQ >= 0.5 (FN rescue)."""
    bonus = 1.0 + rho * np.maximum(0.0, F["f_NQ"] - 0.5)
    return F["beta"] * F["hydro"] * (1 - F["f_charged"]) * (1 - F["f_tb"]) * bonus


# ---- evaluation utilities ----

def _youden_threshold(y_true: np.ndarray, y_score: np.ndarray) -> tuple[float, float]:
    """Return (threshold, J) at Youden-J optimum."""
    fpr, tpr, thr = roc_curve(y_true, y_score)
    j = tpr - fpr
    best = int(np.argmax(j))
    return float(thr[best]), float(j[best])


def _metrics_at(y_true: np.ndarray, y_score: np.ndarray, threshold: float) -> dict:
    y_pred = (y_score >= threshold).astype(int)
    auc = float(roc_auc_score(y_true, y_score))
    mcc = float(matthews_corrcoef(y_true, y_pred))
    f1 = float(f1_score(y_true, y_pred, zero_division=0))
    acc = float(accuracy_score(y_true, y_pred))
    bacc = float(balanced_accuracy_score(y_true, y_pred))
    tp = int(((y_pred == 1) & (y_true == 1)).sum())
    fp = int(((y_pred == 1) & (y_true == 0)).sum())
    tn = int(((y_pred == 0) & (y_true == 0)).sum())
    fn = int(((y_pred == 0) & (y_true == 1)).sum())
    sens = tp / (tp + fn) if (tp + fn) else 0.0
    spec = tn / (tn + fp) if (tn + fp) else 0.0
    prec = tp / (tp + fp) if (tp + fp) else 0.0
    return {
        "threshold": threshold, "auc": auc, "mcc": mcc, "f1": f1,
        "accuracy": acc, "balanced_accuracy": bacc,
        "sensitivity": sens, "specificity": spec, "precision": prec,
        "tp": tp, "fp": fp, "tn": tn, "fn": fn,
    }


def _paired_bootstrap_auc_delta(y_true: np.ndarray, y_score_a: np.ndarray,
                                y_score_b: np.ndarray, n_boot: int = 1000,
                                seed: int = 42) -> dict:
    """Paired bootstrap on AUC delta = AUC(a) - AUC(b)."""
    rng = np.random.default_rng(seed)
    N = len(y_true)
    deltas = np.empty(n_boot)
    for b in range(n_boot):
        ix = rng.integers(0, N, size=N)
        yt = y_true[ix]
        if yt.sum() == 0 or yt.sum() == N:
            deltas[b] = 0.0
            continue
        deltas[b] = roc_auc_score(yt, y_score_a[ix]) - roc_auc_score(yt, y_score_b[ix])
    point_a = roc_auc_score(y_true, y_score_a)
    point_b = roc_auc_score(y_true, y_score_b)
    delta_point = point_a - point_b
    p_b_over_a = float((deltas <= 0).sum() + 0.5 * (deltas == 0).sum()) / n_boot
    return {
        "delta_auc_point": float(delta_point),
        "delta_auc_mean": float(deltas.mean()),
        "ci_low_95": float(np.quantile(deltas, 0.025)),
        "ci_high_95": float(np.quantile(deltas, 0.975)),
        "p_b_geq_a": p_b_over_a,  # fraction of resamples where a NOT greater
    }


# ---- PART 1: FN / FP classification ----

def classify_failures(scored_path: Path, out_csv: Path,
                       threshold: float = WALTZDB_HEX_THRESHOLD) -> dict:
    """Walk WaltzDB scores.csv; classify each FN and FP."""
    fn_rows = []
    fp_rows = []
    fn_classes = defaultdict(int)
    fp_classes = defaultdict(int)
    with open(scored_path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            label = int(row["label"])
            score = float(row["score"])
            seq = row["sequence"]
            decision = "amyloid" if score >= threshold else "not_amyloid"
            is_fn = (label == 1) and (decision == "not_amyloid")
            is_fp = (label == 0) and (decision == "amyloid")
            if not (is_fn or is_fp):
                continue
            cls = _classify(seq)
            cls_str = "|".join(sorted(cls))
            entry = {
                "sequence": seq,
                "length": int(row["length"]),
                "label": label,
                "score": score,
                "decision": decision,
                "error_type": "FN" if is_fn else "FP",
                "f_charged": float(row["fraction_charged"]),
                "f_tb": float(row["fraction_interior_turn_breaker"]),
                "classes": cls_str,
            }
            if is_fn:
                fn_rows.append(entry)
                fn_classes[cls_str] += 1
                for c in cls:
                    fn_classes[c] += 1
            else:
                fp_rows.append(entry)
                fp_classes[cls_str] += 1
                for c in cls:
                    fp_classes[c] += 1

    # write per-row inventory
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(
            f, fieldnames=["sequence", "length", "label", "score", "decision",
                           "error_type", "f_charged", "f_tb", "classes"])
        w.writeheader()
        for r in fn_rows + fp_rows:
            w.writerow(r)

    # aggregate report
    return {
        "fn_count": len(fn_rows),
        "fp_count": len(fp_rows),
        "fn_class_counts": _topk(fn_classes, 30),
        "fp_class_counts": _topk(fp_classes, 30),
        "threshold": threshold,
    }


def _topk(d: dict, k: int = 30) -> list[tuple[str, int]]:
    return sorted(d.items(), key=lambda kv: -kv[1])[:k]


def _classify(seq: str) -> set:
    """Apply human-readable category labels to a hex sequence."""
    L = len(seq)
    interior = seq[2:L - 2] if L > 4 else ""
    f_tb = sum(1 for r in interior if r in {"G", "P"}) / max(1, len(interior)) if interior else 0
    f_G_int = sum(1 for r in interior if r == "G") / max(1, len(interior)) if interior else 0
    f_P_int = sum(1 for r in interior if r == "P") / max(1, len(interior)) if interior else 0
    f_charged = sum(1 for r in seq if r in CHARGED) / L
    n_aliph = sum(1 for r in seq if r in ALIPHATIC)
    n_aromatic = sum(1 for r in seq if r in AROMATIC)
    n_polar = sum(1 for r in seq if r in POLAR_BROAD)
    n_NQ = sum(1 for r in seq if r in POLAR_NQ)
    has_VV = any(seq[i:i + 2] == "VV" for i in range(L - 1))
    has_II = any(seq[i:i + 2] == "II" for i in range(L - 1))
    has_VI = any(seq[i:i + 2] in ("VI", "IV") for i in range(L - 1))
    has_FF = any(seq[i:i + 2] == "FF" for i in range(L - 1))
    has_LL = any(seq[i:i + 2] == "LL" for i in range(L - 1))
    has_aliph_dimer = has_VV or has_II or has_VI or has_LL
    has_aromatic_dimer = has_FF or any(seq[i:i + 2] in ("FY", "YF", "FW", "WF", "YW", "WY") for i in range(L - 1))
    classes = set()
    if f_G_int > 0 and f_P_int == 0:
        classes.add("interior_G_only")
    elif f_P_int > 0 and f_G_int == 0:
        classes.add("interior_P_only")
    elif f_G_int > 0 and f_P_int > 0:
        classes.add("interior_GP_mixed")
    else:
        classes.add("no_interior_tb")
    if f_charged >= 0.34:
        classes.add("hi_charge")
    elif f_charged >= 0.17:
        classes.add("med_charge")
    if n_aliph >= 3:
        classes.add("aliphatic_rich")
    if n_aromatic >= 2:
        classes.add("aromatic_rich")
    if n_polar >= 3:
        classes.add("polar_rich")
    if n_NQ >= 3:
        classes.add("NQ_rich")
    if has_aliph_dimer:
        classes.add("has_aliph_dimer")
    if has_aromatic_dimer:
        classes.add("has_aromatic_dimer")
    return classes


# ---- PART 2: variant trials ----

@dataclass
class VariantSpec:
    name: str
    fn: Callable
    kwargs: dict


def run_variant(name: str, scores: np.ndarray, y_true: np.ndarray,
                v1_scores: np.ndarray, F: dict, threshold_v1: float,
                n_boot: int = 1000) -> dict:
    """Compute headline metrics + paired bootstrap delta vs v1."""
    thr_var, _ = _youden_threshold(y_true, scores)
    m_var = _metrics_at(y_true, scores, thr_var)
    m_v1 = _metrics_at(y_true, v1_scores, threshold_v1)
    delta_metrics = {k: m_var[k] - m_v1[k] for k in
                     ["auc", "mcc", "f1", "balanced_accuracy",
                      "sensitivity", "specificity", "precision"]}
    boot = _paired_bootstrap_auc_delta(y_true, scores, v1_scores, n_boot=n_boot)
    # FN/FP movement
    pred_var = (scores >= thr_var).astype(int)
    pred_v1 = (v1_scores >= threshold_v1).astype(int)
    rescued_fns = int(((y_true == 1) & (pred_v1 == 0) & (pred_var == 1)).sum())
    new_fns = int(((y_true == 1) & (pred_v1 == 1) & (pred_var == 0)).sum())
    rescued_fps = int(((y_true == 0) & (pred_v1 == 1) & (pred_var == 0)).sum())
    new_fps = int(((y_true == 0) & (pred_v1 == 0) & (pred_var == 1)).sum())
    return {
        "name": name,
        "metrics": m_var,
        "delta_vs_v1": delta_metrics,
        "paired_bootstrap_auc": boot,
        "fn_movement": {
            "v1_fn_total": int(m_v1["fn"]),
            "var_fn_total": int(m_var["fn"]),
            "rescued_fns_at_youden": rescued_fns,
            "new_fns_at_youden": new_fns,
        },
        "fp_movement": {
            "v1_fp_total": int(m_v1["fp"]),
            "var_fp_total": int(m_var["fp"]),
            "rescued_fps_at_youden": rescued_fps,
            "new_fps_at_youden": new_fps,
        },
    }


def variant_grid(F: dict, y_true: np.ndarray, n_boot: int = 1000,
                 length_bins: dict = None) -> dict:
    """Run all variants. Returns per-variant metrics + paired bootstrap.
    length_bins is an optional dict mapping length -> (F_subset, y_subset)
    for per-length AUC reporting on each variant."""
    v1_scores = variant_v1(F)
    thr_v1, _ = _youden_threshold(y_true, v1_scores)
    out = {
        "v1_baseline_threshold": thr_v1,
        "v1_baseline_metrics": _metrics_at(y_true, v1_scores, thr_v1),
        "variants": [],
    }
    specs: list[VariantSpec] = []
    # Family A
    for k in [0.5, 0.6, 0.75, 0.85, 1.0, 1.25, 1.5]:
        specs.append(VariantSpec(f"A1_charge_exp_k={k}", variant_A1, {"k": k}))
    for c in [0.0, 0.05, 0.10, 0.17, 0.25, 0.33]:
        specs.append(VariantSpec(f"A2_charge_cap_c={c}", variant_A2, {"c_thresh": c}))
    # Family B
    for t in [0.5, 0.75, 1.0, 1.25, 1.5]:
        specs.append(VariantSpec(f"B1_tb_exp_t={t}", variant_B1, {"t": t}))
    for w_G in [0.0, 0.25, 0.5, 0.75, 1.0]:
        for w_P in [0.0, 0.25, 0.5, 0.75, 1.0]:
            specs.append(VariantSpec(f"B2_GP_split_wG={w_G}_wP={w_P}",
                                     variant_B2, {"w_G": w_G, "w_P": w_P}))
    # Family C
    for lam in [0.0, 0.1, 0.2, 0.3, 0.5, 1.0]:
        specs.append(VariantSpec(f"C1_aliph_dimer_lambda={lam}",
                                 variant_C1, {"lam": lam}))
    # Family D
    for rho in [0.0, 0.25, 0.5, 1.0, 1.5, 2.0]:
        specs.append(VariantSpec(f"D1_NQ_bonus_rho={rho}",
                                 variant_D1, {"rho": rho}))

    for spec in specs:
        try:
            scores = spec.fn(F, **spec.kwargs)
            r = run_variant(spec.name, scores, y_true, v1_scores, F, thr_v1,
                            n_boot=n_boot)
            # add per-length AUC if requested
            if length_bins:
                per_L = {}
                for L, (F_L, y_L) in length_bins.items():
                    s_L = spec.fn(F_L, **spec.kwargs)
                    if y_L.sum() > 0 and y_L.sum() < len(y_L):
                        per_L[str(L)] = float(roc_auc_score(y_L, s_L))
                    else:
                        per_L[str(L)] = None
                r["per_length_auc"] = per_L
            out["variants"].append(r)
        except Exception as e:
            out["variants"].append({"name": spec.name, "error": str(e)})
    return out


def family_E_combine(F: dict, y_true: np.ndarray, top_per_family: dict,
                     n_boot: int = 1000) -> dict:
    """Stack the best A + B + C + D parameters."""
    def combo(F, k=1.0, t=1.0, lam=0.0, rho=0.0,
              w_G=None, w_P=None, c_thresh=None):
        s = F["beta"] * F["hydro"]
        if c_thresh is not None:
            s *= np.maximum(0.0, 1 - np.maximum(0.0, F["f_charged"] - c_thresh))
        else:
            s *= np.power(1 - F["f_charged"], k)
        if w_G is not None and w_P is not None:
            s *= np.maximum(0.0, 1.0 - w_G * F["f_G_int"] - w_P * F["f_P_int"])
        else:
            s *= np.power(1 - F["f_tb"], t)
        if lam > 0:
            s *= np.maximum(0.0, 1 - lam * F["f_aliph_dimer"])
        if rho > 0:
            s *= 1.0 + rho * np.maximum(0.0, F["f_NQ"] - 0.5)
        return s

    v1_scores = variant_v1(F)
    thr_v1, _ = _youden_threshold(y_true, v1_scores)
    scores = combo(F, **top_per_family)
    return run_variant(f"E_combine[{top_per_family}]", scores, y_true,
                       v1_scores, F, thr_v1, n_boot=n_boot)


# ---- writeup ----

def write_phase3_md(report: dict, out_md: Path) -> None:
    lines = ["# PMAS Phase 3 — Failure analysis & variant trials\n"]
    lines.append(f"Date: 2026-04-25\n")
    lines.append("Score function under test: amyloid_v1 (current v0.3 production)")
    lines.append(f"Hex Youden threshold: {WALTZDB_HEX_THRESHOLD:.3f}")
    lines.append("Benchmark: WaltzDB 2.0 hex (n=1416)\n")

    inv = report["fn_fp_inventory"]
    lines.append("## Failure inventory\n")
    lines.append(f"- FNs: {inv['fn_count']}")
    lines.append(f"- FPs: {inv['fp_count']}\n")
    lines.append("### Top FN sub-pattern classes\n")
    lines.append("| class | count |")
    lines.append("|---|---:|")
    for cls, n in inv["fn_class_counts"][:20]:
        lines.append(f"| {cls} | {n} |")
    lines.append("\n### Top FP sub-pattern classes\n")
    lines.append("| class | count |")
    lines.append("|---|---:|")
    for cls, n in inv["fp_class_counts"][:20]:
        lines.append(f"| {cls} | {n} |")
    lines.append("")

    var = report["variant_trials"]
    lines.append("## Variant trials on WaltzDB 2.0\n")
    lines.append(f"v1 baseline AUC: {var['v1_baseline_metrics']['auc']:.4f}, "
                 f"MCC: {var['v1_baseline_metrics']['mcc']:.4f}, "
                 f"threshold: {var['v1_baseline_threshold']:.3f}\n")
    lines.append("### Top 30 variants ranked by paired-bootstrap delta AUC\n")
    ranked = sorted(
        [v for v in var["variants"] if "error" not in v],
        key=lambda v: -v["paired_bootstrap_auc"]["delta_auc_point"]
    )
    lines.append("| rank | variant | delta_AUC | CI 95 | dMCC | dF1 | rescued_FN | rescued_FP |")
    lines.append("|---:|---|---:|---|---:|---:|---:|---:|")
    for i, v in enumerate(ranked[:30]):
        boot = v["paired_bootstrap_auc"]
        ci = f"[{boot['ci_low_95']:+.4f}, {boot['ci_high_95']:+.4f}]"
        lines.append(
            f"| {i+1} | {v['name']} | {boot['delta_auc_point']:+.4f} | {ci} | "
            f"{v['delta_vs_v1']['mcc']:+.4f} | {v['delta_vs_v1']['f1']:+.4f} | "
            f"{v['fn_movement']['rescued_fns_at_youden']} | "
            f"{v['fp_movement']['rescued_fps_at_youden']} |"
        )
    lines.append("\n")

    if "family_E" in report:
        lines.append("## Family E — combined best from A/B/C/D\n")
        e = report["family_E"]
        lines.append(f"Combo: `{e['name']}`")
        lines.append(f"AUC: {e['metrics']['auc']:.4f}  MCC: {e['metrics']['mcc']:.4f}  "
                     f"F1: {e['metrics']['f1']:.4f}  thr: {e['metrics']['threshold']:.3f}")
        lines.append(f"Delta AUC vs v1 (paired bootstrap): "
                     f"{e['paired_bootstrap_auc']['delta_auc_point']:+.4f}  "
                     f"CI [{e['paired_bootstrap_auc']['ci_low_95']:+.4f}, "
                     f"{e['paired_bootstrap_auc']['ci_high_95']:+.4f}]")
        lines.append(f"Rescued FNs: {e['fn_movement']['rescued_fns_at_youden']}, "
                     f"Rescued FPs: {e['fp_movement']['rescued_fps_at_youden']}")
        lines.append("")

    if "cpad_per_length" in report:
        lines.append("## Per-length AUC on CPAD 2.0 (top variants)\n")
        lines.append("| variant | L=7 | L=8 | L=9 | L=10 |")
        lines.append("|---|---:|---:|---:|---:|")
        for row in report["cpad_per_length"]:
            lines.append(
                f"| {row['name']} | "
                f"{_fmt(row['per_length_auc'].get('7'))} | "
                f"{_fmt(row['per_length_auc'].get('8'))} | "
                f"{_fmt(row['per_length_auc'].get('9'))} | "
                f"{_fmt(row['per_length_auc'].get('10'))} |"
            )
    out_md.write_text("\n".join(lines) + "\n")


def _fmt(x):
    return "n/a" if x is None else f"{x:.4f}"


# ---- main ----

def main() -> int:
    print("=== PMAS Phase 3: failure analysis & variant trials ===")
    params = load_parameters()
    R = _residue_arrays(params)

    # PART 1: classify failures on WaltzDB 2.0
    scores_csv = RESULTS_ROOT / "waltzdb_v2" / "scores.csv"
    inv_csv = PHASE3_OUT / "failure_inventory.csv"
    inv = classify_failures(scores_csv, inv_csv, threshold=WALTZDB_HEX_THRESHOLD)
    print(f"FN={inv['fn_count']}, FP={inv['fp_count']}")
    print(f"  inventory CSV: {inv_csv}")

    # PART 2: variant trials
    print("Loading WaltzDB 2.0 dataset")
    waltz = _load_dataset("waltzdb_v2")
    seqs = [r["sequence"] for r in waltz]
    y_true = np.array([r["label"] for r in waltz])
    print(f"  n={len(seqs)}, n_pos={int(y_true.sum())}, n_neg={int((1-y_true).sum())}")
    seqs_idx = _seq_to_indices(seqs, R["aa_to_idx"])
    F = _compute_features(seqs_idx, R, interior_margin=2)

    # Per-length CPAD bins for the top variants
    print("Loading CPAD 2.0 length bins")
    length_bins = {}
    for L, name in [(7, "cpad_v2_7aa"), (8, "cpad_v2_8aa"),
                    (9, "cpad_v2_9aa"), (10, "cpad_v2_10aa")]:
        try:
            recs = _load_dataset(name)
            sL = [r["sequence"] for r in recs]
            yL = np.array([r["label"] for r in recs])
            FL = _compute_features(_seq_to_indices(sL, R["aa_to_idx"]), R,
                                   interior_margin=2)
            length_bins[L] = (FL, yL)
            print(f"  {name}: n={len(sL)}, pos={int(yL.sum())}, neg={int((1-yL).sum())}")
        except FileNotFoundError:
            pass

    print("Running variant grid (this takes a moment for paired bootstraps)")
    var_report = variant_grid(F, y_true, n_boot=1000, length_bins=length_bins)
    print(f"  v1 baseline: AUC={var_report['v1_baseline_metrics']['auc']:.4f}, "
          f"MCC={var_report['v1_baseline_metrics']['mcc']:.4f}, "
          f"thr={var_report['v1_baseline_threshold']:.3f}")
    print(f"  evaluated {len(var_report['variants'])} variants")

    # Sort by delta AUC and pick top per family for E
    by_family = defaultdict(list)
    for v in var_report["variants"]:
        if "error" in v:
            continue
        family = v["name"].split("_")[0]  # A1, A2, B1, B2, C1, D1
        by_family[family].append(v)

    top_per_family = {}
    for fam, vs in by_family.items():
        best = max(vs, key=lambda v: v["paired_bootstrap_auc"]["delta_auc_point"])
        top_per_family[fam] = best
    # Build a kwargs dict for E from the best of each family
    e_kwargs = {}
    a_best_name = top_per_family.get("A1", {}).get("name", "")
    if "_k=" in a_best_name:
        e_kwargs["k"] = float(a_best_name.split("_k=")[1])
    a2_best = top_per_family.get("A2")
    if a2_best and a2_best["paired_bootstrap_auc"]["delta_auc_point"] > 0:
        # Use cap if it beat exponent
        a1_best = top_per_family.get("A1")
        if a2_best["paired_bootstrap_auc"]["delta_auc_point"] > a1_best["paired_bootstrap_auc"]["delta_auc_point"]:
            e_kwargs.pop("k", None)
            e_kwargs["c_thresh"] = float(a2_best["name"].split("_c=")[1])
    b1_best_name = top_per_family.get("B1", {}).get("name", "")
    if "_t=" in b1_best_name:
        e_kwargs["t"] = float(b1_best_name.split("_t=")[1])
    b2_best = top_per_family.get("B2")
    if b2_best:
        b1_best = top_per_family.get("B1")
        if (b1_best is None or
            b2_best["paired_bootstrap_auc"]["delta_auc_point"] >
            b1_best["paired_bootstrap_auc"]["delta_auc_point"]):
            e_kwargs.pop("t", None)
            parts = b2_best["name"].replace("B2_GP_split_", "").split("_")
            e_kwargs["w_G"] = float(parts[0].split("=")[1])
            e_kwargs["w_P"] = float(parts[1].split("=")[1])
    c_best = top_per_family.get("C1")
    if c_best:
        e_kwargs["lam"] = float(c_best["name"].split("_lambda=")[1])
    d_best = top_per_family.get("D1")
    if d_best:
        e_kwargs["rho"] = float(d_best["name"].split("_rho=")[1])

    print(f"Family E combine kwargs: {e_kwargs}")
    fam_E = family_E_combine(F, y_true, e_kwargs, n_boot=1000)
    print(f"  E AUC: {fam_E['metrics']['auc']:.4f}, "
          f"MCC: {fam_E['metrics']['mcc']:.4f}, "
          f"delta vs v1: {fam_E['paired_bootstrap_auc']['delta_auc_point']:+.4f}")

    # Per-length CPAD AUC for top 5 (by delta_auc) plus v1
    ranked = sorted(
        [v for v in var_report["variants"] if "error" not in v],
        key=lambda v: -v["paired_bootstrap_auc"]["delta_auc_point"]
    )
    cpad_rows = []
    for v in ranked[:8]:
        if "per_length_auc" in v:
            cpad_rows.append({
                "name": v["name"],
                "per_length_auc": v["per_length_auc"],
            })
    # also add v1 baseline per-length
    v1_per_L = {}
    for L, (FL, yL) in length_bins.items():
        s = variant_v1(FL)
        if yL.sum() > 0 and yL.sum() < len(yL):
            v1_per_L[str(L)] = float(roc_auc_score(yL, s))
        else:
            v1_per_L[str(L)] = None
    cpad_rows.insert(0, {"name": "v1_baseline", "per_length_auc": v1_per_L})

    report = {
        "fn_fp_inventory": inv,
        "variant_trials": var_report,
        "family_E": fam_E,
        "family_E_kwargs": e_kwargs,
        "cpad_per_length": cpad_rows,
    }
    out_json = PHASE3_OUT / "variant_trials.json"
    with open(out_json, "w") as f:
        json.dump(report, f, indent=2)
    print(f"  variant trials: {out_json}")

    out_md = PHASE3_OUT / "PHASE3_FAILURE.md"
    write_phase3_md(report, out_md)
    print(f"  writeup: {out_md}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
