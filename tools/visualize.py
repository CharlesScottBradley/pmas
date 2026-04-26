"""
PMAS score visualization.

Renders per-residue PMAS hex-window profile plots in four modes:

  single sequence    : one line plot, hex windows above threshold shaded.
  WT vs MT overlay   : two lines plus a delta strip below.
  components mode    : score panel plus four component panels (mean beta,
                       mean hydrophobicity, fraction charged, interior G/P
                       bars).
  CSV input          : read an existing per-residue CSV (proteome_scorer
                       per-residue mode) and plot it directly.

Plus a batch mode that walks a FASTA file and drops one PNG per record.

CLI usage:

    # Single sequence
    python tools/visualize.py KLVFFAEDVGSNKGAII --output abeta.png

    # Mutation comparison (overlay WT and MT)
    python tools/visualize.py \\
        DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA \\
        --mutations E22Q --output abeta42_dutch.png

    # Component breakdown (5 panels)
    python tools/visualize.py KLVFFAEDVGSNKGAII --components \\
        --output abeta_components.png

    # Batch over a FASTA
    python tools/visualize.py --fasta canonical_amyloids.fasta \\
        --output-dir plots/

    # From an existing per-residue CSV
    python tools/visualize.py --csv canonical_amyloids/abeta42.csv \\
        --output abeta_from_csv.png

Library usage:

    from tools.visualize import plot_single_profile, plot_mutation_comparison
    plot_single_profile("DAEF...VVIA", params, "abeta.png", title="Aβ42")
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path
from typing import Iterable, Sequence

import matplotlib

matplotlib.use("Agg")  # headless, deterministic.
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tools.score_engine import (  # noqa: E402
    DEFAULT_PARAMS_PATH,
    SCORE_FN_REGISTRY,
    VALID_RESIDUES,
    _resolve_threshold,
    load_parameters,
)
from tools.proteome_scorer import (  # noqa: E402
    HEX,
    _clean_sequence,
    parse_fasta,
    sliding_hex_window,
)
from tools.structural_context import (  # noqa: E402
    CLASS_ALPHA,
    CLASS_BETA,
    CLASS_BREAK,
    CLASS_CAP,
    CLASS_EITHER,
    Z_BREAK_THRESHOLD,
    anchor_clusters,
    per_residue_classes,
    per_residue_z,
    z_breaks,
)


# Publication-friendly, colorblind-safe palette.
COLOR_WT = "#2c3e50"          # dark slate
COLOR_MT = "#c0392b"          # crimson
COLOR_THRESHOLD = "#7f8c8d"   # gray
COLOR_AMYLOID = "#e74c3c"     # red shade
COLOR_DELTA_POS = "#27ae60"   # green
COLOR_DELTA_NEG = "#3498db"   # blue
COLOR_BETA = "#8e44ad"        # purple
COLOR_HYDRO = "#16a085"       # teal
COLOR_CHARGE = "#f39c12"      # orange
COLOR_GINT = "#27ae60"        # green
COLOR_PINT = "#8e44ad"        # purple

# Structural-class palette (Chou-Fasman 1974 / Hovmöller 2002 sidecar).
COLOR_CLASS_ALPHA = "#d35400"     # pumpkin — charged + linear hydrophobic
COLOR_CLASS_BETA = "#16589b"      # steel blue — Cβ-branched + aromatic + thiol
COLOR_CLASS_CAP = "#27ae60"       # green — small polar
COLOR_CLASS_BREAK = "#7f3a8a"     # purple — chain breakers (G, P)
COLOR_CLASS_EITHER = "#1b1b1b"    # near-black — histidine

CLASS_COLOR_MAP = {
    CLASS_ALPHA: COLOR_CLASS_ALPHA,
    CLASS_BETA: COLOR_CLASS_BETA,
    CLASS_CAP: COLOR_CLASS_CAP,
    CLASS_BREAK: COLOR_CLASS_BREAK,
    CLASS_EITHER: COLOR_CLASS_EITHER,
}

# Light shade for anchor-cluster axvspan.
COLOR_ANCHOR_SHADE = "#3498db"   # peter river blue

# Z-impedance panel.
COLOR_Z_LINE = "#34495e"
COLOR_Z_BREAK = "#c0392b"


def _ensure_outdir(path) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)


def _windows_to_arrays(
    windows: Sequence[tuple[int, str, float, dict]],
) -> tuple[list[int], list[str], list[float], list[dict]]:
    if not windows:
        return [], [], [], []
    positions = [p for p, _, _, _ in windows]
    hex_seqs = [h for _, h, _, _ in windows]
    scores = [s for _, _, s, _ in windows]
    comps = [c for _, _, _, c in windows]
    return positions, hex_seqs, scores, comps


def _figsize_for_length(length: int, base_width: float = 8.0,
                       per_residue: float = 0.15,
                       max_width: float = 24.0,
                       height: float = 4.0) -> tuple[float, float]:
    """Linear x-axis scaling with caps so very long sequences stay legible."""
    width = max(base_width, min(max_width, base_width + per_residue * length))
    return width, height


def _class_colors_from_seq(sequence: str) -> dict[int, str]:
    """Return {1-indexed position: hex color} for each residue based on the
    Chou-Fasman / Cβ-branching class assignment in tools.structural_context."""
    classes = per_residue_classes(sequence)
    return {i + 1: CLASS_COLOR_MAP[c] for i, c in enumerate(classes)}


def _apply_residue_xticks(ax, sequence: str, *,
                          max_render: int = 80,
                          number_every: int = 5,
                          highlight: dict[int, str] | None = None,
                          class_colors: dict[int, str] | None = None) -> None:
    """Replace the numerical x-tick labels with per-position residue letters.

    Every `number_every`-th position also carries its 1-indexed number on
    a second line, so the reader keeps both context (residue) and address
    (position).

    For sequences longer than `max_render` the function quietly returns
    and matplotlib's default integer ticks remain.

    `highlight` maps 1-indexed position -> color name; matched positions
    are colored bold for emphasis (e.g. red for a mutation site).

    `class_colors` maps 1-indexed position -> color and applies to every
    label not already in `highlight`. The default residue tick is black
    when `class_colors` is None.
    """
    L = len(sequence)
    if L > max_render:
        return
    highlight = highlight or {}
    class_colors = class_colors or {}
    positions = list(range(1, L + 1))
    labels = []
    for i in positions:
        residue = sequence[i - 1]
        if i % number_every == 0 or i == 1 or i == L:
            labels.append(f"{residue}\n{i}")
        else:
            labels.append(residue)
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, fontsize=7, family="monospace")
    tick_labels = ax.get_xticklabels()
    for i in positions:
        if i in highlight:
            tick_labels[i - 1].set_color(highlight[i])
            tick_labels[i - 1].set_fontweight("bold")
        elif i in class_colors:
            tick_labels[i - 1].set_color(class_colors[i])


def _shade_anchor_clusters(ax, sequence: str, *,
                           min_anchors: int = 3,
                           window: int = 7,
                           alpha: float = 0.10,
                           color: str = COLOR_ANCHOR_SHADE) -> None:
    """Add a soft axvspan over each contiguous beta-anchor cluster region."""
    cluster_positions = anchor_clusters(sequence, min_anchors=min_anchors,
                                        window=window)
    if not cluster_positions:
        return
    # Convert sorted 1-indexed positions to contiguous (lo, hi) spans.
    runs: list[tuple[int, int]] = []
    cur_lo = cur_hi = cluster_positions[0]
    for p in cluster_positions[1:]:
        if p == cur_hi + 1:
            cur_hi = p
        else:
            runs.append((cur_lo, cur_hi))
            cur_lo = cur_hi = p
    runs.append((cur_lo, cur_hi))
    for lo, hi in runs:
        ax.axvspan(lo - 0.5, hi + 0.5, color=color, alpha=alpha, lw=0)


def _draw_z_impedance_panel(ax, sequence: str, *,
                            threshold: float = Z_BREAK_THRESHOLD) -> None:
    """Render the per-residue mechanical impedance Z panel.

    Plots Z(i) as a continuous line and marks impedance-mismatch break
    gaps with vertical dashed red lines at the gap centerline.
    """
    z = per_residue_z(sequence)
    positions = list(range(1, len(z) + 1))
    ax.plot(positions, z, color=COLOR_Z_LINE, lw=1.0, marker="o",
            markersize=2.4)
    breaks = z_breaks(sequence, threshold=threshold)
    for p in breaks:
        ax.axvline(p + 0.5, color=COLOR_Z_BREAK, ls="--", lw=0.9, alpha=0.75)
    ax.set_ylabel("Z impedance")
    ax.set_xlim(positions[0] - 0.5, positions[-1] + 0.5)
    ax.grid(True, alpha=0.25)
    if breaks:
        ax.text(0.99, 0.92, f"|Γ|² > {threshold:.2f} at gaps {breaks}",
                transform=ax.transAxes, ha="right", va="top",
                fontsize=8, color=COLOR_Z_BREAK,
                bbox={"boxstyle": "round,pad=0.2", "fc": "white",
                      "ec": "none", "alpha": 0.7})


def plot_single_profile(
    seq: str,
    params: dict,
    output_path,
    *,
    score_fn: str = "amyloid_v1",
    title: str | None = None,
    with_components: bool = False,
    with_classes: bool = True,
    with_anchor_shading: bool = False,
    with_z_impedance: bool = False,
    dpi: int = 150,
    highlight_positions: Iterable[int] | None = None,
) -> Path:
    """Render a per-residue PMAS profile plot for a single sequence.

    `highlight_positions` (1-indexed) draws the residues red on the
    residue strip and a faint vertical line on the score panel.
    `with_classes` (default True) colors each x-tick residue letter by
    its Chou-Fasman / Cβ-branching class. `with_anchor_shading` shades
    beta-anchor cluster regions on the score panel. `with_z_impedance`
    adds a per-residue mechanical-impedance panel below the score panel.
    """
    output_path = Path(output_path)
    _ensure_outdir(output_path)

    cleaned = "".join(c for c in seq.upper() if c in VALID_RESIDUES)
    if len(cleaned) < HEX:
        raise ValueError(
            f"Sequence too short for hex windows ({len(cleaned)} < {HEX})"
        )

    windows = sliding_hex_window(cleaned, params, score_fn=score_fn)
    positions, _hex_seqs, scores, comps = _windows_to_arrays(windows)
    fn_params = params["score_functions"][score_fn]["parameters"]
    threshold = _resolve_threshold(fn_params, HEX)

    highlight = {p: "red" for p in (highlight_positions or [])}
    class_colors = _class_colors_from_seq(cleaned) if with_classes else None

    if with_components:
        _draw_components_panel(
            positions, scores, comps, cleaned, threshold,
            output_path, title=title, score_fn=score_fn,
            dpi=dpi, highlight=highlight, class_colors=class_colors,
            with_anchor_shading=with_anchor_shading,
            with_z_impedance=with_z_impedance,
        )
    else:
        _draw_single_panel(
            positions, scores, cleaned, threshold,
            output_path, title=title, score_fn=score_fn,
            dpi=dpi, highlight=highlight, class_colors=class_colors,
            with_anchor_shading=with_anchor_shading,
            with_z_impedance=with_z_impedance,
        )
    return output_path


def _draw_single_panel(
    positions, scores, sequence, threshold, output_path, *,
    title, score_fn, dpi, highlight,
    class_colors=None, with_anchor_shading=False, with_z_impedance=False,
):
    fig_w, base_h = _figsize_for_length(len(sequence))
    if with_z_impedance:
        fig, axes = plt.subplots(
            2, 1, figsize=(fig_w, base_h + 1.6), sharex=True,
            gridspec_kw={"height_ratios": [3, 1]},
        )
        ax = axes[0]
        ax_z = axes[1]
    else:
        fig, ax = plt.subplots(1, 1, figsize=(fig_w, base_h))
        ax_z = None

    ax.plot(positions, scores, color=COLOR_WT, lw=1.4,
            label="PMAS hex score")
    ax.axhline(threshold, color=COLOR_THRESHOLD, ls="--", lw=1.0,
               alpha=0.85, label=f"hex threshold {threshold:.3f}")

    above = np.array(scores) >= threshold
    if above.any():
        ax.fill_between(positions, scores, threshold,
                        where=above, interpolate=True,
                        color=COLOR_AMYLOID, alpha=0.30,
                        label="amyloid hex windows")

    if with_anchor_shading:
        _shade_anchor_clusters(ax, sequence)

    for p in highlight:
        ax.axvline(p, color="black", ls=":", lw=0.8, alpha=0.45)

    ax.set_ylabel(f"PMAS hex score ({score_fn})")
    ax.set_title(title or f"PMAS profile ({len(sequence)} aa)")
    ax.legend(loc="upper right", fontsize=9, framealpha=0.9)
    ax.grid(True, alpha=0.25)
    ax.set_xlim(positions[0] - 0.5, positions[-1] + 0.5)

    if ax_z is not None:
        _draw_z_impedance_panel(ax_z, sequence)
        for p in highlight:
            ax_z.axvline(p, color="black", ls=":", lw=0.8, alpha=0.45)
        ax_z.set_xlabel("position (1-indexed residue)")
        _apply_residue_xticks(ax_z, sequence, highlight=highlight,
                              class_colors=class_colors)
    else:
        ax.set_xlabel("position (hex window start, 1-indexed)")
        _apply_residue_xticks(ax, sequence, highlight=highlight,
                              class_colors=class_colors)

    fig.tight_layout()
    fig.savefig(output_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def _draw_components_panel(
    positions, scores, comps, sequence, threshold, output_path, *,
    title, score_fn, dpi, highlight,
    class_colors=None, with_anchor_shading=False, with_z_impedance=False,
):
    fig_w, _ = _figsize_for_length(len(sequence))
    panels = 5 + (1 if with_z_impedance else 0)
    height_ratios = [3, 1, 1, 1, 1.2]
    if with_z_impedance:
        height_ratios = [3, 1, 1, 1, 1.2, 1]
    fig, axes = plt.subplots(panels, 1, figsize=(fig_w, 12 + (1.6 if with_z_impedance else 0)),
                             sharex=True,
                             gridspec_kw={"height_ratios": height_ratios})

    # Panel 0 - score
    ax = axes[0]
    ax.plot(positions, scores, color=COLOR_WT, lw=1.4)
    ax.axhline(threshold, color=COLOR_THRESHOLD, ls="--", lw=1.0,
               alpha=0.85, label=f"hex threshold {threshold:.3f}")
    above = np.array(scores) >= threshold
    if above.any():
        ax.fill_between(positions, scores, threshold,
                        where=above, interpolate=True,
                        color=COLOR_AMYLOID, alpha=0.30,
                        label="amyloid hex")
    if with_anchor_shading:
        _shade_anchor_clusters(ax, sequence)
    for p in highlight:
        ax.axvline(p, color="black", ls=":", lw=0.8, alpha=0.45)
    ax.set_ylabel(f"score ({score_fn})")
    ax.set_title(title or f"PMAS profile + components ({len(sequence)} aa)")
    ax.legend(loc="upper right", fontsize=9, framealpha=0.9)
    ax.grid(True, alpha=0.25)

    beta_vals = [c["mean_beta_propensity"] for c in comps]
    hydro_vals = [c["mean_hydrophobicity"] for c in comps]
    charged_vals = [c["fraction_charged"] for c in comps]
    g_vals = [c.get("fraction_interior_G", 0.0) for c in comps]
    p_vals = [c.get("fraction_interior_P", 0.0) for c in comps]

    axes[1].plot(positions, beta_vals, color=COLOR_BETA, lw=1.2)
    axes[1].set_ylabel("mean β-prop")
    axes[1].grid(True, alpha=0.25)

    axes[2].plot(positions, hydro_vals, color=COLOR_HYDRO, lw=1.2)
    axes[2].set_ylabel("mean hydro")
    axes[2].grid(True, alpha=0.25)

    axes[3].plot(positions, charged_vals, color=COLOR_CHARGE, lw=1.2)
    axes[3].set_ylabel("f_charged")
    axes[3].grid(True, alpha=0.25)
    axes[3].set_ylim(-0.05, 1.05)

    width = 0.85
    axes[4].bar(positions, g_vals, color=COLOR_GINT, alpha=0.65,
                label="f_G_int", width=width, align="center")
    axes[4].bar(positions, p_vals, color=COLOR_PINT, alpha=0.65,
                label="f_P_int", width=width, align="center",
                bottom=g_vals)
    axes[4].set_ylabel("interior G/P")
    axes[4].legend(loc="upper right", fontsize=9, framealpha=0.9)
    axes[4].grid(True, alpha=0.25)
    axes[4].set_ylim(-0.02, 1.05)

    bottom_ax = axes[-1]
    if with_z_impedance:
        _draw_z_impedance_panel(axes[5], sequence)
        for p in highlight:
            axes[5].axvline(p, color="black", ls=":", lw=0.8, alpha=0.45)
    bottom_ax.set_xlabel("position (hex window start, 1-indexed)")
    _apply_residue_xticks(bottom_ax, sequence, highlight=highlight,
                          class_colors=class_colors)

    fig.tight_layout()
    fig.savefig(output_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def plot_mutation_comparison(
    wt_seq: str,
    mutations_spec,
    params: dict,
    output_path,
    *,
    score_fn: str = "amyloid_v1",
    title: str | None = None,
    with_classes: bool = True,
    with_anchor_shading: bool = False,
    with_z_impedance: bool = False,
    dpi: int = 150,
) -> Path:
    """WT/MT overlay: score lines, MT-WT delta, optional Z-impedance panel."""
    # Lazy import to avoid circular when score_engine extends.
    from tools.mutation_scorer import (
        apply_mutations,
        parse_mutations,
    )

    if isinstance(mutations_spec, str):
        mutations = parse_mutations(mutations_spec)
    else:
        mutations = list(mutations_spec)
        if not mutations:
            raise ValueError("Empty mutation list")

    wt_clean = "".join(c for c in wt_seq.upper() if c in VALID_RESIDUES)
    if len(wt_clean) < HEX:
        raise ValueError(
            f"Sequence too short for hex windows ({len(wt_clean)} < {HEX})"
        )
    mt_clean = apply_mutations(wt_clean, mutations)

    wt_windows = sliding_hex_window(wt_clean, params, score_fn=score_fn)
    mt_windows = sliding_hex_window(mt_clean, params, score_fn=score_fn)
    positions, _, wt_scores, _ = _windows_to_arrays(wt_windows)
    _, _, mt_scores, _ = _windows_to_arrays(mt_windows)
    deltas = [m - w for w, m in zip(wt_scores, mt_scores)]

    fn_params = params["score_functions"][score_fn]["parameters"]
    threshold = _resolve_threshold(fn_params, HEX)

    output_path = Path(output_path)
    _ensure_outdir(output_path)

    fig_w, _ = _figsize_for_length(len(wt_clean))
    panels = 3 if with_z_impedance else 2
    height_ratios = [3, 1, 1] if with_z_impedance else [3, 1]
    height = 8.0 if with_z_impedance else 6.5
    fig, axes = plt.subplots(
        panels, 1, figsize=(fig_w, height), sharex=True,
        gridspec_kw={"height_ratios": height_ratios},
    )
    ax_top = axes[0]
    ax_bot = axes[1]
    ax_z = axes[2] if with_z_impedance else None

    mut_label = ", ".join(str(m) for m in mutations)

    ax_top.plot(positions, wt_scores, color=COLOR_WT, lw=1.4, label="WT")
    ax_top.plot(positions, mt_scores, color=COLOR_MT, lw=1.4,
                label=f"MT ({mut_label})")
    ax_top.axhline(threshold, color=COLOR_THRESHOLD, ls="--", lw=1.0,
                   alpha=0.85, label=f"hex threshold {threshold:.3f}")

    if with_anchor_shading:
        _shade_anchor_clusters(ax_top, wt_clean)

    for m in mutations:
        ax_top.axvline(m.position, color="black", ls=":", lw=0.9, alpha=0.55)

    ax_top.set_ylabel(f"PMAS hex score ({score_fn})")
    ax_top.set_title(
        title or f"WT vs MT — {mut_label}, {len(wt_clean)} aa"
    )
    ax_top.legend(loc="upper right", fontsize=9, framealpha=0.9)
    ax_top.grid(True, alpha=0.25)

    pos_arr = np.array(positions)
    delta_arr = np.array(deltas)
    bar_colors = [COLOR_DELTA_POS if d >= 0 else COLOR_DELTA_NEG
                  for d in delta_arr]
    ax_bot.bar(pos_arr, delta_arr, color=bar_colors, width=1.0,
               alpha=0.85, edgecolor="none")
    ax_bot.axhline(0, color="black", lw=0.6)
    for m in mutations:
        ax_bot.axvline(m.position, color="black", ls=":", lw=0.9, alpha=0.55)
    ax_bot.set_ylabel("MT - WT")
    ax_bot.grid(True, alpha=0.25)

    bottom_panel = ax_z if ax_z is not None else ax_bot
    if ax_z is not None:
        _draw_z_impedance_panel(ax_z, wt_clean)
        for m in mutations:
            ax_z.axvline(m.position, color="black", ls=":", lw=0.9, alpha=0.55)
    bottom_panel.set_xlabel("position (1-indexed residue)" if ax_z is not None
                            else "position (hex window start, 1-indexed)")

    class_colors = _class_colors_from_seq(wt_clean) if with_classes else None
    _apply_residue_xticks(
        bottom_panel, wt_clean,
        highlight={m.position: "red" for m in mutations},
        class_colors=class_colors,
    )

    fig.tight_layout()
    fig.savefig(output_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return output_path


def plot_from_csv(
    csv_path,
    output_path,
    *,
    title: str | None = None,
    dpi: int = 150,
    threshold: float | None = None,
) -> Path:
    """Plot from an existing per-residue CSV.

    Auto-detects the score column (`score_v05`, `score_v04`, or `score`).
    Threshold falls back to the v0.5 hex Youden-J value (1.686) unless
    overridden.
    """
    csv_path = Path(csv_path)
    rows: list[dict] = []
    with open(csv_path) as f:
        reader = csv.DictReader(f)
        for r in reader:
            rows.append(r)
    if not rows:
        raise ValueError(f"Empty CSV: {csv_path}")

    score_col = None
    for cand in ("score_v05", "score_v04", "score"):
        if cand in rows[0]:
            score_col = cand
            break
    if score_col is None:
        raise ValueError(
            f"No score column in {csv_path}; expected score_v05/score_v04/score"
        )

    positions = [int(r["position"]) for r in rows]
    scores = [float(r[score_col]) for r in rows]

    if threshold is None:
        threshold = 1.686  # v0.5 hex Youden-J

    output_path = Path(output_path)
    _ensure_outdir(output_path)

    n = len(positions)
    fig_w, fig_h = _figsize_for_length(n)
    fig, ax = plt.subplots(1, 1, figsize=(fig_w, fig_h))

    ax.plot(positions, scores, color=COLOR_WT, lw=1.2,
            label=f"PMAS hex score ({score_col})")
    ax.axhline(threshold, color=COLOR_THRESHOLD, ls="--", lw=1.0,
               alpha=0.85, label=f"hex threshold {threshold:.3f}")

    above = np.array(scores) >= threshold
    if above.any():
        ax.fill_between(positions, scores, threshold,
                        where=above, interpolate=True,
                        color=COLOR_AMYLOID, alpha=0.30,
                        label="amyloid hex windows")

    ax.set_xlabel("position (hex window start, 1-indexed)")
    ax.set_ylabel("PMAS hex score")
    ax.set_title(title or f"PMAS profile from {csv_path.name}")
    ax.legend(loc="upper right", fontsize=9, framealpha=0.9)
    ax.grid(True, alpha=0.25)

    fig.tight_layout()
    fig.savefig(output_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return output_path


def plot_fasta_batch(
    fasta_path,
    out_dir,
    params: dict,
    *,
    score_fn: str = "amyloid_v1",
    dpi: int = 150,
    fmt: str = "png",
    with_components: bool = False,
    with_classes: bool = True,
    with_anchor_shading: bool = False,
    with_z_impedance: bool = False,
) -> list[Path]:
    """Walk a FASTA file and emit one plot per record. Records too short
    for any hex window are skipped silently."""
    fasta_path = Path(fasta_path)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    out_files: list[Path] = []
    for rec in parse_fasta(fasta_path):
        slug = (rec.entry_name or rec.accession or "unknown").lower()
        slug = "".join(c if (c.isalnum() or c == "_") else "_" for c in slug)
        slug = slug.strip("_") or "unknown"
        cleaned = _clean_sequence(rec.sequence)
        if len(cleaned) < HEX:
            continue
        out_path = out_dir / f"{slug}.{fmt}"
        plot_single_profile(
            cleaned, params, out_path,
            score_fn=score_fn,
            title=f"{rec.accession or rec.entry_name} — {len(cleaned)} aa",
            with_components=with_components,
            with_classes=with_classes,
            with_anchor_shading=with_anchor_shading,
            with_z_impedance=with_z_impedance,
            dpi=dpi,
        )
        out_files.append(out_path)
    return out_files


def _cli() -> int:
    p = argparse.ArgumentParser(
        description="PMAS score visualization",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  python tools/visualize.py KLVFFAEDVGSNKGAII --output abeta.png\n"
            "  python tools/visualize.py "
            "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA --mutations E22Q "
            "--output dutch.png\n"
            "  python tools/visualize.py --fasta in.fasta --output-dir plots/\n"
            "  python tools/visualize.py --csv canonical_amyloids/abeta42.csv "
            "--output abeta.png\n"
        ),
    )
    p.add_argument("sequence", nargs="?", help="amino-acid sequence")
    p.add_argument("--sequence", dest="sequence_flag",
                   help="alternative to positional")
    p.add_argument("--fasta", help="FASTA file (batch mode)")
    p.add_argument("--csv", help="per-residue CSV (read-from-CSV mode)")
    p.add_argument("--mutations",
                   help="mutation spec to overlay (e.g. F4A,V3I)")
    p.add_argument("--components", action="store_true",
                   help="emit component-breakdown multi-panel plot")
    p.add_argument("--no-classes", action="store_true",
                   help="disable Chou-Fasman class coloring on x-tick residues "
                        "(default: enabled)")
    p.add_argument("--anchor-shading", action="store_true",
                   help="shade beta-anchor cluster regions on the score panel")
    p.add_argument("--z-impedance", action="store_true",
                   help="add a per-residue mechanical-impedance panel")
    p.add_argument("--output", help="output file path (single mode)")
    p.add_argument("--output-dir", help="output directory (batch mode)")
    p.add_argument("--score-fn", default="amyloid_v1",
                   help=f"score function (default amyloid_v1; available: "
                        f"{list(SCORE_FN_REGISTRY)})")
    p.add_argument("--params", default=str(DEFAULT_PARAMS_PATH),
                   help="parameters.yml path")
    p.add_argument("--title", help="figure title")
    p.add_argument("--dpi", type=int, default=150)
    p.add_argument("--threshold", type=float,
                   help="override hex threshold (CSV mode)")
    p.add_argument("--format", default="png",
                   help="batch output format (default png)")
    args = p.parse_args()

    seq = args.sequence_flag or args.sequence

    if args.csv:
        if not args.output:
            p.error("--csv mode requires --output")
        plot_from_csv(args.csv, args.output, title=args.title,
                      dpi=args.dpi, threshold=args.threshold)
        print(f"wrote {args.output}")
        return 0

    with_classes = not args.no_classes

    if args.fasta:
        if not args.output_dir:
            p.error("--fasta mode requires --output-dir")
        params = load_parameters(args.params)
        out_files = plot_fasta_batch(
            args.fasta, args.output_dir, params,
            score_fn=args.score_fn, dpi=args.dpi,
            fmt=args.format, with_components=args.components,
            with_classes=with_classes,
            with_anchor_shading=args.anchor_shading,
            with_z_impedance=args.z_impedance,
        )
        print(f"wrote {len(out_files)} files to {args.output_dir}")
        for f in out_files:
            print(f"  {f}")
        return 0

    if not seq:
        p.error("provide a sequence (positional, --sequence, --fasta, or --csv)")
    if not args.output:
        p.error("--output required for single-sequence mode")

    params = load_parameters(args.params)

    if args.mutations:
        plot_mutation_comparison(
            seq, args.mutations, params, args.output,
            score_fn=args.score_fn, title=args.title, dpi=args.dpi,
            with_classes=with_classes,
            with_anchor_shading=args.anchor_shading,
            with_z_impedance=args.z_impedance,
        )
    else:
        plot_single_profile(
            seq, params, args.output,
            score_fn=args.score_fn, title=args.title,
            with_components=args.components, dpi=args.dpi,
            with_classes=with_classes,
            with_anchor_shading=args.anchor_shading,
            with_z_impedance=args.z_impedance,
        )
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(_cli())
    except (ValueError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        sys.exit(1)
