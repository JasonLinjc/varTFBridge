#!/usr/bin/env python3
"""Render clean, icon-free Nature Genetics style 5-panel Figure 1 (a-e) in Evo 2 palette.

Panel a uses a minimalist, zero-icon Swiss orthogonal architecture (left accent bars,
soft borderless tints, 90-degree bus connectors, black/charcoal Helvetica type) so the
real data panels (b-e) anchor the figure without decorative clutter.

Run with: python render_figure1_full.py
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, Rectangle

from palette import (
    BLACK,
    BLUE,
    DARK_GREY,
    ERYTH_BG,
    LIGHT_GREY,
    MID_GREY,
    NAVY,
    PANEL_BG,
    ROSE,
    SKY,
    STEEL,
)
from pygt_embed import (
    NATURE_2COL_IN,
    apply_nature_rcparams,
    draw_igv_base_track,
    embed_pygenometracks,
    save_nature_fig,
    style_nature_axis,
)
from regional_finemapping import slot
from render_remaining_figures import write_pygt_inis

OUT = Path(__file__).resolve().parent
TRACK_DIR = OUT / "pygt_tracks"
ROOT = OUT.parents[3]
REPORTS = ROOT / "reports"
FPDIR = ROOT / "data/FOODIE_latest_260818/PanCell21_NDR_FP/footprints"
DNASE_PEAKS = ROOT / "data/FOODIE_footprints_old/K562.DNase.ENCFF274YGF.hg38.bed"
STRATA_TSV = REPORTS / "primary_erythroid_bridge_20261229/primary_erythroid_promoter_distal_strata.tsv"
FISHER_TSV = REPORTS / "primary_erythroid_bridge_20261229/primary_erythroid_systematic_fisher_tests.tsv"


def read_tsv(path: Path):
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_width_arrays():
    widths = {}
    for cell in ("K562", "GM12878", "HepG2"):
        vals = []
        with (FPDIR / f"{cell}_NDR_Called_Footprints.bed").open() as fh:
            for line in fh:
                if line.startswith("chr"):
                    p = line.split("\t")
                    vals.append(int(p[2]) - int(p[1]))
        widths[cell] = np.asarray(vals, dtype=np.int32)
    dvals = []
    with DNASE_PEAKS.open() as fh:
        for line in fh:
            if line.startswith("chr"):
                p = line.split("\t")
                dvals.append(int(p[2]) - int(p[1]))
    widths["DNase_peaks"] = np.asarray(dvals, dtype=np.int32)
    return widths


def draw_panel_a(fig: matplotlib.figure.Figure):
    """Panel a: minimalist icon-free orthogonal workflow (Nature Genetics statistical style)."""
    w_pt = fig.get_figwidth() * 72
    ax_w = w_pt - 24.0   # ~495 pt
    ax_h = 88.0          # compact, clean 31 mm band
    ax = fig.add_subplot(slot(fig, 12, w_pt - 12, 6, 6 + ax_h))
    ax.set_xlim(0, ax_w)
    ax.set_ylim(0, ax_h)
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")

    ax.text(0, ax_h - 1, "a   Study design and integrative workflow",
            ha="left", va="top", fontsize=8.0, fontweight="bold", color=BLACK)

    def node(x, y, nw, nh, accent, title, line1, line2="", tag=""):
        """Borderless pale-tinted Swiss block with crisp left color rule."""
        ax.add_patch(Rectangle((x, y), nw, nh, fc=PANEL_BG, ec="none", zorder=1))
        ax.add_patch(Rectangle((x, y), 2.4, nh, fc=accent, ec="none", zorder=2))
        if line2:
            ax.text(x + 7.0, y + nh - 7.5, title, ha="left", va="top",
                    fontsize=7.0, fontweight="bold", color=BLACK, zorder=3)
            ax.text(x + 7.0, y + nh - 19.5, line1, ha="left", va="top",
                    fontsize=6.3, color=DARK_GREY, zorder=3)
            ax.text(x + 7.0, y + nh - 29.5, line2, ha="left", va="top",
                    fontsize=6.3, color=DARK_GREY, zorder=3)
        else:
            ax.text(x + 7.0, y + nh - 6.0, title, ha="left", va="top",
                    fontsize=7.0, fontweight="bold", color=BLACK, zorder=3)
            ax.text(x + 7.0, y + 6.5, line1, ha="left", va="bottom",
                    fontsize=6.2, color=DARK_GREY, zorder=3)
        if tag:
            ax.text(x + nw - 5.0, y + nh - 6.0, tag, ha="right", va="top",
                    fontsize=6.0, color=MID_GREY, zorder=3)

    def h_arrow(x0, y0, x1):
        ax.add_patch(FancyArrowPatch(
            (x0, y0), (x1, y0),
            arrowstyle="-|>,head_length=3.6,head_width=2.2",
            color=DARK_GREY, lw=0.8, zorder=5,
        ))

    # --- Column 1: Published FOODIE input (centered vertically, x = 0..98) ---
    node(0, 11, 98, 52, NAVY,
         "FOODIE atlas",
         "K562 · GM12878 · HepG2",
         "GRCh38 (He et al., 2024)",
         tag="Fig. 1b,c")

    # Orthogonal split bus: x = 98 -> 107 -> top (y=55) & bottom (y=19) -> x = 117
    ax.plot([98, 107], [37, 37], color=DARK_GREY, lw=0.8, zorder=4)
    ax.plot([107, 107], [19, 55], color=DARK_GREY, lw=0.8, zorder=4)
    h_arrow(107, 55, 116)
    h_arrow(107, 19, 116)

    # --- Column 2: Parallel Genome-wide Benchmarks (top) & Regulatory Networks (bottom) ---
    node(117, 40, 134, 30, STEEL,
         "Matched benchmarks",
         "2.30 Mb · 29-trait S-LDSC · 310 ChIP",
         tag="Fig. 2, S1–S2")

    node(117, 4, 134, 30, BLUE,
         "Cell-matched networks",
         "Motifs · rE2G · RNA ≥1 TPM · CRISPR",
         tag="Fig. 1d,e")

    # Orthogonal merge bus: x = 251 -> 260 -> y = 37 -> x = 269
    ax.plot([251, 260], [55, 55], color=DARK_GREY, lw=0.8, zorder=4)
    ax.plot([251, 260], [19, 19], color=DARK_GREY, lw=0.8, zorder=4)
    ax.plot([260, 260], [19, 55], color=DARK_GREY, lw=0.8, zorder=4)
    h_arrow(260, 37, 269)

    # --- Column 3: Multi-method fine-mapping (x = 270..382, generous 112 pt width & 52 pt height) ---
    ax.add_patch(Rectangle((270, 11), 112, 52, fc=PANEL_BG, ec="none", zorder=1))
    ax.add_patch(Rectangle((270, 11), 2.4, 52, fc=ROSE, ec="none", zorder=2))
    ax.text(277, 57.0, "Fine-mapping audit", ha="left", va="top",
            fontsize=7.0, fontweight="bold", color=BLACK, zorder=3)
    ax.text(377, 57.0, "Fig. S3", ha="right", va="top",
            fontsize=6.0, color=MID_GREY, zorder=3)
    ax.text(277, 44.0, "14 traits · UKB 25K LD", ha="left", va="top",
            fontsize=6.3, color=DARK_GREY, zorder=3)
    ax.text(277, 33.5, "FINEMAP · SuSiE · RSparsePro", ha="left", va="top",
            fontsize=6.2, color=DARK_GREY, zorder=3)
    ax.text(277, 22.5, "210 → 44 prioritized", ha="left", va="top",
            fontsize=6.3, fontweight="bold", color=BLACK, zorder=3)

    # Orthogonal fan-out to 3 resolution tiers: x = 382 -> 391 -> y = 60, 37, 14 -> x = 400
    ax.plot([382, 391], [37, 37], color=DARK_GREY, lw=0.8, zorder=4)
    ax.plot([391, 391], [14, 60], color=DARK_GREY, lw=0.8, zorder=4)
    h_arrow(391, 60, 400)
    h_arrow(391, 37, 400)
    h_arrow(391, 14, 400)

    # --- Column 4: Three-step locus resolution (x = 401..495) ---
    tiers = [
        (50.5, BLUE, "Element", "KCNN4", "Fig. 3"),
        (27.5, STEEL, "Variant (r² = 1)", "HK1", "Fig. 4"),
        (4.5, ROSE, "Target gene", "TK1 · HOMEZ", "Fig. 5"),
    ]
    for ty, col, ttitle, tloc, tfig in tiers:
        ax.add_patch(Rectangle((401, ty), 94, 19, fc=PANEL_BG, ec="none", zorder=1))
        ax.add_patch(Rectangle((401, ty), 2.4, 19, fc=col, ec="none", zorder=2))
        ax.text(407.5, ty + 12.8, ttitle, ha="left", va="center",
                fontsize=6.8, fontweight="bold", color=BLACK, zorder=3)
        ax.text(407.5, ty + 4.8, tloc, ha="left", va="center",
                fontsize=6.2, fontstyle="italic", color=DARK_GREY, zorder=3)
        ax.text(490.5, ty + 9.5, tfig, ha="right", va="center",
                fontsize=6.2, color=MID_GREY, zorder=3)


def draw_panel_b(fig: matplotlib.figure.Figure, widths: dict[str, np.ndarray], strata_rows: list[dict]):
    """Panel b: compact width compression (top) + promoter/distal share (bottom)."""
    w_pt = fig.get_figwidth() * 72
    h_pt = fig.get_figheight() * 72

    fig.text(
        15 / w_pt,
        1 - 106 / h_pt,
        "b   Footprint resolution and genomic class",
        ha="left",
        va="top",
        fontsize=8.0,
        fontweight="bold",
        color=BLACK,
    )

    ax_w = fig.add_subplot(slot(fig, 64, 240, 124, 186))
    items = [
        ("K562", "K562", BLUE, True),
        ("GM12878", "GM12878", SKY, True),
        ("HepG2", "HepG2", MID_GREY, True),
        ("DNase peak", "DNase_peaks", LIGHT_GREY, False),
    ]
    ys = [3, 2, 1, 0]
    for y, (lbl, key, col, is_fp) in zip(ys, items):
        arr = widths[key]
        p5, p25, med, p75, p95 = np.percentile(arr, [5, 25, 50, 75, 95])
        ax_w.plot([p5, p95], [y, y], color=DARK_GREY, lw=0.85, zorder=2)
        ax_w.plot([p5, p5], [y - 0.14, y + 0.14], color=DARK_GREY, lw=0.75, zorder=2)
        ax_w.plot([p95, p95], [y - 0.14, y + 0.14], color=DARK_GREY, lw=0.75, zorder=2)
        ax_w.add_patch(
            Rectangle(
                (p25, y - 0.28),
                p75 - p25,
                0.56,
                facecolor=col,
                edgecolor=DARK_GREY,
                lw=0.55,
                zorder=3,
            )
        )
        ax_w.plot(
            [med, med],
            [y - 0.28, y + 0.28],
            color="white" if col == BLUE else BLACK,
            lw=1.35,
            zorder=4,
        )
        ax_w.text(
            p95 * 1.15,
            y,
            f"{med:.0f} bp",
            ha="left",
            va="center",
            fontsize=6.9,
            color=BLACK,
            fontweight="bold" if key == "K562" else "normal",
        )

    ax_w.set_xscale("log")
    ax_w.set_xlim(5, 850)
    ax_w.set_ylim(-0.6, 3.6)
    ax_w.set_xticks([10, 20, 50, 100, 200, 500])
    ax_w.set_xticklabels(["10", "20", "50", "100", "200", "500"], fontsize=7.0)
    ax_w.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax_w.set_yticks(ys, [it[0] for it in items], fontsize=7.0)
    ax_w.set_xlabel("Width (bp)", fontsize=7.1, labelpad=2)
    style_nature_axis(ax_w, grid_axis="x")
    ax_w.tick_params(axis="y", length=0, pad=4)

    fig.legend(
        handles=[
            Rectangle((0, 0), 1, 1, fc=NAVY, ec=DARK_GREY, lw=0.45, label="Promoter (≤2 kb)"),
            Rectangle((0, 0), 1, 1, fc=BLUE, ec=DARK_GREY, lw=0.45, label="Distal (>2 kb)"),
        ],
        loc="upper left",
        bbox_to_anchor=(60 / w_pt, 1 - 216 / h_pt),
        ncol=2,
        frameon=False,
        fontsize=6.9,
        handlelength=1.0,
        handletextpad=0.35,
        columnspacing=1.0,
    )

    ax_c = fig.add_subplot(slot(fig, 64, 240, 232, 280))
    prom_map = {}
    for r in strata_rows:
        if r["unit"] == "footprint_interval" and r["target_track"] == "any_primary_dnase":
            prom_map[r["group_id"]] = float(r["promoter_share_pct"])

    cells_c = [
        ("K562", "K562_FOODIE_raw", BLUE),
        ("GM12878", "GM12878_FOODIE_raw", SKY),
        ("HepG2", "HepG2_FOODIE_raw", MID_GREY),
    ]
    for y, (cname, gid, col) in zip([2, 1, 0], cells_c):
        p_pct = prom_map[gid]
        d_pct = 100.0 - p_pct
        ax_c.barh(y, p_pct, height=0.58, color=NAVY, edgecolor=DARK_GREY, lw=0.45, zorder=3)
        ax_c.barh(y, d_pct, left=p_pct, height=0.58, color=col, edgecolor=DARK_GREY, lw=0.45, zorder=3)
        ax_c.text(p_pct * 0.5, y, f"{p_pct:.0f}%", ha="center", va="center", fontsize=6.9, color="white", fontweight="bold", zorder=4)
        ax_c.text(p_pct + d_pct * 0.5, y, f"{d_pct:.0f}%", ha="center", va="center", fontsize=6.9, color=BLACK if col == SKY else "white", fontweight="bold", zorder=4)

    ax_c.set_xlim(0, 100)
    ax_c.set_ylim(-0.55, 2.55)
    ax_c.set_xticks([0, 25, 50, 75, 100])
    ax_c.set_yticks([2, 1, 0], ["K562", "GM12878", "HepG2"], fontsize=7.0)
    ax_c.set_xlabel("Autosomal footprints (%)", fontsize=7.1, labelpad=2)
    style_nature_axis(ax_c, grid_axis="x")
    ax_c.tick_params(axis="y", length=0, pad=4)


def draw_panel_c(fig: matplotlib.figure.Figure, strata_rows: list[dict], fisher_rows: list[dict]):
    """Panel c: clean primary human erythroblast DNase & GATA1 overlap (proximal vs distal)."""
    w_pt = fig.get_figwidth() * 72
    h_pt = fig.get_figheight() * 72

    fig.text(
        264 / w_pt,
        1 - 106 / h_pt,
        "c   Primary erythroblast overlap",
        ha="left",
        va="top",
        fontsize=8.0,
        fontweight="bold",
        color=BLACK,
    )

    fig.legend(
        handles=[
            Rectangle((0, 0), 1, 1, fc=BLUE, ec=DARK_GREY, lw=0.45, label="K562"),
            Rectangle((0, 0), 1, 1, fc=SKY, ec=DARK_GREY, lw=0.45, label="GM12878"),
            Rectangle((0, 0), 1, 1, fc=MID_GREY, ec=DARK_GREY, lw=0.45, label="HepG2"),
        ],
        loc="upper left",
        bbox_to_anchor=(268 / w_pt, 1 - 118 / h_pt),
        ncol=3,
        frameon=False,
        fontsize=6.9,
        handlelength=1.0,
        handletextpad=0.35,
        columnspacing=1.0,
    )

    strata = {}
    for r in strata_rows:
        if r["unit"] == "footprint_interval":
            strata[(r["group_id"], r["target_track"])] = (
                float(r["pct_proximal"]),
                float(r["pct_distal"]),
            )
    fisher = {}
    for r in fisher_rows:
        if r["unit"] == "footprint_interval":
            fisher[(r["comparison"], r["target_track"])] = (
                float(r["proximal_OR"]),
                float(r["distal_OR"]),
            )

    panels = [
        ("any_primary_dnase", "DNase", slot(fig, 286, 388, 146, 280), 116, [0, 25, 50, 75, 100]),
        ("any_primary_gata1", "GATA1 ChIP", slot(fig, 418, w_pt - 10, 146, 280), 42, [0, 10, 20, 30, 40]),
    ]
    cell_defs = [
        ("K562", "K562_FOODIE_raw", BLUE),
        ("GM12878", "GM12878_FOODIE_raw", SKY),
        ("HepG2", "HepG2_FOODIE_raw", MID_GREY),
    ]

    x_centers = np.array([0.0, 1.12])
    bar_w = 0.27
    offsets = [-bar_w, 0.0, bar_w]

    for idx, (track, subtitle, pos_rect, ylim_top, yticks) in enumerate(panels):
        ax = fig.add_subplot(pos_rect)
        ax.axvspan(0.56, 1.66, color=ERYTH_BG, lw=0, zorder=0)
        for ci, (cname, gid, col) in enumerate(cell_defs):
            p_val, d_val = strata[(gid, track)]
            vals = [p_val, d_val]
            xs = x_centers + offsets[ci]
            ax.bar(xs, vals, width=bar_w * 0.86, color=col, edgecolor=DARK_GREY, lw=0.45, zorder=3)
            dx_nudge = 0.0
            if idx == 1 and ci == 1:
                dx_nudge = -0.04
            elif idx == 1 and ci == 2:
                dx_nudge = 0.05
            ax.text(
                xs[1] + dx_nudge,
                d_val + ylim_top * 0.02,
                f"{d_val:.0f}" if idx == 0 else f"{d_val:.1f}",
                ha="center",
                va="bottom",
                fontsize=6.6,
                color=BLACK,
                fontweight="bold" if cname == "K562" else "normal",
            )

        _, or_gm_dist = fisher[("K562_FOODIE_raw_vs_GM12878_FOODIE_raw", track)]
        _, or_hep_dist = fisher[("K562_FOODIE_raw_vs_HepG2_FOODIE_raw", track)]
        or_lo, or_hi = sorted([or_gm_dist, or_hep_dist])
        ax.text(
            1.12,
            ylim_top * 0.96,
            f"OR {or_lo:.1f}–{or_hi:.1f}",
            ha="center",
            va="top",
            fontsize=6.8,
            color=BLACK,
            fontweight="bold",
            zorder=5,
        )

        ax.set_title(subtitle, fontsize=7.4, fontweight="bold", color=BLACK, pad=4)
        ax.set_xlim(-0.50, 1.66)
        ax.set_ylim(0, ylim_top)
        ax.set_xticks(x_centers)
        ax.set_xticklabels(["Promoter", "Distal"], fontsize=7.0)
        ax.set_yticks(yticks)
        if idx == 0:
            ax.set_ylabel("Overlap (%)", fontsize=7.2)
        style_nature_axis(ax, grid_axis="y")
        ax.tick_params(axis="x", length=0, pad=4)


def draw_panels_de(fig: matplotlib.figure.Figure):
    """Panels d and e: exact preservation of cell-matched network table, CRISPR recall, and HS2 anchor."""
    w_pt = fig.get_figwidth() * 72
    h_pt = fig.get_figheight() * 72
    y0 = 314.0

    div_y = 1 - (y0 - 9) / h_pt
    fig.add_artist(
        matplotlib.lines.Line2D(
            [15 / w_pt, (w_pt - 10) / w_pt],
            [div_y, div_y],
            color=LIGHT_GREY,
            lw=0.75,
            transform=fig.transFigure,
        )
    )

    counts = {
        r["cell"]: r
        for r in read_tsv(
            REPORTS / "foodie_eregulon_calibration_20261021/base_summary/base_counts.tsv"
        )
    }

    table = fig.add_subplot(slot(fig, 15, 208, y0 + 18, y0 + 104))
    table.set(xlim=(0, 1), ylim=(0, 4))
    table.axis("off")
    table.set_title("d   Cell-matched regulatory networks", loc="left", weight="bold", fontsize=8.0, pad=2)
    table.axhspan(2, 3, color="#E9F2FC", lw=0)
    table.hlines([0, 3], [0, 0], [1, 1], color=MID_GREY, lw=0.6)
    data = [["Cell", "Footprints", "TF modules", "Edges"]]
    for cell in ("K562", "GM12878", "HepG2"):
        with (FPDIR / f"{cell}_NDR_Called_Footprints.bed").open() as fh:
            n = sum(1 for r in fh if r.startswith("chr"))
        row = counts[cell]
        data.append([cell, f"{n:,}", row["base_programs"], f"{int(row['base_edges']):,}"])
    for i, row in enumerate(data):
        for j, (x, value) in enumerate(zip([0.02, 0.475, 0.767, 0.97], row)):
            table.text(
                x,
                3.5 - i,
                value,
                ha="left" if not j else "right",
                va="center",
                fontsize=7.2,
                weight="bold" if not i else "normal",
            )

    metrics = read_tsv(REPORTS / "k562_cre_gene_crispr_benchmark_20261111/benchmark_metrics.tsv")
    by_method = {
        r["method"]: r
        for r in metrics
        if r["rule"] == "any_overlap" and r["subset"] == "heldout"
    }
    ax = fig.add_subplot(slot(fig, 83, 205, y0 + 143, y0 + 213))
    fig.text(
        15 / w_pt,
        1 - (y0 + 128) / h_pt,
        "Held-out K562 CRISPR recall",
        weight="bold",
        fontsize=7.6,
    )
    for y, key, c in [
        (2, "rE2G", MID_GREY),
        (1, "rE2G_raw_FP", SKY),
        (0, "rE2G_network", BLUE),
    ]:
        row = by_method[key]
        assert int(row["positives"]) == 118
        val = 100 * float(row["recall"])
        ax.barh(y, val, height=0.53, color=c, edgecolor=DARK_GREY, lw=0.4)
        ax.text(val + 2, y, f"{val:.1f}%", ha="left", va="center", fontsize=7.0)
    ax.set(xlim=(0, 74), ylim=(-0.5, 2.5), xticks=[0, 20, 40, 60])
    ax.set_yticks([2, 1, 0], ["rE2G", " + raw footprint", " + full network"], fontsize=7.0)
    ax.set_xlabel("Positive pairs recovered (%)", fontsize=7.3)
    style_nature_axis(ax, grid_axis="x")
    ax.tick_params(axis="y", length=0, pad=4)

    top_frac = 1 - (y0 + 2) / h_pt
    bot_frac = 1 - (y0 + 236) / h_pt
    right_gs = fig.add_gridspec(
        2,
        1,
        height_ratios=[1.57, 0.96],
        left=0.445,
        right=0.985,
        top=top_frac,
        bottom=bot_frac,
        hspace=0.23,
    )
    axes_1e = embed_pygenometracks(
        fig,
        right_gs[0, 0],
        TRACK_DIR / "fig1_hs2_globin.ini",
        chrom="chr11",
        start=5223500,
        end=5286500,
        track_label_width=0.22,
        panel_letter="e",
        panel_title="NFE2 at the HS2 enhancer in K562",
        header_ratio=0.17,
        label_fontsize=7.0,
    )
    g_ax1e = axes_1e[-1]
    g_ax1e.set_ylim(2.45, -0.22)
    for gx, gname, ha in [
        (5226267, "HBB", "center"),
        (5233660, "HBD", "center"),
        (5249400, "HBG1", "right"),
        (5253400, "HBG2", "left"),
        (5269145, "HBE1", "center"),
    ]:
        g_ax1e.text(gx, 1.42, gname, ha=ha, va="top", fontsize=7.0, fontstyle="italic", color=BLACK)
    draw_igv_base_track(
        fig,
        right_gs[1, 0],
        chrom="chr11",
        win_start0=5280746,
        win_end0=5280779,
        fp_start0=5280748,
        fp_end0=5280777,
        fp_label="FOODIE (29 bp)",
        motif_intervals0=[],
        motif_right_label="",
        pwm_logo_spec=("MA0841.2", 5280751, 5280761, "+", "NFE2 PWM\n(MA0841.2)"),
        track_label_width=0.22,
        parent_gene_ax=axes_1e[-1],
        zoom_title="HS2 footprint K562_fp_0032006",
        base_fontsize=7.0,
    )


def main():
    apply_nature_rcparams()
    TRACK_DIR.mkdir(exist_ok=True)
    write_pygt_inis()
    widths = load_width_arrays()
    strata_rows = read_tsv(STRATA_TSV)
    fisher_rows = read_tsv(FISHER_TSV)

    # 183 mm x 200 mm (7.205 in x 7.86 in -> 518.76 pt x 566 pt)
    fig = plt.figure(figsize=(NATURE_2COL_IN, 7.86), facecolor="white")
    draw_panel_a(fig)
    draw_panel_b(fig, widths, strata_rows)
    draw_panel_c(fig, strata_rows, fisher_rows)
    draw_panels_de(fig)
    save_nature_fig(fig, OUT, "Figure_1_overview_and_HS2")


if __name__ == "__main__":
    main()
