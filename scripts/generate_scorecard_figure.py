#!/usr/bin/env python3
"""Generate credibility scorecard figure — heatmap-table style (Liu et al. inspired).

Panel A: Scorecard schematic showing 4 evidence layers → total score
Panel B: Score distribution histogram (all 227 variants)
Panel C: Heatmap-table scorecard for Gold common variants (score ≥ 8)
Panel D: Heatmap-table scorecard for Gold rare variants (all)
"""

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.colors as mcolors
from matplotlib.gridspec import GridSpec
import numpy as np
import pandas as pd

# ── Inputs ────────────────────────────────────────────────────────────────────
RESOURCE_CSV = "results/K562_varTFBridge_credible_resource.csv"
OUT_DIR = "manuscript/figures"

# ── Score component config ────────────────────────────────────────────────────
COMPONENTS = ["score_pip", "score_var2tfbs", "score_abc", "score_alphag"]
COMP_MAXES = {"score_pip": 3, "score_var2tfbs": 3, "score_abc": 2, "score_alphag": 2}
COMP_LABELS = {
    "score_pip": "PIP\n(0–3)",
    "score_var2tfbs": "VAR2TFBS\n(0–3)",
    "score_abc": "ABC\n(0–2)",
    "score_alphag": "AlphaG\n(0–2)",
}
# Color maps per component (white → saturated)
COMP_CMAPS = {
    "score_pip": mcolors.LinearSegmentedColormap.from_list("pip", ["#FFFFFF", "#2166AC"]),
    "score_var2tfbs": mcolors.LinearSegmentedColormap.from_list("tfbs", ["#FFFFFF", "#D6604D"]),
    "score_abc": mcolors.LinearSegmentedColormap.from_list("abc", ["#FFFFFF", "#1B7837"]),
    "score_alphag": mcolors.LinearSegmentedColormap.from_list("ag", ["#FFFFFF", "#762A83"]),
}
TOTAL_CMAP = mcolors.LinearSegmentedColormap.from_list("total", ["#FFF7BC", "#D95F0E"])

GOLD_THRESHOLD = 7
SILVER_THRESHOLD = 4


def draw_scorecard_table(ax, df, title, show_pip=True):
    """Draw a heatmap-table scorecard (Liu et al. Panel G style).

    Columns: rsID | Gene | TF (change) | n_traits | PIP | VAR2TFBS | ABC | AlphaG | Total
    """
    df = df.sort_values("total_score", ascending=False).reset_index(drop=True)
    n_rows = len(df)

    # Column layout: [rsID, Gene, TF(change), n_traits, PIP, VAR2TFBS, ABC, AlphaG, Total]
    # x-positions (normalized)
    text_cols = [
        ("rsID", 0.0, 0.18, "left"),
        ("TargetGene", 0.18, 0.30, "left"),
        ("TF_info", 0.30, 0.52, "left"),
    ]
    if show_pip:
        text_cols.append(("n_traits", 0.52, 0.57, "center"))
        heat_start = 0.57
    else:
        heat_start = 0.52

    score_width = (1.0 - heat_start) / 5  # 4 components + total
    heat_cols = []
    for i, comp in enumerate(COMPONENTS):
        x0 = heat_start + i * score_width
        heat_cols.append((comp, x0, x0 + score_width))
    total_x0 = heat_start + 4 * score_width
    heat_cols.append(("total_score", total_x0, total_x0 + score_width))

    row_h = 1.0 / (n_rows + 1.5)  # +1.5 for header
    header_y = 1.0 - row_h * 0.5

    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title(title, fontsize=9, fontweight="bold", loc="left", pad=8)

    # ── Header row ────────────────────────────────────────────────────────────
    header_bg = mpatches.FancyBboxPatch(
        (0, 1.0 - row_h * 1.2), 1.0, row_h * 1.2,
        boxstyle="square,pad=0", facecolor="#2C3E50", edgecolor="none"
    )
    ax.add_patch(header_bg)

    for label, x0, x1, _ in text_cols:
        disp = {"rsID": "Variant", "TargetGene": "Gene", "TF_info": "TF (change)",
                "n_traits": "#Traits"}
        ax.text((x0 + x1) / 2, header_y, disp.get(label, label),
                ha="center", va="center", fontsize=6.5, fontweight="bold", color="white")

    for comp, x0, x1 in heat_cols:
        if comp == "total_score":
            lbl = "Total\n(0–10)"
        else:
            lbl = COMP_LABELS[comp]
        ax.text((x0 + x1) / 2, header_y, lbl,
                ha="center", va="center", fontsize=5.5, fontweight="bold", color="white")

    # ── Data rows ─────────────────────────────────────────────────────────────
    for i, (_, r) in enumerate(df.iterrows()):
        y_top = 1.0 - row_h * (i + 1.5)
        y_center = y_top - row_h * 0.5

        # Alternating row background
        if i % 2 == 0:
            row_bg = mpatches.FancyBboxPatch(
                (0, y_top - row_h), 1.0, row_h,
                boxstyle="square,pad=0", facecolor="#F8F9FA", edgecolor="none"
            )
            ax.add_patch(row_bg)

        # Text columns
        rsid = str(r["rsID"])
        if len(rsid) > 20:
            rsid = rsid[:20] + "…"
        ax.text(text_cols[0][1] + 0.005, y_center, rsid,
                ha="left", va="center", fontsize=5.5, family="monospace")

        ax.text(text_cols[1][1] + 0.005, y_center, str(r["TargetGene"]),
                ha="left", va="center", fontsize=5.5, style="italic")

        tf_info = f"{r['best_TF']} ({r['best_TF_change']})"
        if len(tf_info) > 25:
            tf_info = tf_info[:25] + "…"
        ax.text(text_cols[2][1] + 0.005, y_center, tf_info,
                ha="left", va="center", fontsize=5)

        if show_pip:
            ax.text((text_cols[3][1] + text_cols[3][2]) / 2, y_center,
                    str(int(r["n_traits"])),
                    ha="center", va="center", fontsize=5.5)

        # Heatmap cells for score components
        for comp, x0, x1 in heat_cols:
            val = float(r[comp])
            if comp == "total_score":
                norm_val = val / 10.0
                color = TOTAL_CMAP(norm_val)
            else:
                max_v = COMP_MAXES[comp]
                norm_val = val / max_v if max_v > 0 else 0
                color = COMP_CMAPS[comp](norm_val)

            cell = mpatches.FancyBboxPatch(
                (x0 + 0.002, y_top - row_h + 0.001), x1 - x0 - 0.004, row_h - 0.002,
                boxstyle="round,pad=0.001", facecolor=color, edgecolor="#DDDDDD",
                linewidth=0.3
            )
            ax.add_patch(cell)

            # Score text
            txt_color = "white" if norm_val > 0.6 else "#333333"
            if comp == "score_abc":
                label = f"{val:.1f}"
            elif comp == "total_score":
                label = f"{val:.1f}"
            else:
                label = str(int(val))
            ax.text((x0 + x1) / 2, y_center, label,
                    ha="center", va="center", fontsize=5.5, fontweight="bold",
                    color=txt_color)

    # Bottom border
    ax.axhline(y=1.0 - row_h * (n_rows + 1.5), color="#2C3E50", linewidth=0.5,
               xmin=0, xmax=1)


def make_histogram(ax, df):
    """Score distribution histogram with tier zone shading."""
    # Zone shading
    ax.axvspan(0, SILVER_THRESHOLD, alpha=0.08, color="#CD7F32")
    ax.axvspan(SILVER_THRESHOLD, GOLD_THRESHOLD, alpha=0.08, color="#C0C0C0")
    ax.axvspan(GOLD_THRESHOLD, 11, alpha=0.08, color="#FFD700")

    bins = np.arange(0, 11.5, 0.5)
    com = df[df["variant_type"] == "common"]["total_score"]
    rare = df[df["variant_type"] == "rare"]["total_score"]

    ax.hist([com, rare], bins=bins, stacked=True,
            color=["#4472C4", "#ED7D31"], edgecolor="white", linewidth=0.5,
            label=[f"Common (n={len(com)})", f"Rare (n={len(rare)})"])

    ax.axvline(GOLD_THRESHOLD, color="#B22222", linestyle="--", linewidth=1, alpha=0.8)
    ax.axvline(SILVER_THRESHOLD, color="#666666", linestyle="--", linewidth=1, alpha=0.8)

    # Zone labels at top
    ax.text(2.0, ax.get_ylim()[1] * 0.95, "Bronze", fontsize=7, ha="center",
            color="#8B4513", fontweight="bold", va="top")
    ax.text(5.5, ax.get_ylim()[1] * 0.95, "Silver", fontsize=7, ha="center",
            color="#666666", fontweight="bold", va="top")
    ax.text(8.5, ax.get_ylim()[1] * 0.95, "Gold", fontsize=7, ha="center",
            color="#B8860B", fontweight="bold", va="top")

    ax.set_xlabel("Credibility Score", fontsize=8)
    ax.set_ylabel("Number of Variants", fontsize=8)
    ax.legend(fontsize=7, loc="upper left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_xlim(0, 11)


def draw_schematic(ax):
    """Draw scorecard schematic showing 4 components → total score."""
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 2)
    ax.axis("off")

    boxes = [
        ("PIP\n(0–3)", "#2166AC", 0.5),
        ("VAR2TFBS\n(0–3)", "#D6604D", 2.5),
        ("ABC-FP-Max\n(0–2)", "#1B7837", 4.5),
        ("AlphaGenome\n(0–2)", "#762A83", 6.5),
    ]
    for label, color, x in boxes:
        rect = mpatches.FancyBboxPatch(
            (x - 0.8, 0.4), 1.6, 1.2,
            boxstyle="round,pad=0.1", facecolor=color, edgecolor="white",
            linewidth=1.5, alpha=0.85
        )
        ax.add_patch(rect)
        ax.text(x, 1.0, label, ha="center", va="center", fontsize=7,
                fontweight="bold", color="white")

    # Plus signs
    for x in [1.5, 3.5, 5.5]:
        ax.text(x, 1.0, "+", ha="center", va="center", fontsize=14,
                fontweight="bold", color="#333333")

    # Equals and total
    ax.text(7.5, 1.0, "=", ha="center", va="center", fontsize=14,
            fontweight="bold", color="#333333")

    total_rect = mpatches.FancyBboxPatch(
        (8.0, 0.3), 1.8, 1.4,
        boxstyle="round,pad=0.1", facecolor="#D95F0E", edgecolor="#8B4513",
        linewidth=2, alpha=0.9
    )
    ax.add_patch(total_rect)
    ax.text(8.9, 1.0, "Score\n(0–10)", ha="center", va="center", fontsize=8,
            fontweight="bold", color="white")

    # Tier labels below
    tier_info = [
        ("Gold ≥ 7", "#FFD700", "#8B6914", 8.2),
        ("Silver 4–6", "#C0C0C0", "#555555", 9.0),
        ("Bronze < 4", "#CD7F32", "#6B3A1F", 9.8),
    ]
    for label, fc, tc, x in tier_info:
        ax.text(x, 0.1, label, ha="center", va="center", fontsize=5.5,
                fontweight="bold", color=tc,
                bbox=dict(boxstyle="round,pad=0.15", facecolor=fc, edgecolor="none", alpha=0.5))


def main():
    df = pd.read_csv(RESOURCE_CSV)
    gold = df[df["tier"] == "Gold"]
    gold_com = gold[gold["variant_type"] == "common"]
    gold_rare = gold[gold["variant_type"] == "rare"]

    # For Panel C: show top Gold common (score >= 8) to keep figure manageable
    top_com = gold_com[gold_com["total_score"] >= 8].copy()

    print(f"All Gold common: {len(gold_com)}, shown (score≥8): {len(top_com)}")
    print(f"All Gold rare: {len(gold_rare)}")

    # ── Figure layout ─────────────────────────────────────────────────────────
    n_top = len(top_com)
    n_rare = len(gold_rare)
    row_h_in = 0.18  # inches per data row

    h_schematic = 1.2
    h_hist = 2.5
    h_table_com = max(n_top * row_h_in + 0.8, 2)
    h_table_rare = max(n_rare * row_h_in + 0.8, 1.5)

    fig_h = h_schematic + h_hist + h_table_com + h_table_rare + 2.0
    fig = plt.figure(figsize=(10, fig_h))

    gs = GridSpec(4, 1, figure=fig,
                  height_ratios=[h_schematic, h_hist, h_table_com, h_table_rare],
                  hspace=0.4, top=0.97, bottom=0.02, left=0.02, right=0.98)

    # Panel A: Schematic
    ax_a = fig.add_subplot(gs[0])
    ax_a.set_title("A  Credibility scorecard design", fontsize=10,
                    fontweight="bold", loc="left")
    draw_schematic(ax_a)

    # Panel B: Histogram
    ax_b = fig.add_subplot(gs[1])
    ax_b.set_title("B  Score distribution (all 227 variants)", fontsize=10,
                    fontweight="bold", loc="left")
    make_histogram(ax_b, df)

    # Panel C: Gold common scorecard table
    ax_c = fig.add_subplot(gs[2])
    draw_scorecard_table(ax_c, top_com,
                         f"C  Gold common variants with score ≥ 8 (n={n_top} of {len(gold_com)} Gold)",
                         show_pip=True)

    # Panel D: Gold rare scorecard table
    ax_d = fig.add_subplot(gs[3])
    draw_scorecard_table(ax_d, gold_rare,
                         f"D  Gold rare variants (n={n_rare})",
                         show_pip=False)

    # ── Save ──────────────────────────────────────────────────────────────────
    for ext in ["pdf", "png"]:
        out = f"{OUT_DIR}/scorecard_figure.{ext}"
        fig.savefig(out, dpi=300, bbox_inches="tight")
        print(f"Saved: {out}")

    plt.close()
    print("Done.")


if __name__ == "__main__":
    main()
