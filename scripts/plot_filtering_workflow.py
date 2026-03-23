#!/usr/bin/env python3
"""Generate Supplementary Fig. 4: Filtering workflow funnel diagram.

Nature-style static figure with Arial font, muted professional colour palette,
clean lines, and no decorative elements.
"""

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch
import matplotlib as mpl

# ── Global font ─────────────────────────────────────────────────────
mpl.rcParams["font.family"] = "Arial"
mpl.rcParams["font.size"] = 9
mpl.rcParams["pdf.fonttype"] = 42   # editable text in PDF
mpl.rcParams["ps.fonttype"] = 42

# ── Layout constants ────────────────────────────────────────────────
FIG_W, FIG_H = 10, 14
BOX_W, BOX_H = 3.6, 0.68
ARROW_COLOR = "#333333"

# Nature-friendly muted palette
C_BLUE = "#3B7DD8"       # common variant boxes
C_BLUE_LIGHT = "#D6E4F0"  # common box fill (light)
C_ORANGE = "#D97B3B"     # rare variant boxes
C_ORANGE_LIGHT = "#F5E0CC"
C_PURPLE = "#6B5BAE"     # merge / convergent
C_PURPLE_LIGHT = "#E2DDF0"
C_GREEN = "#2E8B57"      # final
C_GREEN_LIGHT = "#D4EDDA"
C_GREY = "#444444"       # labels / annotations

LEFT_X = 2.5
RIGHT_X = 7.5
MERGE_X = 5.0


def draw_box(ax, cx, cy, text, fill, edge, w=BOX_W, h=BOX_H,
             fontsize=8, fontweight="normal", textcolor="#1a1a1a"):
    """Rounded rectangle with thin border — Nature style."""
    box = FancyBboxPatch(
        (cx - w / 2, cy - h / 2), w, h,
        boxstyle="round,pad=0.08",
        facecolor=fill, edgecolor=edge, linewidth=1.0, zorder=3,
    )
    ax.add_patch(box)
    ax.text(cx, cy, text, ha="center", va="center", fontsize=fontsize,
            fontweight=fontweight, color=textcolor, zorder=4,
            linespacing=1.2, family="Arial")


def arrow(ax, x1, y1, x2, y2, color=ARROW_COLOR, lw=1.0, head_w=5, head_l=4):
    """Simple straight arrow."""
    ax.annotate(
        "", xy=(x2, y2), xytext=(x1, y1),
        arrowprops=dict(
            arrowstyle=f"-|>,head_width={head_w / 72},head_length={head_l / 72}",
            color=color, lw=lw, shrinkA=0, shrinkB=0,
        ),
        zorder=2,
    )


def side_label(ax, x, y, text, side="left"):
    """Place a small annotation label beside an arrow."""
    ha = "right" if side == "left" else "left"
    offset = -0.12 if side == "left" else 0.12
    ax.text(x + offset, y, text, ha=ha, va="center",
            fontsize=6.5, color=C_GREY, style="italic", family="Arial",
            zorder=4)


def main():
    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    ax.set_xlim(0, FIG_W)
    ax.set_ylim(0, FIG_H)
    ax.axis("off")

    # ── Branch headers ──────────────────────────────────────────────
    y_top = FIG_H - 0.8
    ax.text(LEFT_X, y_top, "Common variants (MAF \u2265 0.1%)",
            ha="center", va="center", fontsize=10, fontweight="bold",
            color=C_BLUE, family="Arial")
    ax.text(RIGHT_X, y_top, "Rare variants (MAF < 0.1%)",
            ha="center", va="center", fontsize=10, fontweight="bold",
            color=C_ORANGE, family="Arial")

    # ── Common variant pipeline ─────────────────────────────────────
    y0 = FIG_H - 1.7
    gap = 1.25

    com_labels = [
        "13,065,104 GWFM SNPs\n(15 blood traits)",
        "60,450 credible set variants\n(PIP > 0.1, 13 erythroid traits)",
        "1,087 variants in\nK562 FOODIE footprints",
        "839 variants with\naltered TF binding",
        "209 common variants\n(195 genes, 330 TFs)",
    ]
    com_filters = [
        "Genome-wide\nfine-mapping",
        "Footprint\nintersection",
        "VAR2TFBS",
        "ABC-FP-Max\n+ credible set",
    ]

    cy_list = []
    for i, label in enumerate(com_labels):
        cy = y0 - i * gap
        fw = "bold" if i == len(com_labels) - 1 else "normal"
        draw_box(ax, LEFT_X, cy, label, C_BLUE_LIGHT, C_BLUE, fontweight=fw)
        cy_list.append(cy)

    for i in range(len(com_labels) - 1):
        arrow(ax, LEFT_X, cy_list[i] - BOX_H / 2,
              LEFT_X, cy_list[i + 1] + BOX_H / 2)
        my = (cy_list[i] - BOX_H / 2 + cy_list[i + 1] + BOX_H / 2) / 2
        side_label(ax, LEFT_X - BOX_W / 2, my, com_filters[i], side="left")

    # ── Rare variant pipeline ───────────────────────────────────────
    rare_labels = [
        "490,640 UKB participants\n\u00d7 K562 footprints",
        "23 significant footprints\n(Bonferroni correction)",
        "23 driver variants\n(leave-one-out analysis)",
        "19 variants with\naltered TF binding",
        "18 rare variants\n(14 genes, 98 TFs)",
    ]
    rare_filters = [
        "Burden test",
        "Leave-one-\nvariant-out",
        "VAR2TFBS",
        "ABC-FP-Max",
    ]

    ry_list = []
    for i, label in enumerate(rare_labels):
        cy = y0 - i * gap
        fw = "bold" if i == len(rare_labels) - 1 else "normal"
        draw_box(ax, RIGHT_X, cy, label, C_ORANGE_LIGHT, C_ORANGE, fontweight=fw)
        ry_list.append(cy)

    for i in range(len(rare_labels) - 1):
        arrow(ax, RIGHT_X, ry_list[i] - BOX_H / 2,
              RIGHT_X, ry_list[i + 1] + BOX_H / 2)
        my = (ry_list[i] - BOX_H / 2 + ry_list[i + 1] + BOX_H / 2) / 2
        side_label(ax, RIGHT_X + BOX_W / 2, my, rare_filters[i], side="right")

    # ── Merge box ───────────────────────────────────────────────────
    merge_y = cy_list[-1] - gap * 1.05
    merge_w = 4.4
    draw_box(ax, MERGE_X, merge_y,
             "227 variant\u2013TFBS\u2013gene\nregulatory hypotheses",
             C_PURPLE_LIGHT, C_PURPLE, w=merge_w, h=0.78,
             fontsize=9, fontweight="bold")

    # Diagonal arrows to merge
    arrow(ax, LEFT_X + 0.4, cy_list[-1] - BOX_H / 2,
          MERGE_X - merge_w / 2 + 0.3, merge_y + 0.78 / 2, lw=1.2)
    arrow(ax, RIGHT_X - 0.4, ry_list[-1] - BOX_H / 2,
          MERGE_X + merge_w / 2 - 0.3, merge_y + 0.78 / 2, lw=1.2)

    # ── Convergent-evidence filters ─────────────────────────────────
    filt_top_y = merge_y - 0.95
    ax.text(MERGE_X, filt_top_y + 0.15,
            "Convergent-evidence filters",
            ha="center", va="center", fontsize=9.5, fontweight="bold",
            color=C_PURPLE, family="Arial")

    arrow(ax, MERGE_X, merge_y - 0.78 / 2,
          MERGE_X, filt_top_y + 0.35, lw=1.2, color=C_PURPLE)

    filt_labels = [
        "TFBS altered (Disrupt / Create /\nIncrease / Decrease)",
        "TF expressed in K562 (TPM \u2265 1)",
        "AlphaGenome epigenomic impact\n(|quantile| > 0.95)",
    ]
    filt_gap = 0.82
    filt_y0 = filt_top_y - 0.55

    fy_list = []
    for i, label in enumerate(filt_labels):
        cy = filt_y0 - i * filt_gap
        draw_box(ax, MERGE_X, cy, label, C_PURPLE_LIGHT, C_PURPLE,
                 w=merge_w, fontsize=7.5)
        fy_list.append(cy)

    for i in range(len(filt_labels) - 1):
        arrow(ax, MERGE_X, fy_list[i] - BOX_H / 2,
              MERGE_X, fy_list[i + 1] + BOX_H / 2, color=C_PURPLE)

    # Arrow from header to first filter
    arrow(ax, MERGE_X, filt_top_y - 0.1,
          MERGE_X, fy_list[0] + BOX_H / 2, color=C_PURPLE)

    # ── Dashed enclosure ────────────────────────────────────────────
    enc_pad = 0.25
    enc_x = MERGE_X - merge_w / 2 - enc_pad
    enc_y = fy_list[-1] - BOX_H / 2 - enc_pad
    enc_w = merge_w + 2 * enc_pad
    enc_h = (filt_top_y + 0.35) - enc_y + enc_pad
    rect = mpatches.FancyBboxPatch(
        (enc_x, enc_y), enc_w, enc_h,
        boxstyle="round,pad=0.1",
        facecolor="none", edgecolor=C_PURPLE,
        linewidth=1.0, linestyle="--", alpha=0.4, zorder=1,
    )
    ax.add_patch(rect)

    # ── Final result ────────────────────────────────────────────────
    final_y = fy_list[-1] - 1.15
    draw_box(ax, MERGE_X, final_y,
             "113 high-confidence variants\n(104 common + 9 rare)",
             C_GREEN_LIGHT, C_GREEN, w=merge_w, h=0.78,
             fontsize=10, fontweight="bold", textcolor=C_GREEN)

    arrow(ax, MERGE_X, fy_list[-1] - BOX_H / 2,
          MERGE_X, final_y + 0.78 / 2, lw=1.5, color=C_GREEN)

    # ── Save ────────────────────────────────────────────────────────
    out_png = "manuscript/supplementary/Supplementary_Fig_4_filtering_workflow.png"
    out_pdf = "manuscript/supplementary/Supplementary_Fig_4_filtering_workflow.pdf"
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
    print(f"Saved: {out_png}")
    print(f"Saved: {out_pdf}")
    plt.close()


if __name__ == "__main__":
    main()
