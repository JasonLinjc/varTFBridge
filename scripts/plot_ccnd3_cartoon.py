#!/usr/bin/env python3
"""Generate Supplementary Fig. 5: CCND3/rs112233623 cartoon.

Top-to-bottom cascade contrasting previous findings (grey) with
varTFBridge mechanistic resolution (coloured).
Nature style, Arial font.
"""

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import matplotlib as mpl

# ── Global ──────────────────────────────────────────────────────────
mpl.rcParams["font.family"] = "Arial"
mpl.rcParams["font.size"] = 9
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42

FIG_W, FIG_H = 10, 16
CX = 5.0  # centre x

# Colours
GREY_FILL = "#E8E8E8"
GREY_EDGE = "#999999"
GREY_TEXT = "#555555"
GAP_COLOR = "#B8860B"  # dark goldenrod for gap
RED = "#C0392B"
BLUE = "#2C6FAC"
GREEN = "#27864E"
ORANGE = "#D4790E"
PURPLE = "#7B3FA0"
TEAL = "#1A8A7D"


def box(ax, cx, cy, text, fill, edge, w=6.0, h=0.62,
        fontsize=9, fontweight="normal", textcolor="#1a1a1a", alpha=1.0):
    b = FancyBboxPatch(
        (cx - w / 2, cy - h / 2), w, h,
        boxstyle="round,pad=0.08",
        facecolor=fill, edgecolor=edge, linewidth=1.0,
        alpha=alpha, zorder=3,
    )
    ax.add_patch(b)
    ax.text(cx, cy, text, ha="center", va="center", fontsize=fontsize,
            fontweight=fontweight, color=textcolor, zorder=4,
            linespacing=1.2, family="Arial")
    return cy


def arr(ax, x1, y1, x2, y2, color="#333", lw=1.0):
    ax.annotate(
        "", xy=(x2, y2), xytext=(x1, y1),
        arrowprops=dict(
            arrowstyle="-|>,head_width=0.08,head_length=0.06",
            color=color, lw=lw, shrinkA=0, shrinkB=0,
        ), zorder=2,
    )


def side_note(ax, cx, cy, text, side="right", color="#666", w=6.0):
    """Small annotation label pointing to a box from the side."""
    if side == "right":
        x = cx + w / 2 + 0.15
        ha = "left"
    else:
        x = cx - w / 2 - 0.15
        ha = "right"
    ax.text(x, cy, text, ha=ha, va="center", fontsize=7, color=color,
            style="italic", family="Arial", zorder=4)


def main():
    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    ax.set_xlim(0, FIG_W)
    ax.set_ylim(0, FIG_H)
    ax.axis("off")

    bw = 6.5  # box width
    bh = 0.58  # box height

    # ════════════════════════════════════════════════════════════════
    # TOP: Previous findings (grey)
    # ════════════════════════════════════════════════════════════════
    y = FIG_H - 0.6
    ax.text(CX, y, "Previous findings",
            ha="center", va="center", fontsize=13, fontweight="bold",
            color=GREY_TEXT, family="Arial")
    ax.text(CX, y - 0.35, "Sankaran et al. 2012; Ulirsch et al. 2016",
            ha="center", va="center", fontsize=8, color=GREY_TEXT,
            style="italic", family="Arial")

    gap = 0.95
    y0 = y - 1.1

    known = [
        "Erythroid-specific enhancer in CCND3 intron 3\n(luciferase reporter assay in K562)",
        "Two causal variants fine-mapped at the enhancer\nrs9349205 (PP = 0.94)  +  rs112233623 (PP = 0.99)",
        "GATA1 and TAL1 ChIP-seq peaks overlap the enhancer\n(K562 and primary erythroid progenitors)",
        "ATAC-seq confirms erythroid-specific\nopen chromatin at the locus",
    ]

    known_ys = []
    for i, text in enumerate(known):
        cy = y0 - i * gap
        box(ax, CX, cy, text, GREY_FILL, GREY_EDGE, w=bw, h=bh,
            fontsize=8.5, textcolor=GREY_TEXT)
        known_ys.append(cy)

    for i in range(len(known) - 1):
        arr(ax, CX, known_ys[i] - bh / 2,
            CX, known_ys[i + 1] + bh / 2, color=GREY_EDGE)

    # ════════════════════════════════════════════════════════════════
    # MIDDLE: Mechanistic gap
    # ════════════════════════════════════════════════════════════════
    gap_y = known_ys[-1] - 1.1

    # Dashed line
    ax.plot([CX - 3.0, CX + 3.0], [gap_y, gap_y],
            ls="--", lw=2, color=GAP_COLOR, alpha=0.7, zorder=2)
    # Question marks
    ax.text(CX, gap_y + 0.30, "? ? ?",
            ha="center", va="center", fontsize=18, fontweight="bold",
            color=GAP_COLOR, family="Arial", zorder=3)
    ax.text(CX, gap_y - 0.30,
            "Which TF motif is disrupted?  What is the regulatory cascade?",
            ha="center", va="center", fontsize=8.5, color=GAP_COLOR,
            style="italic", family="Arial", zorder=3)

    # Bridge arrow
    arr(ax, CX, gap_y - 0.55, CX, gap_y - 0.85, color=GAP_COLOR, lw=1.5)

    # ════════════════════════════════════════════════════════════════
    # BOTTOM: varTFBridge resolves (coloured cascade)
    # ════════════════════════════════════════════════════════════════
    resolve_y = gap_y - 1.15
    ax.text(CX, resolve_y, "varTFBridge resolves",
            ha="center", va="center", fontsize=13, fontweight="bold",
            color=BLUE, family="Arial")

    cascade_gap = 0.88
    cy0 = resolve_y - 0.75

    # Each step: (text, fill, edge, textcolor, side_annotation)
    steps = [
        ("rs112233623 (C \u2192 T) disrupts\nGATA1::TAL1 co-binding motif (JASPAR MA0140.2)",
         "#FADBD8", RED, RED,
         ("FOODIE footprint\n+ VAR2TFBS", "left")),

        ("Loss of GATA1 / TAL1 binding\nat erythroid enhancer",
         "#D6EAF8", BLUE, BLUE,
         ("ChIP-seq\nvalidation", "right")),

        ("Loss of EP300 co-activator recruitment",
         "#D6EAF8", BLUE, BLUE,
         (None, None)),

        ("Reduced H3K27ac + chromatin closing\n(AlphaGenome H3K27ac quantile < 0)",
         "#D5F5E3", GREEN, GREEN,
         ("AlphaGenome\nprediction", "right")),

        ("Reduced CCND3 enhancer activity\n\u2192 decreased expression",
         "#FDEBD0", ORANGE, ORANGE,
         ("ABC-FP-Max\nvariant\u2013gene linkage", "left")),

        ("\u2193 RBC count    \u2191 erythrocyte size (MCV)\n(10 erythroid traits, PIP = 1.0)",
         "#E8DAEF", PURPLE, PURPLE,
         ("GWFM\nfine-mapping", "left")),
    ]

    step_ys = []
    for i, (text, fill, edge, tcol, (note, side)) in enumerate(steps):
        cy = cy0 - i * cascade_gap
        box(ax, CX, cy, text, fill, edge, w=bw, h=bh,
            fontsize=8.5, textcolor=tcol, fontweight="bold" if i == 0 or i == len(steps) - 1 else "normal")
        step_ys.append(cy)
        if note:
            side_note(ax, CX, cy, note, side=side, color=edge, w=bw)

    for i in range(len(steps) - 1):
        arr(ax, CX, step_ys[i] - bh / 2,
            CX, step_ys[i + 1] + bh / 2, color="#333", lw=1.2)

    # ── Decorative bracket around cascade ───────────────────────────
    bracket_x = CX - bw / 2 - 0.25
    bracket_top = step_ys[0] + bh / 2 + 0.15
    bracket_bot = step_ys[-1] - bh / 2 - 0.15
    rect = mpatches.FancyBboxPatch(
        (bracket_x, bracket_bot), bw + 0.5, bracket_top - bracket_bot,
        boxstyle="round,pad=0.1",
        facecolor="none", edgecolor=BLUE, linewidth=1.0,
        linestyle="--", alpha=0.3, zorder=1,
    )
    ax.add_patch(rect)

    # ── Save ────────────────────────────────────────────────────────
    out_png = "manuscript/supplementary/Supplementary_Fig_5_ccnd3_cartoon.png"
    out_pdf = "manuscript/supplementary/Supplementary_Fig_5_ccnd3_cartoon.pdf"
    fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
    print(f"Saved: {out_png}")
    print(f"Saved: {out_pdf}")
    plt.close()


if __name__ == "__main__":
    main()
