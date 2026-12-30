"""Render the two enrichment analyses from the exported, QC-preserving tables."""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
import numpy as np


out = Path(sys.argv[1])
def load(name):
    with (out / name).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


rows = load("blood29_sldsc.tsv")
lookup = {(r["trait"], r["cell"], r["annotation"]): r for r in rows}
traits = ("rbc hgb hct mcv mch mchc rdw_cv mscv ret ret_p irf hlr hlr_p mrv "
          "wbc neut neut_p lym lym_p mono mono_p eo eo_p baso baso_p plt pct pdw mpv").split()
cells = ["K562", "GM12878", "HepG2"]
annotations = ["FPraw", "FP10", "NDRraw"]
plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42})
fig = plt.figure(figsize=(11.4, 8.6), layout="constrained")
grid = fig.add_gridspec(1, 4, width_ratios=[1, 1, 1, 2.7], wspace=.09)
axes = []
norm = Normalize(1 - 52.525507166032945, 1 + 52.525507166032945)
for i, (ann, title) in enumerate(zip(annotations, ["Raw footprint", "Footprint ±10 bp", "NDR"])):
    ax = fig.add_subplot(grid[0, i])
    axes.append(ax)
    values = np.ma.masked_all((len(traits), len(cells)))
    for y, trait in enumerate(traits):
        for x, cell in enumerate(cells):
            r = lookup[(trait, cell, ann)]
            if r["qc_flags"].strip():
                continue
            values[y, x] = float(r["Enrichment"])
            if float(r["Enrichment_p"]) < .05:
                star = float(r["q_three_annotations_5166"]) < .05
                ax.plot(x, y, marker="*" if star else "o", color="white",
                        markeredgecolor="#555555", markeredgewidth=.32,
                        markersize=9 if star else 3.6, linestyle="none")
    im = ax.imshow(values, cmap="RdBu_r", norm=norm, aspect="auto", interpolation="nearest")
    ax.set_title(title, fontsize=10)
    ax.set_xticks(range(3), labels=cells, rotation=55, ha="right")
    ax.set_yticks(range(29))
    ax.set_yticklabels([t.upper().replace("RDW_CV", "RDW-CV").replace("_P", " %") for t in traits] if i == 0 else [])
    for boundary in (7.5, 13.5, 24.5):
        ax.axhline(boundary, color="black", linewidth=.6)
    ax.tick_params(length=0)
cb = fig.colorbar(im, ax=axes, location="bottom", shrink=.8, pad=.01, aspect=35, extend="both")
cb.set_label("S-LDSC heritability enrichment (fold)")
ax = fig.add_subplot(grid[0, 3])
motifs = load("motif_chip.tsv")
for j, r in enumerate(motifs):
    y = len(motifs) - j
    a, b = [100 * float(r[k]) for k in ("fp_support_rate", "control_support_rate")]
    ax.plot([a, b], [y, y], lw=2, color="#aab8c2")
    ax.plot(b, y, "o", mfc="white", mec="#516575", ms=7)
    ax.plot(a, y, "o", color="#176e71", ms=7)
    if float(r["block_q_bh7"]) < .05:
        ax.text(max(a, b), y + .15, "*", ha="center", fontsize=13)
ax.set_yticks(range(len(motifs), 0, -1), labels=[
    f"{r['tf']}   {r['pairs']} pairs ({100 * float(r['retention']):.1f}%)" for r in motifs])
ax.set_ylim(.3, len(motifs) + .7)
ax.set_xlim(0, 101)
ax.set_xlabel("Motif centers in cognate ChIP peaks (%)")
ax.set_title("K562 TF occupancy", fontsize=11)
ax.spines[["top", "right", "left"]].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.grid(axis="x", alpha=.15)
ax.legend(handles=[Line2D([], [], linestyle="", marker="o", color="#176e71", label="Inside raw footprint"),
                   Line2D([], [], linestyle="", marker="o", mfc="white", mec="#516575", label="Matched outside")],
          loc="lower center", bbox_to_anchor=(.5, -.12), frameon=False, fontsize=8)
fig.suptitle("Blood-trait heritability and K562 TF occupancy", fontsize=15)
fig.savefig(out / "Figure_2_enrichment.pdf")
fig.savefig(out / "Figure_2_enrichment.png", dpi=160)
