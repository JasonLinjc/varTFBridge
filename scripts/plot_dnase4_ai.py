#!/usr/bin/env python3
"""Native-effect sensitivity plots; intervals are context ranges, not confidence intervals."""
import argparse
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/dnase4_matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd


ORDER = ["rs147899431", "rs117111916", "rs115730158", "rs183034862"]
GENES = {"rs147899431": "RWDD1", "rs117111916": "DDX39A / alternatives",
         "rs115730158": "RAI14", "rs183034862": "CERS6"}


def main(a):
    d = pd.read_csv(a.input, sep="\t")
    assert len(d) == 24
    panels = [("legnet", "LentiMPRA"), ("malinois", "MPRA"),
              ("chrombpnet", "ATAC"), ("cherimoya", "ATAC"),
              ("chrombpnet", "DNASE"), ("cherimoya", "DNASE")]
    fig, axes = plt.subplots(3, 2, figsize=(13.6, 10.2))
    labels = [rs + "  " + GENES[rs] for rs in ORDER]
    for ax, (model, assay) in zip(axes.flat, panels):
        g = d.loc[d.model.eq(model) & d.assay.eq(assay)].set_index("gwfm_ids").loc[ORDER]
        ax.axvline(0, color="#a8aeb5", linewidth=1, zorder=0)
        for i, (_, row) in enumerate(g.iterrows()):
            color = "#b64646" if not row.all_context_sign_stable else "#9aa6b2"
            ax.plot([row.all_context_effect_min, row.all_context_effect_max], [i, i], color=color, linewidth=3, zorder=1)
            ax.scatter(row.effect, i, color="#245b86", marker="o", s=42, zorder=3)
            ax.scatter(row.reverse_effect, i, color="#d78032", marker="^", s=46, zorder=3)
        ax.set_yticks(range(4), labels=labels, fontsize=9)
        ax.invert_yaxis()
        ax.set_title(f"{model.capitalize()} | {assay}", fontsize=12, loc="left", fontweight="bold")
        ax.set_xlabel("ALT - REF (native reporter units)" if model in ("legnet", "malinois") else "Predicted count log2(ALT/REF), +1 pseudocount", fontsize=9)
        ax.grid(axis="x", alpha=.15)
        ax.spines[["top", "right"]].set_visible(False)
        ax.margins(x=.12, y=.24)
    fig.suptitle("Four candidates: native AI effects and context sensitivity", fontsize=16, x=.04, ha="left", y=.99)
    handles = [Line2D([0], [0], marker="o", color="none", markerfacecolor="#245b86", markersize=7, label="Centered forward (primary)"),
               Line2D([0], [0], marker="^", color="none", markerfacecolor="#d78032", markersize=7, label="Centered reverse"),
               Line2D([0], [0], color="#9aa6b2", linewidth=3, label="All tested context effects"),
               Line2D([0], [0], color="#b64646", linewidth=3, label="Context range crosses zero")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.035, .965), ncol=2, frameon=False, fontsize=10)
    fig.text(.04, .017, "Reporter: 3 positions x 2 orientations; accessibility: centered x 2 orientations.\nRanges are sensitivity results, not confidence intervals. Each panel uses its own native scale; predicted effects are not experimental validation.", fontsize=9, color="#495463")
    fig.tight_layout(rect=(.02, .06, 1, .885), h_pad=2.2, w_pad=2.5)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out, dpi=180)
    fig.savefig(a.out.with_suffix(".pdf"))
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    main(p.parse_args())
