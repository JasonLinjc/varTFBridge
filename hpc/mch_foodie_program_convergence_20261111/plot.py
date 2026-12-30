"""Plot P40 observed program share and tightly matched background."""
import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

out = Path(sys.argv[1])
with (out / "tight_p40/program_tests.tsv").open() as f:
    rows = {(r["genetics"], r["scope"], r["removal"], r["annotation"]): r
            for r in csv.DictReader(f, delimiter="\t") if r["role"] == "member" and r["r2"] == "0.1"}
methods = ["rE2G", "DNase_peak", "DNase_footprint", "FOODIE"]
labels = ["rE2G", "DNase peak", "DNase footprint", "FOODIE"]
colors = ["#a1a7ab", "#7899a1", "#466882", "#a16c43"]
fig, axes = plt.subplots(2, 3, figsize=(10.3, 5.4), sharex=True, sharey=True)
fig.subplots_adjust(left=.18, right=.96, bottom=.12, top=.75, hspace=.42, wspace=.18)
settings = [
    ("all_LD", "full", "All eligible LD units"),
    ("common_LD", "full", "Same covered LD units"),
    ("common_LD", "drop_dominant", "Same units, drop largest"),
]
for i, genetic in enumerate(("FINEMAP", "GCTB")):
    for j, (scope, removal, title) in enumerate(settings):
        ax = axes[i, j]
        for k, (method, color) in enumerate(zip(methods, colors)):
            row = rows[genetic, scope, removal, method]
            observed, null = (100 * float(row[m]) for m in ("observed_share", "null_share"))
            ax.barh(k, observed, height=.55, color=color)
            ax.plot(null, k, marker="D", color="#171d22", markersize=3.5)
        ax.set_yticks(range(4), labels)
        ax.set(xlim=(0, 14), xticks=[0, 5, 10])
        ax.tick_params(axis="y", length=0)
        if i == 0:
            ax.set_title(title, fontsize=9.5)
        else:
            ax.set_xlabel("P40 share (%)")
        for side in ("left", "top", "right"):
            ax.spines[side].set_visible(False)
    axes[i, 0].text(-.58, 1.02, genetic, transform=axes[i, 0].transAxes, fontsize=9, fontweight="bold")
axes[0, 0].invert_yaxis()
fig.suptitle("MCH convergence on the K562 hemoglobin synthesis program", x=.04, y=.97,
             ha="left", fontsize=12, fontweight="bold")
fig.legend(handles=[Patch(color="#7899a1", label="Observed share"),
                    Line2D([], [], marker="D", linestyle="none", color="#171d22", label="Matched null mean")],
           loc="upper left", bbox_to_anchor=(.035, .91), frameon=False, ncol=2, fontsize=8)
for suffix in ("pdf", "png"):
    fig.savefig(out / f"mch_hemoglobin_convergence.{suffix}", dpi=200)
