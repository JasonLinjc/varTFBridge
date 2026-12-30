"""Plot held-out K562 threshold precision and recall from the collected summary."""
import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

folder = Path(sys.argv[1])
with (folder / "benchmark_metrics.tsv").open() as handle:
    rows = [r for r in csv.DictReader(handle, delimiter="\t")
            if r["rule"] == "any_overlap" and r["subset"] == "heldout"]
labels = {
    "rE2G": "DNase-only rE2G",
    "rE2G_raw_FP": "+ raw FOODIE footprint",
    "rE2G_network": "+ FOODIE network",
    "rE2G_resolved_network": "+ resolved TF identity",
}
fig, axes = plt.subplots(1, 2, figsize=(8, 3.05), sharey=True)
fig.subplots_adjust(left=0.27, right=0.95, bottom=0.20, top=0.75, wspace=0.22)
for ax, metric, denominator in zip(axes, ("precision", "recall"), ("calls", "positives")):
    for y, row in enumerate(rows):
        value = 100 * float(row[metric])
        ax.barh(y, value, color="#315675" if y == 0 else "#8aabaf", height=0.58)
        ax.text(value + 2, y, f'{row["true_positives"]}/{row[denominator]}', va="center", fontsize=8)
    ax.set(xlim=(0, 100), xlabel=f"{metric.title()} (%)", xticks=[0, 25, 50, 75, 100])
    ax.set_yticks(range(len(rows)), [labels[r["method"]] for r in rows])
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="y", length=0)
axes[0].invert_yaxis()
fig.suptitle("K562 CRE–gene predictions in held-out CRISPR screens",
             x=0.035, y=0.95, ha="left", fontsize=12, fontweight="bold")
fig.text(0.035, 0.83, "1,918 tested element–gene pairs, 118 positives", fontsize=9)
for extension in ("pdf", "png"):
    fig.savefig(folder / f"heldout_k562_precision_recall.{extension}", dpi=180)
