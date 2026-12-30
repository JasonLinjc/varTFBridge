"""Show Top-1 coverage and localized ChIP support across K562 benchmark splits."""
import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

out = Path(sys.argv[1])
with (out / "coverage_support.tsv").open() as handle:
    rows = {(r["cohort"], r["comparison"], r["method"]): r
            for r in csv.DictReader(handle, delimiter="\t")
            if r["branch"] == "raw" and r["endpoint"] == "chip_at_motif"}
methods = ["DNase_peak", "DNase_footprint", "FOODIE_footprint"]
labels = ["DNase peak", "DNase footprint", "FOODIE footprint"]
colors = ["#7899a1", "#466882", "#a16c43"]
fig, axes = plt.subplots(2, 3, figsize=(10.9, 5.0), sharex=True, sharey=True)
fig.subplots_adjust(left=0.19, right=0.97, bottom=0.12, top=0.77, wspace=0.19, hspace=0.35)
settings = [
    ("natural", "coverage", "Assignment coverage", "assignments", "denominator"),
    ("equal_budget", "support_rate", "ChIP support · equal output", "supported", "assignments"),
    ("same_pairs_all_three", "support_rate", "ChIP support · same pairs", "supported", "assignments"),
]
cohorts = [("heldout_all", "Held-out · 1,918 pairs"), ("training_all", "Training · 10,356 pairs")]
for i, (cohort, caption) in enumerate(cohorts):
    for j, (comparison, metric, title, numerator, denominator) in enumerate(settings):
        ax = axes[i, j]
        for y, (method, color) in enumerate(zip(methods, colors)):
            row = rows[cohort, comparison, method]
            value = 100 * float(row[metric])
            ax.barh(y, value, height=0.58, color=color)
            ax.text(value + 1.5, y, f'{int(row[numerator]):,}/{int(row[denominator]):,}',
                    va="center", fontsize=7.5)
        ax.set(xlim=(0, 114), xticks=[0, 25, 50, 75, 100])
        ax.set_yticks(np.arange(len(labels)), labels)
        if i == 0:
            ax.set_title(title, fontsize=9.5, pad=18)
        else:
            ax.set_xlabel("Percent")
        for spine in ("top", "right", "left"):
            ax.spines[spine].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axes[i, 0].text(-0.65, 1.08, caption, transform=axes[i, 0].transAxes, fontsize=9, fontweight="bold")
axes[0, 0].invert_yaxis()
fig.suptitle("Top-1 TF assignments across all tested K562 CRE–gene pairs", x=0.04, y=0.97,
             ha="left", fontsize=12, fontweight="bold")
for suffix in ("png", "pdf"):
    fig.savefig(out / f"top1_tf_full_dataset.{suffix}", dpi=180)
