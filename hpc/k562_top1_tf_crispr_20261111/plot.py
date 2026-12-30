"""Render the coverage and localized ChIP support summaries."""
import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

out = Path(sys.argv[1])
with (out / "coverage_support.tsv").open() as handle:
    rows = {(r["comparison"], r["method"]): r for r in csv.DictReader(handle, delimiter="\t")
            if (r["branch"], r["cohort"], r["endpoint"]) == ("raw", "all_CRISPR_positive", "chip_at_motif")}
methods = ["DNase_peak", "DNase_footprint", "FOODIE_footprint"]
labels = ["DNase peak", "DNase footprint", "FOODIE footprint"]
colors = ["#7899a1", "#466882", "#a16c43"]
fig, axes = plt.subplots(1, 3, figsize=(10.3, 3.1), sharey=True)
fig.subplots_adjust(left=0.18, right=0.96, bottom=0.20, top=0.72, wspace=0.26)
settings = [
    ("natural", "coverage", "Native assignment coverage", "assignments", "denominator"),
    ("equal_budget", "support_rate", "Equal number of assignments", "supported", "assignments"),
    ("same_pairs_all_three", "support_rate", "Same CRE–gene pairs", "supported", "assignments"),
]
for ax, (comparison, metric, title, numerator, denominator) in zip(axes, settings):
    for y, (method, color) in enumerate(zip(methods, colors)):
        row = rows[comparison, method]
        v = 100 * float(row[metric]) if row[metric] else np.nan
        ax.barh(y, v if np.isfinite(v) else 0, height=0.56, color=color)
        ax.text((v if np.isfinite(v) else 0) + 2, y, f'{row[numerator]}/{row[denominator]}',
                va="center", fontsize=8)
    ax.set(xlim=(0, 111), xlabel="Percent", title=title, xticks=[0, 25, 50, 75, 100])
    ax.set_yticks(range(len(labels)), labels)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="y", length=0)
axes[0].invert_yaxis()
fig.suptitle("Top-1 TF ChIP support at CRISPR-positive K562 CRE–gene pairs", x=0.03, y=0.96,
             ha="left", fontsize=12, fontweight="bold")
fig.text(0.03, 0.83, "Localized support requires the selected motif center to overlap a cognate ChIP peak", fontsize=9)
for suffix in ("png", "pdf"):
    fig.savefig(out / f"top1_tf_chip_comparison.{suffix}", dpi=200)
