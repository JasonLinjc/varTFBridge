"""Plot equal-size eRegulon recovery and matched per-TF effects."""
import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

folder = Path(sys.argv[1])
with (folder / "summary_metrics.tsv").open() as f:
    rows = [r for r in csv.DictReader(f, delimiter="\t")
            if (r["branch"], r["rank"], r["budget"], r["subset"], r["fdr"]) ==
            ("raw", "re2g_first", "common_ge10", "all_tested_TFs", "significant")]
with (folder / "paired_differences.tsv").open() as f:
    delta = [r for r in csv.DictReader(f, delimiter="\t")
             if (r["branch"], r["rank"], r["budget"], r["subset"], r["fdr"]) ==
             ("raw", "re2g_first", "common_ge10", "all_tested_TFs", "significant")]
methods = ["DNase_peak", "DNase_footprint", "FOODIE_footprint"]
labels = ["DNase peak", "DNase footprint", "FOODIE footprint"]
colors = ["#7899a1", "#466882", "#a16c43"]
by_method = {row["method"]: row for row in rows}
fig, (ax, effect) = plt.subplots(1, 2, figsize=(9.0, 3.1))
fig.subplots_adjust(left=0.19, right=0.96, bottom=0.19, top=0.68, wspace=0.55)
for y, (method, color) in enumerate(zip(methods, colors)):
    row = by_method[method]
    rate = 100 * float(row["micro_hit_rate"])
    ax.barh(y, rate, color=color, height=0.56)
    ax.text(rate + 0.02, y, f'{row["responsive_targets"]}/{int(row["tested_targets"]):,}',
            va="center", fontsize=8)
ax.set_yticks(range(len(labels)), labels)
ax.invert_yaxis()
ax.set(xlabel="Significant TF–gene responses (%)",
       xlim=(0, max(100 * float(r["micro_hit_rate"]) for r in rows) * 1.40 + .08))
ax.set_title("Pooled recovery", fontsize=10)
effect.axvline(0, color="#999999", linewidth=1)
data = {r["comparator"]: r for r in delta}
for y, (comp, color) in enumerate(zip(methods[:2], colors[:2])):
    row = data[comp]
    x, low, high = (100 * float(row[k]) for k in ("macro_difference", "ci95_low", "ci95_high"))
    effect.errorbar(x, y, xerr=np.array([[x - low], [high - x]]), fmt="o", capsize=3, color=color)
effect.set_yticks(range(2), [f"vs {label}" for label in labels[:2]])
effect.set_ylim(1.5, -.5)
effect.set_xlabel("Mean difference across TFs (pp)")
effect.set_title("FOODIE paired difference", fontsize=10)
for axis in (ax, effect):
    axis.tick_params(axis="y", length=0)
    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)
fig.suptitle("K562 Perturb-seq recovery at matched eRegulon sizes", x=.04, y=.96,
             ha="left", fontsize=12, fontweight="bold")
row = by_method[methods[0]]
fig.text(.04, .83, f'{row["tfs"]} TFs with at least 10 eligible targets per method; BH within each TF.', fontsize=9)
for suffix in ("pdf", "png"):
    fig.savefig(folder / f"equal_size_perturbseq.{suffix}", dpi=190)
