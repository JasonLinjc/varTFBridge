"""Draw a comparison from the small, validated ChIP support summary."""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def draw_comparison(summary, panel, out, strict):
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "font.size": 9})
    fig, (ax_rates, ax_effect) = plt.subplots(1, 2, figsize=(8.7, 4.9), sharey=True)
    fig.subplots_adjust(left=0.16, right=0.97, top=0.76, bottom=0.13, wspace=0.13)
    ys = np.arange(len(panel))
    primary = summary.query("scope == 'union' and endpoint == 'primary_peak'").set_index("tf").loc[list(panel)]
    ax_rates.barh(ys - 0.16, 100 * primary.fp_support_rate, height=0.29, color="#25476B", label="Inside raw footprint")
    ax_rates.barh(ys + 0.16, 100 * primary.control_support_rate, height=0.29, color="#A0B8C6", label="Matched outside footprint")
    ax_rates.set(yticks=ys, yticklabels=[f"{tf}  ({n:,})" for tf, n in zip(panel, primary.pairs)], xlim=(0, 100), xlabel="Cognate ChIP peak support (%)")
    ax_rates.invert_yaxis()
    ax_rates.legend(loc="lower left", bbox_to_anchor=(0, 1.01), frameon=False, fontsize=8, borderaxespad=0)
    ax_effect.axvline(0, color="#777777", linewidth=1)
    settings = [
        ("union", "primary_peak", -0.19, "o", "#25476B", "Primary ChIP"),
        ("both_replicates", "primary_peak", 0, "s", "#557F67", "Both DNase replicates"),
        ("union", "alternate_peak", 0.19, "^", "#A3693C", "Second ChIP dataset"),
    ]
    limits = (-40, 38) if strict else (-30, 60)
    for scope, endpoint, offset, marker, color, label in settings:
        data = summary[(summary.scope == scope) & (summary.endpoint == endpoint)].set_index("tf")
        for i, tf in enumerate(panel):
            if tf not in data.index:
                continue
            row = data.loc[tf]
            low, high = 100 * row.ci95_low, 100 * row.ci95_high
            point = 100 * row.delta
            left, right = max(limits[0] + 1, low), min(limits[1] - 1, high)
            ax_effect.errorbar(
                point, i + offset,
                xerr=np.array([[point - left], [right - point]]),
                fmt=marker, markersize=4.5, capsize=2, linewidth=1, color=color,
                markerfacecolor=color if row.balance_le_0_1 else "white",
                label=label if i == 0 else None,
            )
            if low < limits[0]:
                ax_effect.plot(left, i + offset, marker="<", color=color, markersize=4)
            if high > limits[1]:
                ax_effect.plot(right, i + offset, marker=">", color=color, markersize=4)
    ax_effect.set(xlim=limits, xlabel="Paired difference (percentage points)")
    ax_effect.legend(loc="lower left", bbox_to_anchor=(0, 1.01), frameon=False, fontsize=8, borderaxespad=0)
    for ax in (ax_rates, ax_effect):
        for spine in ("top", "right", "left"):
            ax.spines[spine].set_visible(False)
        ax.tick_params(axis="y", length=0)
    fig.suptitle("Cognate TF ChIP support at matched K562 motif occurrences", x=0.04, y=0.96, ha="left", fontsize=12, fontweight="bold")
    fig.savefig(out / "chip_matched_comparison.pdf")
    fig.savefig(out / "chip_matched_comparison.png", dpi=200)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    manifest = json.loads(Path(sys.argv[2]).read_text())
    data = pd.read_csv(folder / "chip_matched_summary.tsv", sep="\t")
    draw_comparison(data, manifest, folder, "--strict" in sys.argv[3:])
