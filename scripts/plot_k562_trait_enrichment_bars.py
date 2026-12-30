#!/usr/bin/env python3
"""Plot trait-level S-LDSC enrichment for seven K562 annotations."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from plot_k562_trait_heritability_bars import (
    METHOD_COLORS,
    TRAIT_GROUPS,
    TRAIT_LABELS,
)

METHOD_ORDER = [
    "New FOODIE FP+10",
    "Shuffled FOODIE FP+10",
    "DNase FP+10",
    "ATAC FP+10",
    "DNase",
    "ATAC",
    "NDR",
]
METHOD_COLORS["Shuffled FOODIE FP+10"] = "#8C8C8C"
METHOD_COLORS["NDR"] = "#7A5195"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--traits", type=Path, required=True)
    parser.add_argument("--ndr", type=Path, required=True)
    parser.add_argument("--shuffle-foodie", type=Path, required=True)
    parser.add_argument("--output-prefix", type=Path, required=True)
    return parser.parse_args()


def benjamini_hochberg(p_values: list[float]) -> list[float]:
    """Return Benjamini-Hochberg adjusted p-values in input order."""
    count = len(p_values)
    order = sorted(range(count), key=p_values.__getitem__)
    adjusted = [1.0] * count
    running_minimum = 1.0
    for reverse_rank, index in enumerate(reversed(order), start=1):
        rank = count - reverse_rank + 1
        running_minimum = min(running_minimum, p_values[index] * count / rank)
        adjusted[index] = min(1.0, running_minimum)
    return adjusted


def load_external_annotation(
    path: Path, source_annotation: str, method_label: str
) -> list[dict[str, str]]:
    """Load one 29-trait annotation from the standard LDSC collector output."""
    with path.open() as handle:
        source_rows = [
            row
            for row in csv.DictReader(handle, delimiter="\t")
            if row["annotation"] == source_annotation
        ]
    if len(source_rows) != 29:
        raise ValueError(
            f"Expected 29 {source_annotation} rows in {path}, found {len(source_rows)}"
        )
    q_values = benjamini_hochberg(
        [float(row["Enrichment_p"]) for row in source_rows]
    )
    return [
        {
            "method": method_label,
            "trait": row["trait"],
            "enrichment": row["Enrichment"],
            "enrichment_se": row["Enrichment_std_error"],
            "enrichment_q_BH29": str(q_value),
        }
        for row, q_value in zip(source_rows, q_values)
    ]


def main() -> None:
    args = parse_args()
    with args.traits.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 145:
        raise ValueError(f"Expected 145 trait-method rows, found {len(rows)}")

    rows.extend(load_external_annotation(args.ndr, "NDRraw", "NDR"))
    rows.extend(
        load_external_annotation(
            args.shuffle_foodie,
            "FP10shuffle",
            "Shuffled FOODIE FP+10",
        )
    )

    by_method_trait = {(row["method"], row["trait"]): row for row in rows}
    expected_traits = {
        trait for _, group_traits, _ in TRAIT_GROUPS for trait in group_traits
    }
    for method in METHOD_ORDER:
        for trait in expected_traits:
            if (method, trait) not in by_method_trait:
                raise ValueError(f"Missing {method}: {trait}")
    sorted_trait_groups = [
        (
            group_name,
            sorted(
                group_traits,
                key=lambda trait: float(
                    by_method_trait[("New FOODIE FP+10", trait)]["enrichment"]
                ),
                reverse=True,
            ),
            group_color,
        )
        for group_name, group_traits, group_color in TRAIT_GROUPS
    ]
    global_bounds = []
    for row in rows:
        estimate = float(row["enrichment"])
        standard_error = float(row["enrichment_se"])
        global_bounds.extend([estimate - standard_error, estimate + standard_error])
    global_y_min = min(0.0, math.floor(min(global_bounds) / 10) * 10)
    global_y_max = math.ceil(max(global_bounds) / 20) * 20
    global_y_step = 20.0

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.titleweight": "bold",
            "axes.labelcolor": "#222222",
            "text.color": "#222222",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )

    figure, axes = plt.subplots(
        1,
        3,
        figsize=(18, 7.2),
        sharey=True,
        gridspec_kw={
            "width_ratios": [14, 4, 11],
            "wspace": 0.13,
            "left": 0.065,
            "right": 0.985,
            "top": 0.79,
            "bottom": 0.20,
        },
        facecolor="white",
    )

    figure.suptitle(
        "Trait-level S-LDSC enrichment of K562 regulatory annotations",
        x=0.065,
        y=0.965,
        ha="left",
        fontsize=20,
        fontweight="bold",
    )
    figure.text(
        0.065,
        0.918,
        "Matched hg38 analysis across 29 EUR_CELL_2020 blood traits  •  N = 408,112  •  ±10 bp applied to all footprint annotations",
        ha="left",
        fontsize=10.5,
        color="#555555",
    )

    bar_width = 0.115
    method_offsets = (
        np.arange(len(METHOD_ORDER)) - (len(METHOD_ORDER) - 1) / 2
    ) * bar_width

    for axis, (group_name, traits, group_color) in zip(axes, sorted_trait_groups):
        trait_positions = np.arange(len(traits))
        for method_index, method in enumerate(METHOD_ORDER):
            estimates = np.array(
                [
                    float(by_method_trait[(method, trait)]["enrichment"])
                    for trait in traits
                ]
            )
            errors = np.array(
                [
                    float(by_method_trait[(method, trait)]["enrichment_se"])
                    for trait in traits
                ]
            )
            bar_positions = trait_positions + method_offsets[method_index]
            axis.bar(
                bar_positions,
                estimates,
                width=bar_width * 0.92,
                color=METHOD_COLORS[method],
                edgecolor="none",
                zorder=2,
            )
            axis.errorbar(
                bar_positions,
                estimates,
                yerr=errors,
                fmt="none",
                ecolor="#333333",
                elinewidth=0.65,
                capsize=1.6,
                capthick=0.65,
                zorder=3,
            )
            marker_offset = max(1.0, global_y_step * 0.09)
            for bar_x, estimate, error, trait in zip(
                bar_positions, estimates, errors, traits
            ):
                row = by_method_trait[(method, trait)]
                if float(row["enrichment_q_BH29"]) < 0.05:
                    axis.scatter(
                        bar_x,
                        estimate + error + marker_offset,
                        s=13,
                        facecolor="white",
                        edgecolor="#111111",
                        linewidth=0.65,
                        zorder=4,
                    )

        axis.axhline(0, color="#555555", linewidth=0.8, zorder=1)
        axis.set_xlim(-0.65, len(traits) - 0.35)
        axis.set_ylim(global_y_min, global_y_max)
        axis.set_yticks(
            np.arange(
                math.ceil(global_y_min / global_y_step) * global_y_step,
                global_y_max + global_y_step / 2,
                global_y_step,
            )
        )
        axis.set_xticks(trait_positions)
        axis.set_xticklabels(
            [TRAIT_LABELS[trait] for trait in traits],
            rotation=52,
            ha="right",
            rotation_mode="anchor",
            fontsize=8.5,
        )
        axis.set_title(group_name, fontsize=12, color=group_color, pad=14)
        axis.set_ylabel("S-LDSC enrichment (×)", fontsize=10)
        axis.grid(axis="y", color="#E6E6E6", linewidth=0.7, zorder=0)
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
        axis.spines["left"].set_color("#777777")
        axis.spines["bottom"].set_color("#777777")
        axis.tick_params(axis="y", labelsize=9, colors="#333333")

    method_handles = [
        Patch(facecolor=METHOD_COLORS[method], edgecolor="none", label=method)
        for method in METHOD_ORDER
    ]
    significance_handle = Line2D(
        [0],
        [0],
        marker="o",
        color="none",
        markerfacecolor="white",
        markeredgecolor="#111111",
        markeredgewidth=0.7,
        markersize=5,
        label="Enrichment BH q < 0.05",
    )
    figure.legend(
        handles=method_handles + [significance_handle],
        loc="upper left",
        bbox_to_anchor=(0.064, 0.877),
        ncol=8,
        frameon=False,
        fontsize=9,
        handlelength=1.5,
        columnspacing=1.25,
    )

    figure.text(
        0.065,
        0.055,
        "Bars show S-LDSC enrichment; whiskers are ±1 standard error. Open circles indicate enrichment BH q < 0.05. "
        "Traits are sorted within each panel by New FOODIE FP+10 enrichment. All panels use the same y-axis scale.",
        ha="left",
        va="bottom",
        fontsize=8.7,
        color="#555555",
    )

    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(args.output_prefix.with_suffix(".png"), dpi=300, facecolor="white")
    figure.savefig(args.output_prefix.with_suffix(".pdf"), facecolor="white")
    figure.savefig(args.output_prefix.with_suffix(".svg"), facecolor="white")
    plt.close(figure)


if __name__ == "__main__":
    main()
