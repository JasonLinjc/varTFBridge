#!/usr/bin/env python3
"""Plot trait-level S-LDSC heritability proportions for five K562 annotations."""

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


METHOD_ORDER = [
    "New FOODIE FP+10",
    "DNase",
    "ATAC",
    "DNase FP+10",
    "ATAC FP+10",
]

METHOD_COLORS = {
    "New FOODIE FP+10": "#0072B2",
    "DNase": "#D55E00",
    "ATAC": "#009E73",
    "DNase FP+10": "#CC79A7",
    "ATAC FP+10": "#E69F00",
}

TRAIT_GROUPS = [
    (
        "Erythroid / reticulocyte traits",
        [
            "rbc",
            "hgb",
            "hct",
            "mcv",
            "mch",
            "mchc",
            "rdw_cv",
            "mrv",
            "ret",
            "ret_p",
            "irf",
            "hlr",
            "hlr_p",
            "mscv",
        ],
        "#B24745",
    ),
    ("Platelet traits", ["plt", "mpv", "pct", "pdw"], "#745AA6"),
    (
        "White-cell traits",
        [
            "wbc",
            "lym",
            "lym_p",
            "mono",
            "mono_p",
            "neut",
            "neut_p",
            "eo",
            "eo_p",
            "baso",
            "baso_p",
        ],
        "#3D7F68",
    ),
]

TRAIT_LABELS = {
    "rbc": "RBC",
    "hgb": "HGB",
    "hct": "HCT",
    "mcv": "MCV",
    "mch": "MCH",
    "mchc": "MCHC",
    "rdw_cv": "RDW-CV",
    "mrv": "MRV",
    "ret": "RET",
    "ret_p": "RET %",
    "irf": "IRF",
    "hlr": "HLR",
    "hlr_p": "HLR %",
    "mscv": "MSCV",
    "plt": "PLT",
    "mpv": "MPV",
    "pct": "PCT",
    "pdw": "PDW",
    "wbc": "WBC",
    "lym": "LYM",
    "lym_p": "LYM %",
    "mono": "MONO",
    "mono_p": "MONO %",
    "neut": "NEUT",
    "neut_p": "NEUT %",
    "eo": "EO",
    "eo_p": "EO %",
    "baso": "BASO",
    "baso_p": "BASO %",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--traits", type=Path, required=True)
    parser.add_argument("--output-prefix", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    with args.traits.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 145:
        raise ValueError(f"Expected 145 trait-method rows, found {len(rows)}")

    by_method_trait = {(row["method"], row["trait"]): row for row in rows}
    expected_traits = {
        trait for _, group_traits, _ in TRAIT_GROUPS for trait in group_traits
    }
    if len(expected_traits) != 29:
        raise ValueError("Expected 29 unique traits")
    for method in METHOD_ORDER:
        for trait in expected_traits:
            if (method, trait) not in by_method_trait:
                raise ValueError(f"Missing {method}: {trait}")

    all_bounds = []
    for row in rows:
        estimate = float(row["prop_h2"]) * 100
        standard_error = float(row["prop_h2_se"]) * 100
        all_bounds.extend([estimate - standard_error, estimate + standard_error])
    y_min = min(-5.0, math.floor(min(all_bounds) / 5) * 5)
    y_max = max(80.0, math.ceil(max(all_bounds) / 5) * 5)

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
            "wspace": 0.09,
            "left": 0.065,
            "right": 0.985,
            "top": 0.79,
            "bottom": 0.20,
        },
        facecolor="white",
    )

    figure.suptitle(
        "Trait-level heritability captured by K562 regulatory annotations",
        x=0.065,
        y=0.965,
        ha="left",
        fontsize=20,
        fontweight="bold",
    )
    figure.text(
        0.065,
        0.918,
        "Matched hg38 S-LDSC across 29 EUR_CELL_2020 blood traits  •  N = 408,112  •  ±10 bp applied to all footprint annotations",
        ha="left",
        fontsize=10.5,
        color="#555555",
    )

    bar_width = 0.16
    method_offsets = (
        np.arange(len(METHOD_ORDER)) - (len(METHOD_ORDER) - 1) / 2
    ) * bar_width

    for axis, (group_name, traits, group_color) in zip(axes, TRAIT_GROUPS):
        trait_positions = np.arange(len(traits))
        for method_index, method in enumerate(METHOD_ORDER):
            estimates = np.array(
                [
                    float(by_method_trait[(method, trait)]["prop_h2"]) * 100
                    for trait in traits
                ]
            )
            errors = np.array(
                [
                    float(by_method_trait[(method, trait)]["prop_h2_se"]) * 100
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
            for bar_x, estimate, error, trait in zip(
                bar_positions, estimates, errors, traits
            ):
                row = by_method_trait[(method, trait)]
                if float(row["coefficient_q_BH29"]) < 0.05 and float(
                    row["coefficient_z"]
                ) > 0:
                    axis.scatter(
                        bar_x,
                        estimate + error + 1.15,
                        s=13,
                        facecolor="white",
                        edgecolor="#111111",
                        linewidth=0.65,
                        zorder=4,
                    )

        axis.axhline(0, color="#555555", linewidth=0.8, zorder=1)
        axis.set_xlim(-0.65, len(traits) - 0.35)
        axis.set_ylim(y_min, y_max)
        axis.set_xticks(trait_positions)
        axis.set_xticklabels(
            [TRAIT_LABELS[trait] for trait in traits],
            rotation=52,
            ha="right",
            rotation_mode="anchor",
            fontsize=8.5,
        )
        axis.set_title(group_name, fontsize=12, color=group_color, pad=14)
        axis.grid(axis="y", color="#E6E6E6", linewidth=0.7, zorder=0)
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
        axis.spines["left"].set_color("#777777")
        axis.spines["bottom"].set_color("#777777")
        axis.tick_params(axis="y", labelsize=9, colors="#333333")

    axes[0].set_ylabel("Proportion of trait heritability, Prop. h² (%)", fontsize=11)
    y_tick_start = int(math.ceil(y_min / 10) * 10)
    axes[0].set_yticks(np.arange(y_tick_start, y_max + 1, 10))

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
        label="Positive conditional coefficient, BH q < 0.05",
    )
    figure.legend(
        handles=method_handles + [significance_handle],
        loc="upper left",
        bbox_to_anchor=(0.064, 0.877),
        ncol=6,
        frameon=False,
        fontsize=9,
        handlelength=1.5,
        columnspacing=1.25,
    )

    figure.text(
        0.065,
        0.055,
        "Bars show the S-LDSC estimate of the annotation-attributed proportion of trait heritability; whiskers are ±1 standard error. "
        "BH correction was applied within each annotation across 29 traits.",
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
