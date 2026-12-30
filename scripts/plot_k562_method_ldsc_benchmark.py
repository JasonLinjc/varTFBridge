#!/usr/bin/env python3
"""Plot the matched five-method K562 29-trait S-LDSC benchmark."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.patheffects as path_effects
import numpy as np
from matplotlib.colors import SymLogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle


METHOD_ORDER = [
    "New FOODIE FP+10",
    "DNase",
    "ATAC",
    "DNase FP+10",
    "ATAC FP+10",
]

ANNOTATION_TO_METHOD = {
    "FP10": "New FOODIE FP+10",
    "DNase": "DNase",
    "ATAC": "ATAC",
    "DNaseFP10": "DNase FP+10",
    "ATACFP10": "ATAC FP+10",
}

METHOD_COLORS = {
    "New FOODIE FP+10": "#0072B2",
    "DNase": "#D55E00",
    "ATAC": "#009E73",
    "DNase FP+10": "#CC79A7",
    "ATAC FP+10": "#E69F00",
}

TRAIT_GROUPS = [
    (
        "Erythroid / reticulocyte",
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
    ("Platelet", ["plt", "mpv", "pct", "pdw"], "#745AA6"),
    (
        "White-cell",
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
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--traits", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output-prefix", type=Path, required=True)
    return parser.parse_args()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def style_axis(axis: plt.Axes) -> None:
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    axis.spines["left"].set_color("#7A7A7A")
    axis.spines["bottom"].set_color("#7A7A7A")
    axis.tick_params(colors="#333333", labelsize=9)
    axis.grid(axis="y", color="#E5E5E5", linewidth=0.7, zorder=0)


def main() -> None:
    args = parse_args()
    summary_rows = read_tsv(args.summary)
    trait_rows = read_tsv(args.traits)
    manifest_rows = read_tsv(args.manifest)

    if len(summary_rows) != 5 or len(trait_rows) != 145 or len(manifest_rows) != 5:
        raise ValueError("Expected 5 summary rows, 145 trait rows, and 5 manifest rows")

    summary = {row["method"]: row for row in summary_rows}
    sizes = {
        ANNOTATION_TO_METHOD[row["annotation"]]: float(row["output_bp"])
        for row in manifest_rows
    }
    by_method_trait = {
        (row["method"], row["trait"]): row for row in trait_rows
    }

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

    figure = plt.figure(figsize=(16, 10.2), facecolor="white")
    grid = figure.add_gridspec(
        2,
        2,
        height_ratios=[1.0, 1.28],
        width_ratios=[1.12, 1.0],
        hspace=0.57,
        wspace=0.30,
        left=0.105,
        right=0.965,
        top=0.875,
        bottom=0.12,
    )
    landscape_axis = figure.add_subplot(grid[0, 0])
    signal_axis = figure.add_subplot(grid[0, 1])
    heatmap_axis = figure.add_subplot(grid[1, :])

    figure.suptitle(
        "Matched K562 S-LDSC benchmark across 29 blood traits",
        x=0.105,
        y=0.965,
        ha="left",
        fontsize=20,
        fontweight="bold",
    )
    figure.text(
        0.105,
        0.926,
        "hg38  •  EUR_CELL_2020  •  N = 408,112  •  baselineLD v2.2  •  ±10 bp applied to all footprint annotations",
        ha="left",
        fontsize=10.5,
        color="#555555",
    )

    # Panel A: specificity landscape.
    for method in METHOD_ORDER:
        row = summary[method]
        x_value = float(row["prop_snps"]) * 100
        y_value = float(row["median_enrichment"])
        landscape_axis.scatter(
            x_value,
            y_value,
            s=190,
            color=METHOD_COLORS[method],
            edgecolor="white",
            linewidth=1.4,
            zorder=3,
        )

    label_offsets = {
        "New FOODIE FP+10": (8, 4),
        "DNase": (8, 7),
        "ATAC": (-8, -16),
        "DNase FP+10": (8, -15),
        "ATAC FP+10": (8, 7),
    }
    label_alignments = {"ATAC": "right"}
    for method in METHOD_ORDER:
        row = summary[method]
        x_value = float(row["prop_snps"]) * 100
        y_value = float(row["median_enrichment"])
        footprint_mb = sizes[method] / 1_000_000
        landscape_axis.annotate(
            f"{method}\n{footprint_mb:.1f} Mb",
            (x_value, y_value),
            xytext=label_offsets[method],
            textcoords="offset points",
            ha=label_alignments.get(method, "left"),
            va="center",
            fontsize=8.7,
            color=METHOD_COLORS[method],
            fontweight="bold" if method == "New FOODIE FP+10" else "normal",
        )

    landscape_axis.set_xscale("log")
    landscape_axis.set_xlim(0.05, 8.5)
    landscape_axis.set_ylim(0, 40.5)
    landscape_axis.set_xticks([0.05, 0.1, 0.3, 1, 3, 8])
    landscape_axis.set_xticklabels(["0.05", "0.1", "0.3", "1", "3", "8"])
    landscape_axis.set_xlabel("SNPs captured by annotation (%)")
    landscape_axis.set_ylabel("Median S-LDSC enrichment (×)")
    landscape_axis.set_title(
        "A   Specificity landscape",
        loc="left",
        fontsize=12.5,
        pad=11,
    )
    landscape_axis.text(
        0.02,
        0.96,
        "Smaller, more concentrated annotations lie toward the upper left",
        transform=landscape_axis.transAxes,
        ha="left",
        va="top",
        fontsize=8.5,
        color="#666666",
    )
    style_axis(landscape_axis)
    landscape_axis.grid(axis="x", color="#E5E5E5", linewidth=0.7, zorder=0)

    # Panel B: breadth of significant signals.
    y_positions = np.arange(len(METHOD_ORDER))
    enrichment_counts = np.array(
        [int(summary[method]["bh_q_lt_0.05"]) for method in METHOD_ORDER]
    )
    coefficient_counts = np.array(
        [
            int(summary[method]["positive_coefficient_q_lt_0.05"])
            for method in METHOD_ORDER
        ]
    )
    bar_height = 0.34
    signal_axis.barh(
        y_positions - bar_height / 2,
        enrichment_counts,
        height=bar_height,
        color="#56B4E9",
        label="Enrichment BH q < 0.05",
        zorder=2,
    )
    signal_axis.barh(
        y_positions + bar_height / 2,
        coefficient_counts,
        height=bar_height,
        color="#3F4650",
        label="Conditional coefficient BH q < 0.05",
        zorder=2,
    )
    for index, value in enumerate(enrichment_counts):
        signal_axis.text(
            value + 0.45,
            index - bar_height / 2,
            str(value),
            va="center",
            ha="left",
            fontsize=8.5,
            color="#333333",
        )
    for index, value in enumerate(coefficient_counts):
        signal_axis.text(
            value + 0.45,
            index + bar_height / 2,
            str(value),
            va="center",
            ha="left",
            fontsize=8.5,
            color="#333333",
        )
    signal_axis.set_yticks(y_positions)
    signal_axis.set_yticklabels(METHOD_ORDER, fontsize=9)
    for tick_label, method in zip(signal_axis.get_yticklabels(), METHOD_ORDER):
        tick_label.set_color(METHOD_COLORS[method])
        if method == "New FOODIE FP+10":
            tick_label.set_fontweight("bold")
    signal_axis.invert_yaxis()
    signal_axis.set_xlim(0, 31)
    signal_axis.set_xticks([0, 5, 10, 15, 20, 25, 29])
    signal_axis.set_xlabel("Significant traits (out of 29)")
    signal_axis.set_title(
        "B   Breadth of statistically supported signals",
        loc="left",
        fontsize=12.5,
        pad=11,
    )
    signal_axis.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.24),
        ncol=2,
        frameon=False,
        fontsize=8.2,
        borderaxespad=0.2,
        columnspacing=1.2,
        handlelength=1.8,
    )
    style_axis(signal_axis)
    signal_axis.grid(axis="x", color="#E5E5E5", linewidth=0.7, zorder=0)
    signal_axis.grid(axis="y", visible=False)

    # Panel C: trait-level enrichment heatmap.
    traits = [trait for _, group_traits, _ in TRAIT_GROUPS for trait in group_traits]
    enrichment_matrix = np.array(
        [
            [
                float(by_method_trait[(method, trait)]["enrichment"])
                for trait in traits
            ]
            for method in METHOD_ORDER
        ]
    )
    norm = SymLogNorm(linthresh=5, linscale=0.9, vmin=-25, vmax=170, base=2)
    image = heatmap_axis.imshow(
        enrichment_matrix,
        aspect="auto",
        cmap="RdBu_r",
        norm=norm,
        interpolation="nearest",
    )
    heatmap_axis.set_xticks(np.arange(len(traits)))
    heatmap_axis.set_xticklabels(
        [TRAIT_LABELS[trait] for trait in traits],
        rotation=52,
        ha="right",
        rotation_mode="anchor",
        fontsize=8,
    )
    heatmap_axis.set_yticks(np.arange(len(METHOD_ORDER)))
    heatmap_axis.set_yticklabels(METHOD_ORDER, fontsize=9)
    for tick_label, method in zip(heatmap_axis.get_yticklabels(), METHOD_ORDER):
        tick_label.set_color(METHOD_COLORS[method])
        if method == "New FOODIE FP+10":
            tick_label.set_fontweight("bold")
    heatmap_axis.set_xticks(np.arange(-0.5, len(traits), 1), minor=True)
    heatmap_axis.set_yticks(np.arange(-0.5, len(METHOD_ORDER), 1), minor=True)
    heatmap_axis.grid(which="minor", color="white", linewidth=0.7)
    heatmap_axis.tick_params(which="minor", bottom=False, left=False)
    heatmap_axis.set_title(
        "C   Trait-level enrichment and baselineLD-conditional support",
        loc="left",
        fontsize=12.5,
        pad=36,
    )

    group_start = 0
    for group_name, group_traits, group_color in TRAIT_GROUPS:
        group_end = group_start + len(group_traits)
        heatmap_axis.add_patch(
            Rectangle(
                (group_start - 0.5, -1.12),
                len(group_traits),
                0.12,
                color=group_color,
                clip_on=False,
                linewidth=0,
            )
        )
        heatmap_axis.text(
            (group_start + group_end - 1) / 2,
            -1.28,
            group_name,
            ha="center",
            va="center",
            color=group_color,
            fontsize=8.8,
            fontweight="bold",
            clip_on=False,
        )
        if group_end < len(traits):
            heatmap_axis.axvline(group_end - 0.5, color="#222222", linewidth=1.4)
        group_start = group_end

    for method_index, method in enumerate(METHOD_ORDER):
        for trait_index, trait in enumerate(traits):
            row = by_method_trait[(method, trait)]
            if float(row["coefficient_q_BH29"]) < 0.05 and float(
                row["coefficient_z"]
            ) > 0:
                heatmap_axis.scatter(
                    trait_index,
                    method_index,
                    s=16,
                    facecolor="white",
                    edgecolor="#111111",
                    linewidth=0.7,
                    zorder=4,
                )

    colorbar = figure.colorbar(
        image,
        ax=heatmap_axis,
        orientation="vertical",
        fraction=0.018,
        pad=0.018,
        aspect=18,
    )
    colorbar.set_label("S-LDSC enrichment (×; symlog scale)", fontsize=9)
    colorbar.set_ticks([-20, -10, 0, 10, 20, 50, 100, 160])
    colorbar.set_ticklabels(["−20", "−10", "0", "10", "20", "50", "100", "160"])
    colorbar.ax.tick_params(labelsize=8)
    colorbar.outline.set_edgecolor("#777777")
    heatmap_axis.legend(
        handles=[
            Line2D(
                [0],
                [0],
                marker="o",
                color="none",
                markerfacecolor="white",
                markeredgecolor="#111111",
                markeredgewidth=0.8,
                markersize=5,
                label="Positive conditional coefficient, BH q < 0.05",
            )
        ],
        loc="upper right",
        bbox_to_anchor=(1.0, 1.18),
        frameon=False,
        fontsize=8.5,
    )

    for spine in heatmap_axis.spines.values():
        spine.set_color("#777777")
        spine.set_linewidth(0.8)

    note = figure.text(
        0.105,
        0.033,
        "BH correction was applied within each method across 29 traits. Conditional-coefficient P values are two-sided tests derived from the reported S-LDSC z-scores.",
        ha="left",
        va="bottom",
        fontsize=8.5,
        color="#555555",
    )
    note.set_path_effects([path_effects.Normal()])

    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(args.output_prefix.with_suffix(".png"), dpi=300, facecolor="white")
    figure.savefig(args.output_prefix.with_suffix(".pdf"), facecolor="white")
    figure.savefig(args.output_prefix.with_suffix(".svg"), facecolor="white")
    plt.close(figure)


if __name__ == "__main__":
    main()
