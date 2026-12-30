#!/usr/bin/env python3
"""Plot historical hg19 LDSC results for old K562 and GM12878 FOODIE footprints."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
OLD_RESULTS = ROOT / "LDSC_20260202" / "ldsc_results"
RESULTS = ROOT / "results"

TRAITS = [
    "mchc", "mch", "rdw_cv", "mcv", "mrv", "mscv", "irf", "ret_p",
    "hlr_p", "rbc", "ret", "hlr", "hct", "hgb", "pct", "plt", "pdw",
    "mpv", "baso_p", "baso", "neut", "eo_p", "mono_p", "neut_p",
    "mono", "wbc", "eo", "lymph_p", "lymph",
]

TRAIT_LABELS = {
    "mchc": "MCHC", "mch": "MCH", "rdw_cv": "RBCDW", "mcv": "MCV",
    "mrv": "MRV", "mscv": "MSCV", "irf": "IRF", "ret_p": "RP",
    "hlr_p": "HLSRP", "rbc": "RBC", "ret": "RC", "hlr": "HLDRC",
    "hct": "HC", "hgb": "HP", "pct": "PCT", "plt": "PLT",
    "pdw": "PDW", "mpv": "MPV", "baso_p": "BP", "baso": "BASO",
    "neut": "NEUT", "eo_p": "EP", "mono_p": "MP", "neut_p": "NP",
    "mono": "MONO", "wbc": "WBC", "eo": "EO", "lymph_p": "LP",
    "lymph": "LYMPH",
}

LINEAGES = [
    ("Erythroid", 0, 13, "#F3DFE0"),
    ("Platelets", 14, 17, "#E5E2EF"),
    ("Myeloid", 18, 26, "#DDEBE8"),
    ("Lymphoid", 27, 28, "#F1E7DA"),
]

CELL_COLORS = {"K562": "#547EAA", "GM12878": "#8B6FAE"}


def significance_stars(p_value: float) -> str:
    if p_value < 0.001:
        return "***"
    if p_value < 0.01:
        return "**"
    if p_value < 0.05:
        return "*"
    return ""


def load_historical_results() -> pd.DataFrame:
    k562 = pd.read_csv(
        OLD_RESULTS / "LDSC_blood_trait_results_rmMHC_20260204_results.csv"
    )
    k562 = k562.loc[k562["Annotation"] == "K562.foodie_old.raw.all"].copy()
    k562["cell"] = "K562"

    gm12878 = pd.read_csv(
        OLD_RESULTS / "LDSC_blood_trait_results_rmMHC_ChromAccessib_results.csv"
    )
    gm12878 = gm12878.loc[
        gm12878["Annotation"] == "GM12878.Foodie.old.hg19"
    ].copy()
    gm12878["cell"] = "GM12878"

    data = pd.concat([k562, gm12878], ignore_index=True)
    counts = data.groupby("cell")["Trait"].nunique()
    if not (counts == len(TRAITS)).all():
        raise ValueError(f"Expected 29 traits per cell; got:\n{counts}")
    return data


def plot_panel(ax: plt.Axes, data: pd.DataFrame, cell: str, x_limits: tuple) -> None:
    y = np.arange(len(TRAITS))
    for _, start, end, color in LINEAGES:
        ax.axhspan(start - 0.5, end + 0.5, color=color, alpha=0.78, zorder=0)

    subset = data.loc[data["cell"] == cell].set_index("Trait").loc[TRAITS]
    values = subset["Enrichment"].to_numpy()
    errors = subset["Enrichment_std_error"].to_numpy()
    p_values = subset["Enrichment_p"].to_numpy()

    ax.barh(
        y,
        values,
        height=0.56,
        color=CELL_COLORS[cell],
        edgecolor="white",
        linewidth=0.4,
        zorder=2,
    )
    ax.errorbar(
        values,
        y,
        xerr=errors,
        fmt="none",
        ecolor="#222222",
        elinewidth=1.1,
        capsize=2.7,
        capthick=1.1,
        zorder=3,
    )

    star_pad = 0.012 * (x_limits[1] - x_limits[0])
    for value, error, p_value, pos in zip(values, errors, p_values, y):
        stars = significance_stars(p_value)
        if not stars:
            continue
        if value >= 0:
            star_x = value + error + star_pad
            alignment = "left"
        else:
            star_x = value - error - star_pad
            alignment = "right"
        ax.text(
            star_x,
            pos,
            stars,
            ha=alignment,
            va="center",
            fontsize=9,
            fontweight="bold",
            color="#222222",
            clip_on=True,
            zorder=4,
        )

    ax.axvline(1, color="#777777", linestyle=(0, (4, 3)), linewidth=1.2, zorder=1)
    ax.set_xlim(*x_limits)
    ax.set_ylim(len(TRAITS) - 0.35, -0.65)
    ax.set_yticks(y)
    ax.set_yticklabels([TRAIT_LABELS[t] for t in TRAITS], fontsize=10)
    ax.set_title(cell, fontsize=17, fontweight="bold", pad=12)
    ax.set_xlabel("S-LDSC enrichment (± SE)", fontsize=11)
    ax.grid(axis="x", color="#D5D5D5", linewidth=0.7, alpha=0.75, zorder=0)
    ax.tick_params(axis="x", labelsize=9.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def main() -> None:
    data = load_historical_results()
    low = np.min(data["Enrichment"] - data["Enrichment_std_error"])
    high = np.max(data["Enrichment"] + data["Enrichment_std_error"])
    span = high - low
    x_limits = (low - 0.04 * span, high + 0.11 * span)

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(17.5, 15.5),
        sharex=True,
        sharey=True,
        gridspec_kw={"wspace": 0.08},
    )
    plot_panel(axes[0], data, "K562", x_limits)
    plot_panel(axes[1], data, "GM12878", x_limits)
    axes[0].set_ylabel("Blood trait", fontsize=11)
    axes[1].tick_params(axis="y", labelleft=True)

    reference_handle = Line2D(
        [0], [0], color="#777777", linestyle=(0, (4, 3)), lw=1.4,
        label="No enrichment (1×)",
    )
    cell_handles = [
        Patch(facecolor=CELL_COLORS[cell], label=cell) for cell in ["K562", "GM12878"]
    ]
    lineage_handles = [Patch(facecolor=color, label=name) for name, _, _, color in LINEAGES]
    fig.legend(
        handles=[reference_handle, *cell_handles],
        loc="upper center",
        bbox_to_anchor=(0.5, 0.948),
        ncol=3,
        frameon=False,
        fontsize=11,
        columnspacing=2.3,
        handlelength=2.6,
    )
    fig.legend(
        handles=lineage_handles,
        title="Trait lineage",
        loc="upper center",
        bbox_to_anchor=(0.5, 0.900),
        ncol=4,
        frameon=False,
        fontsize=10.5,
        title_fontsize=10.5,
        columnspacing=1.8,
    )
    fig.suptitle(
        "Historical LDSC run: old FOODIE raw-footprint enrichment",
        fontsize=22,
        fontweight="bold",
        y=0.993,
    )
    fig.text(
        0.5,
        0.965,
        "hg19 analysis · all 29 blood traits · shared enrichment scale · nominal P-value stars",
        ha="center",
        va="top",
        fontsize=11.5,
        color="#333333",
    )
    fig.subplots_adjust(left=0.075, right=0.985, bottom=0.055, top=0.855)

    png = RESULTS / "historical_LDSC_old_K562_GM12878_FPraw_enrichment.png"
    pdf = RESULTS / "historical_LDSC_old_K562_GM12878_FPraw_enrichment.pdf"
    fig.savefig(png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(png)
    print(pdf)


if __name__ == "__main__":
    main()
