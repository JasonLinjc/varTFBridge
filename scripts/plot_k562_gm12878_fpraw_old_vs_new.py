#!/usr/bin/env python3
"""Plot old versus new FOODIE FPraw S-LDSC enrichment for K562 and GM12878."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"

TRAITS = [
    "mchc", "mch", "rdw_cv", "mcv", "mrv", "mscv", "irf", "ret_p",
    "hlr_p", "rbc", "ret", "hlr", "hct", "hgb", "pct", "plt", "pdw",
    "mpv", "baso_p", "baso", "neut", "eo_p", "mono_p", "neut_p",
    "mono", "wbc", "eo", "lym_p", "lym",
]

TRAIT_LABELS = {
    "mchc": "MCHC", "mch": "MCH", "rdw_cv": "RBCDW", "mcv": "MCV",
    "mrv": "MRV", "mscv": "MSCV", "irf": "IRF", "ret_p": "RP",
    "hlr_p": "HLSRP", "rbc": "RBC", "ret": "RC", "hlr": "HLDRC",
    "hct": "HC", "hgb": "HP", "pct": "PCT", "plt": "PLT",
    "pdw": "PDW", "mpv": "MPV", "baso_p": "BP", "baso": "BASO",
    "neut": "NEUT", "eo_p": "EP", "mono_p": "MP", "neut_p": "NP",
    "mono": "MONO", "wbc": "WBC", "eo": "EO", "lym_p": "LP",
    "lym": "LYMPH",
}

LINEAGES = [
    ("Erythroid", 0, 13, "#F3DFE0"),
    ("Platelets", 14, 17, "#E5E2EF"),
    ("Myeloid", 18, 26, "#DDEBE8"),
    ("Lymphoid", 27, 28, "#F1E7DA"),
]

DATASETS = [
    ("Old FP", "#547EAA", -0.30),
    ("New FP", "#E8913A", -0.10),
    ("DNase FP", "#59A14F", 0.10),
    ("New NDR", "#B07AA1", 0.30),
]

NEW_FILES = {
    "K562": RESULTS / "FOODIE260818_K562_29traits_N408112_enrichment.tsv",
    "GM12878": RESULTS / "FOODIE260818_GM12878_29traits_N408112_enrichment.tsv",
}

DNASE_NDR_FILES = {
    "K562": RESULTS / "FOODIE260818_K562_DNASEFP_NDR_29traits_N408112_enrichment.tsv",
    "GM12878": RESULTS / "FOODIE260818_GM12878_DNASEFP_NDR_29traits_N408112_enrichment.tsv",
}


def significance_stars(p_value: float) -> str:
    if p_value < 0.001:
        return "***"
    if p_value < 0.01:
        return "**"
    if p_value < 0.05:
        return "*"
    return ""


def load_data() -> pd.DataFrame:
    old = pd.read_csv(
        RESULTS / "FOODIE_old_K562_GM12878_29traits_enrichment.tsv", sep="\t"
    )
    pieces = []
    for cell, new_file in NEW_FILES.items():
        old_cell = old.loc[
            (old["cell"] == cell) & (old["annotation"] == "FPraw")
        ].copy()
        old_cell["dataset"] = "Old FP"

        new_cell = pd.read_csv(new_file, sep="\t")
        new_cell = new_cell.loc[new_cell["annotation"] == "FPraw"].copy()
        new_cell["dataset"] = "New FP"

        dnase_ndr = pd.read_csv(DNASE_NDR_FILES[cell], sep="\t")
        dnase = dnase_ndr.loc[dnase_ndr["annotation"] == "DNaseFP"].copy()
        dnase["dataset"] = "DNase FP"
        ndr = dnase_ndr.loc[dnase_ndr["annotation"] == "NDRraw"].copy()
        ndr["dataset"] = "New NDR"
        pieces.extend([old_cell, new_cell, dnase, ndr])

    data = pd.concat(pieces, ignore_index=True)
    counts = data.groupby(["cell", "dataset"])["trait"].nunique()
    if not (counts == len(TRAITS)).all():
        raise ValueError(f"Expected 29 unique traits per cell and dataset; got:\n{counts}")
    missing = set(TRAITS) - set(data["trait"])
    if missing:
        raise ValueError(f"Missing traits: {sorted(missing)}")
    return data


def plot_panel(ax: plt.Axes, data: pd.DataFrame, cell: str, x_limits: tuple) -> None:
    y = np.arange(len(TRAITS))
    for _, start, end, color in LINEAGES:
        ax.axhspan(start - 0.5, end + 0.5, color=color, alpha=0.78, zorder=0)

    star_pad = 0.012 * (x_limits[1] - x_limits[0])
    for dataset, color, offset in DATASETS:
        subset = (
            data.loc[(data["cell"] == cell) & (data["dataset"] == dataset)]
            .set_index("trait")
            .loc[TRAITS]
        )
        values = subset["Enrichment"].to_numpy()
        errors = subset["Enrichment_std_error"].to_numpy()
        p_values = subset["Enrichment_p"].to_numpy()
        positions = y + offset

        ax.barh(
            positions,
            values,
            height=0.18,
            color=color,
            edgecolor="white",
            linewidth=0.35,
            zorder=2,
        )
        ax.errorbar(
            values,
            positions,
            xerr=errors,
            fmt="none",
            ecolor="#222222",
            elinewidth=1.0,
            capsize=2.4,
            capthick=1.0,
            zorder=3,
        )
        for value, error, p_value, pos in zip(values, errors, p_values, positions):
            stars = significance_stars(p_value)
            if not stars:
                continue
            if value >= 0:
                star_x = value + error + star_pad
                ha = "left"
            else:
                star_x = value - error - star_pad
                ha = "right"
            ax.text(
                star_x,
                pos,
                stars,
                va="center",
                ha=ha,
                fontsize=7.5,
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
    data = load_data()
    low = np.min(data["Enrichment"] - data["Enrichment_std_error"])
    high = np.max(data["Enrichment"] + data["Enrichment_std_error"])
    span = high - low
    x_limits = (low - 0.035 * span, high + 0.10 * span)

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

    main_handles = [
        Line2D([0], [0], color="#777777", linestyle=(0, (4, 3)), lw=1.4,
               label="No enrichment (1×)"),
        *[Patch(facecolor=color, label=label) for label, color, _ in DATASETS],
    ]
    lineage_handles = [Patch(facecolor=color, label=name) for name, _, _, color in LINEAGES]
    fig.legend(
        handles=main_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.948),
        ncol=5,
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
        "Footprint and NDR S-LDSC enrichment",
        fontsize=22,
        fontweight="bold",
        y=0.993,
    )
    fig.text(
        0.5,
        0.965,
        "Old/New FOODIE FP, previous DNase FP, and new NDR · all 29 blood traits · shared scale",
        ha="center",
        va="top",
        fontsize=11.5,
        color="#333333",
    )
    fig.subplots_adjust(left=0.075, right=0.985, bottom=0.055, top=0.855)

    png = RESULTS / "K562_GM12878_FOODIE_FPraw_old_vs_new_ldsc_enrichment.png"
    pdf = RESULTS / "K562_GM12878_FOODIE_FPraw_old_vs_new_ldsc_enrichment.pdf"
    fig.savefig(png, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(png)
    print(pdf)


if __name__ == "__main__":
    main()
