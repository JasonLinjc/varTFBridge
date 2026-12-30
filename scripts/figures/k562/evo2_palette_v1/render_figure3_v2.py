#!/usr/bin/env python3
"""Render Figure 3 v2 in strict Nature Portfolio style (183 mm = 7.205 in two-column width,
Helvetica/Arial 7-8 pt primary black typography, Evo 2-inspired palette, 300 dpi).

Non-destructively preserves Figure_3_K562.{pdf,png}.
Run with: python
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
from matplotlib.patches import Patch

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from palette import (
    BLACK,
    BLUE,
    CORAL,
    DARK_GREY,
    LIGHT_GREY,
    MID_GREY,
    NAVY,
    QC_MAP,
    ROSE,
    SKY,
)
from pygt_embed import (
    NATURE_2COL_IN,
    apply_nature_rcparams,
    draw_igv_base_track,
    nature_panel_heading,
    save_nature_fig,
    style_nature_axis,
)
from regional_finemapping import conditional_panel, locus_panel, slot

OUT = Path(__file__).resolve().parent
TRACK_DIR = OUT / "pygt_tracks"
ROOT = OUT.parents[3]
REPORTS = ROOT / "reports"
OLD = ROOT / "manuscript/foodie_integrative_analysis_20261110/figures_2_3"


def read_tsv(path: Path):
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_fig3_ini() -> Path:
    ini = TRACK_DIR / "fig3_kcnn4.ini"
    ini.write_text(
        f"""[intact_hic]
file = {OUT.parent / "pygt_tracks" / "fig3_intact_hic.links"}
file_type = links
links_type = arcs
color = {NAVY}
line_width = 1.5
compact_arcs_level = 2
use_middle = true
height = 0.70
title = Intact Hi-C

[rnapii_chiapet]
file = {OUT.parent / "pygt_tracks" / "fig3_chiapet.links"}
file_type = links
links_type = arcs
color = {ROSE}
line_width = 1.0
compact_arcs_level = 2
use_middle = true
height = 0.50
title = ChIA-PET

[genes]
file = {OUT.parent / "pygt_tracks" / "fig3_kcnn4.gtf"}
file_type = gtf
prefered_name = transcript_name
merge_transcripts = false
style = UCSC
display = collapsed
labels = false
color = {NAVY}
border_color = {NAVY}
color_backbone = {DARK_GREY}
color_arrow = {DARK_GREY}
arrow_interval = 8
height_utr = 0.48
fontsize = 7.0
fontstyle = italic
height = 1.25
title = Genes

"""
    )
    return ini


def main():
    apply_nature_rcparams()
    qc = read_tsv(OLD / "Figure_3_region_QC.tsv")
    traits = [r["trait"] for r in qc]
    projection = {
        r["trait"]: int(r["selected_variants"])
        for r in read_tsv(
            REPORTS
            / "foodie_erythroid14_projection_20261022/selected_by_trait_cell_scope.tsv"
        )
        if r["cell"] == "K562" and r["scope"] == "all_qc"
    }
    cases = read_tsv(
        REPORTS / "rs563995_irf_rsparsepro_20261125/local_signal_summary.tsv"
    )

    fig = plt.figure(figsize=(NATURE_2COL_IN, 3.80), facecolor="white")
    grid = fig.add_gridspec(
        1,
        2,
        width_ratios=[0.85, 1.35],
        left=0.145,
        right=0.977,
        top=0.89,
        bottom=0.16,
        wspace=0.23,
        hspace=0.26,
    )

    a = fig.add_subplot(grid[0, 0])
    b = fig.add_subplot(grid[0, 1])

    # Panel a: Regional fine-mapping QC
    cols = [
        "finemap_artifact_complete",
        "kmax10_screen_loci",
        "susie_converged",
        "susie_nonconverged",
        "susie_other",
    ]
    x = np.array([[int(r[k]) for k in cols] for r in qc])
    den = np.array([int(r["integrated_loci"]) for r in qc])
    a.imshow(
        x / den[:, None],
        vmin=0,
        vmax=1,
        cmap=QC_MAP,
        aspect="auto",
        interpolation="nearest",
    )
    for i, j in np.ndindex(x.shape):
        a.text(
            j,
            i,
            x[i, j],
            ha="center",
            va="center",
            fontsize=7.0,
            color="white" if x[i, j] / den[i] > 0.74 else BLACK,
        )
    a.set_xticks(
        range(len(cols)),
        [
            "FINEMAP",
            "Cap\nscreen",
            "SuSiE\nconv.",
            "SuSiE\nnon-conv.",
            "SuSiE\nmissing",
        ],
        fontsize=7.0,
    )
    a.set_yticks(range(len(traits)), traits, fontsize=7.0)
    a.spines[:].set_visible(False)
    a.tick_params(length=0)
    nature_panel_heading(a, "a", "Regional fine-mapping QC", pad=6.5)

    # Panel b: K562 footprint overlap
    y = np.arange(len(traits))
    b.barh(
        y,
        [projection[t] for t in traits],
        color=[CORAL if t == "IRF" else BLUE for t in traits],
        height=0.72,
        edgecolor=DARK_GREY,
        linewidth=0.4,
    )
    for i, t in enumerate(traits):
        b.text(
            projection[t] + 2.0,
            i,
            str(projection[t]),
            va="center",
            fontsize=7.0,
            color=BLACK,
        )
    b.set_xlim(0, max(projection.values()) * 1.16)
    b.set_ylim(13.6, -0.6)
    b.set_yticks(y, traits, fontsize=7.0)
    b.set_xlabel("K562 footprint variants (n)", fontsize=7.5)
    style_nature_axis(b, grid_axis="x")
    b.tick_params(axis="y", length=0)
    nature_panel_heading(b, "b", "Footprint screen (462 variants)", pad=6.5)

    save_nature_fig(fig, OUT, "Supplementary_Figure_S3_regional_QC")
    fig = plt.figure(figsize=(NATURE_2COL_IN, 7.05), facecolor="white")
    tables = ROOT / "manuscript/foodie_integrative_analysis_20261123/supplementary_tables"
    review = read_tsv(next(tables.glob("Supplementary_Table_S1_K562_*.tsv")))
    priority = read_tsv(next(tables.glob("Supplementary_Table_S2_K562_*.tsv")))
    partition = read_tsv(
        REPORTS / "k562_3partition_sldsc_20261224/s1_s2_variant_partition_overlap.tsv"
    )
    lookup = {(r["trait"], r["rsid"]): r for r in partition}
    assert len(lookup) == len(partition) == len(review) == 210
    assert set(lookup) == {(r["trait"], r["rsid"]) for r in review}
    assert {k for k, r in lookup.items() if r["in_S2_44"] == "1"} == {
        (r["trait"], r["rsid"]) for r in priority
    }
    coverage = json.loads(
        (
            REPORTS / "foodie_erythroid14_projection_20261022/network_summary.json"
        ).read_text()
    )["coverage"]
    (screen,) = [r["selected_unique_variants"] for r in coverage if r["cell"] == "K562"]
    both = sum(r["in_screen462_any_trait"] == "True" for r in review)
    assert (screen, both, len(priority)) == (462, 94, 44)
    fig.text(
        0.032, 0.95, "a   Overlap of the two variant sets", fontsize=8, weight="bold"
    )
    fig.text(
        0.532,
        0.95,
        "b   Footprint coverage of 44 prioritized variants",
        fontsize=8,
        weight="bold",
    )
    a = fig.add_subplot(slot(fig, 86, 249, 63, 160))
    for y, n in [(1, screen), (0, len(review))]:
        a.barh(y, both, color=NAVY, height=0.51)
        a.barh(y, n - both, left=both, color=LIGHT_GREY, height=0.51)
        a.text(
            both / 2,
            y,
            str(both),
            ha="center",
            va="center",
            fontsize=7.3,
            color="white",
        )
        a.text((n + both) / 2, y, str(n - both), ha="center", va="center", fontsize=7.3)
    a.set(xlim=(0, 480), ylim=(-0.53, 1.53), xticks=[0, 100, 200, 300, 400])
    a.set_yticks([1, 0], ["PIP screen\n(462)", "CS review\n(210)"], fontsize=7.4)
    a.set_xlabel("Distinct variants across 14 traits", fontsize=7.4)
    a.legend(
        handles=[
            Patch(fc=NAVY, label="In both sets"),
            Patch(fc=LIGHT_GREY, label="In one set"),
        ],
        loc="lower center",
        bbox_to_anchor=(0.40, 1.025),
        ncol=2,
        handlelength=1.2,
        columnspacing=1.3,
        frameon=False,
        fontsize=7,
    )
    b = fig.add_subplot(slot(fig, 364, 505, 63, 160))
    sets = [[], [], [], []]
    for r in priority:
        tier = r["genetic_priority_tier_v2"].split("_")[0]
        score = max(
            float(r[k])
            for k in ("FINEMAP_pip", "SuSiE_pip", "eff_score")
            if r[k] not in ("", "NA")
        )
        if tier == "Tier2B":
            group = 2 if score >= 0.1 else 3
        else:
            group = {"Tier1A": 0, "Tier1B": 0, "Tier2A": 1}[tier]
        part = lookup[r["trait"], r["rsid"]]["partition_vs_DNaseFP_matched_FP10"]
        assert part in ("FOODIE_only", "Shared_F_D")
        sets[group].append(part)
    assert [len(v) for v in sets] == [8, 4, 25, 7]
    assert sum(v.count("FOODIE_only") for v in sets) == 25
    for i, v in enumerate(sets):
        y = 3 - i
        only = v.count("FOODIE_only")
        for left, n, c, ink in [
            (0, only, BLUE, "white"),
            (only, len(v) - only, SKY, BLACK),
        ]:
            if n:
                b.barh(y, n, left=left, color=c, height=0.59)
                b.text(
                    left + n / 2,
                    y,
                    str(n),
                    ha="center",
                    va="center",
                    fontsize=7,
                    color=ink,
                )
    b.set(xlim=(0, 26), ylim=(-0.55, 3.55), xticks=[0, 5, 10, 15, 20, 25])
    b.set_yticks(
        [3, 2, 1, 0],
        [
            "1A/1B  ·  Localized",
            "2A  ·  LD dependent",
            "2B  ·  Score ≥ 0.1",
            "2B  ·  Compact CS only",
        ],
        fontsize=7.1,
    )
    b.set_xlabel("Prioritized variants", fontsize=7.4)
    b.legend(
        handles=[
            Patch(fc=BLUE, label="FOODIE only"),
            Patch(fc=SKY, label="Shared with DNase"),
        ],
        loc="lower center",
        bbox_to_anchor=(0.31, 1.025),
        ncol=2,
        handlelength=1.2,
        columnspacing=1.3,
        frameon=False,
        fontsize=7,
    )
    for ax in (a, b):
        style_nature_axis(ax, grid_axis="x")
        ax.tick_params(axis="y", length=0, pad=4)
    write_fig3_ini()
    locus_panel(fig, slot(fig, 59, 259, 209, 469), "c", "IRF")
    conditional_panel(fig, slot(fig, 342, 512, 377, 475), cases)
    draw_igv_base_track(
        fig,
        slot(fig, 276, 514, 205, 320),
        chrom="chr19",
        win_start0=43774608,
        win_end0=43774642,
        fp_start0=43774609,
        fp_end0=43774641,
        fp_label="FOODIE (32 bp)",
        motif_intervals0=[(43774626, 43774634)],
        motif_right_label="CTCFL (+)",
        pwm_logo_spec=("MA1522.2", 43774624, 43774632, "-", "MAZ PWM\n(MA1522.2)"),
        variants=[
            (43774627, "T", "G", "rs649540 T>G", "left"),
            (43774629, "G", "A", "rs563995 G>A", "right"),
        ],
        extra_bar0=(43774607, 43774646, MID_GREY, "Compiled (39 bp)"),
        track_label_width=0.22,
        zoom_title="d   K562_fp_0054070 (FOODIE-only)",
        base_fontsize=7.0,
    )

    save_nature_fig(fig, OUT, "Figure_3_K562_v2")


if __name__ == "__main__":
    main()
