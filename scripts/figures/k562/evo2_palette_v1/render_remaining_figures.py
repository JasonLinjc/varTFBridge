#!/usr/bin/env python3
"""Render Figure 1d-e, Figure 4, Figure 5 (6-panel), and Supplementary Figures S1-S2
in strict Nature Portfolio style (natrev-artworkguide.pdf):
- 183 mm (7.205 in) physical two-column width (136 mm for Supp. Fig. S1), 300 dpi + vector PDF.
- Helvetica/Arial 7-8 pt primary black typography (#111111), bold lowercase panel letters (a-f).
- Regional association and method-specific marginal PIP tracks.
- Evo 2-inspired palette across charts, pyGenomeTracks, IGV sequence tiles, and 0-2 bit PWM logos.

Run with: python
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D

from palette import (
    BLACK,
    BLUE,
    CORAL,
    DARK_GREY,
    ENRICHMENT_MAP,
    LIGHT_GREY,
    MID_GREY,
    NAVY,
    ROSE,
    SKY,
    STEEL,
)
from pygt_embed import (
    NATURE_2COL_IN,
    NATURE_15COL_IN,
    apply_nature_rcparams,
    draw_igv_base_track,
    embed_pygenometracks,
    nature_panel_heading,
    save_nature_fig,
    style_nature_axis,
)
from regional_finemapping import hk1_detail, locus_panel, slot

OUT = Path(__file__).resolve().parent
TRACK_DIR = OUT / "pygt_tracks"
ROOT = OUT.parents[3]
REPORTS = ROOT / "reports"


def read_tsv(path: Path):
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_pygt_inis():
    (TRACK_DIR / "fig1_hs2_globin.ini").write_text(
        f"""[x-axis]
where = top
fontsize = 7.0
height = 1.15

[loops]
file = {OUT.parent / "pygt_tracks" / "fig1_loops.links"}
file_type = links
links_type = arcs
color = {ROSE}
compact_arcs_level = 1
use_middle = true
height = 1.34
title = ChIA-PET

[chip]
file = {OUT.parent / "pygt_tracks" / "fig1_chip.bed"}
file_type = bed
color = {SKY}
border_color = {STEEL}
line_width = 1.0
display = collapsed
labels = false
height = 0.36
title = NFE2 ChIP

[foodie]
file = {OUT.parent / "pygt_tracks" / "fig1_foodie.bed"}
file_type = bed
color = {BLUE}
border_color = {BLUE}
line_width = 1.35
display = collapsed
labels = false
height = 0.36
title = FOODIE FP

[hs2]
file = {OUT.parent / "pygt_tracks" / "fig1_hs2_cre.bed"}
file_type = bed
color = {CORAL}
border_color = {ROSE}
line_width = 1.1
display = collapsed
labels = false
height = 0.34
title = HS2 CRE

[spacer]
height = 0.12

[genes]
file = {OUT.parent / "pygt_tracks" / "fig1_globin.gtf"}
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
arrow_interval = 7
height_utr = 0.48
fontsize = 7.0
fontstyle = italic
height = 1.25
title = Globin genes

[vlines]
file = {OUT.parent / "pygt_tracks" / "fig1_vline.bed"}
type = vlines
color = {DARK_GREY}
line_width = 0.8
line_style = dashed
"""
    )

    (TRACK_DIR / "fig4_hk1.ini").write_text(
        f"""[genes]
file = {OUT.parent / "pygt_tracks" / "fig4_hk1.gtf"}
file_type = gtf
prefered_name = transcript_name
merge_transcripts = false
style = UCSC
display = stacked
gene_rows = 2
labels = false
color = {NAVY}
border_color = {NAVY}
color_backbone = {DARK_GREY}
color_arrow = {DARK_GREY}
arrow_interval = 9
height_utr = 0.48
fontsize = 7.0
fontstyle = italic
height = 1.85
title = HK1 isoforms

"""
    )

    (TRACK_DIR / "fig5a_tk1_afmid.ini").write_text(
        f"""[genes]
file = {OUT.parent / "pygt_tracks" / "fig5_tk1_afmid.gtf"}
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
arrow_interval = 9
height_utr = 0.48
fontsize = 7.0
fontstyle = italic
height = 1.25
title = Genes

"""
    )

    (TRACK_DIR / "fig5b_homez.ini").write_text(
        f"""[loops]
file = {OUT.parent / "pygt_tracks" / "fig5b_loops.links"}
file_type = links
links_type = arcs
color = {ROSE}
compact_arcs_level = 1
use_middle = true
height = 0.78
title = ChIA-PET

[genes]
file = {OUT.parent / "pygt_tracks" / "fig5_homez_rnf212b.gtf"}
file_type = gtf
prefered_name = transcript_name
merge_transcripts = false
style = UCSC
display = stacked
gene_rows = 2
labels = false
color = {NAVY}
border_color = {NAVY}
color_backbone = {DARK_GREY}
color_arrow = {DARK_GREY}
arrow_interval = 9
height_utr = 0.48
fontsize = 7.0
fontstyle = italic
height = 1.95
title = Genes

"""
    )


def render_fig1d():
    fig = plt.figure(figsize=(NATURE_2COL_IN, 3.85), facecolor="white")
    gs = fig.add_gridspec(
        1,
        2,
        width_ratios=[0.78, 1.56],
        left=0.075,
        right=0.985,
        top=0.90,
        bottom=0.13,
        wspace=0.34,
    )
    counts = {
        r["cell"]: r
        for r in read_tsv(
            REPORTS
            / "foodie_eregulon_calibration_20261021/base_summary/base_counts.tsv"
        )
    }
    fpdir = ROOT / "data/FOODIE_latest_260818/PanCell21_NDR_FP/footprints"
    table = fig.add_subplot(slot(fig, 15, 208, 43, 129))
    table.set(xlim=(0, 1), ylim=(0, 4))
    table.axis("off")
    table.set_title(
        "d   Cell-matched regulatory networks",
        loc="left",
        weight="bold",
        fontsize=8,
        pad=2,
    )
    table.axhspan(2, 3, color="#E9F2FC", lw=0)
    table.hlines([0, 3], [0, 0], [1, 1], color=MID_GREY, lw=0.6)
    data = [["Cell", "Footprints", "TF modules", "Edges"]]
    for cell in ("K562", "GM12878", "HepG2"):
        with (fpdir / f"{cell}_NDR_Called_Footprints.bed").open() as fh:
            n = sum(1 for r in fh if r.startswith("chr"))
        row = counts[cell]
        data.append(
            [cell, f"{n:,}", row["base_programs"], f"{int(row['base_edges']):,}"]
        )
    for i, row in enumerate(data):
        for j, (x, value) in enumerate(zip([0.02, 0.475, 0.767, 0.97], row)):
            table.text(
                x,
                3.5 - i,
                value,
                ha="left" if not j else "right",
                va="center",
                fontsize=7.2,
                weight="bold" if not i else "normal",
            )
    metrics = read_tsv(
        REPORTS / "k562_cre_gene_crispr_benchmark_20261111/benchmark_metrics.tsv"
    )
    by_method = {
        r["method"]: r
        for r in metrics
        if r["rule"] == "any_overlap" and r["subset"] == "heldout"
    }
    ax = fig.add_subplot(slot(fig, 83, 205, 168, 238))
    fig.text(
        15 / (fig.get_figwidth() * 72),
        1 - 153 / (fig.get_figheight() * 72),
        "Held-out K562 CRISPR recall",
        weight="bold",
        fontsize=7.6,
    )
    for y, key, c in [
        (2, "rE2G", MID_GREY),
        (1, "rE2G_raw_FP", SKY),
        (0, "rE2G_network", BLUE),
    ]:
        row = by_method[key]
        assert int(row["positives"]) == 118
        val = 100 * float(row["recall"])
        ax.barh(y, val, height=0.53, color=c, edgecolor=DARK_GREY, lw=0.4)
        ax.text(val + 2, y, f"{val:.1f}%", ha="left", va="center", fontsize=7)
    ax.set(xlim=(0, 74), ylim=(-0.5, 2.5), xticks=[0, 20, 40, 60])
    ax.set_yticks(
        [2, 1, 0], ["rE2G", " + raw footprint", " + full network"], fontsize=7
    )
    ax.set_xlabel("Positive pairs recovered (%)", fontsize=7.3)
    style_nature_axis(ax, grid_axis="x")
    ax.tick_params(axis="y", length=0, pad=4)

    # Panel e: pyGenomeTracks β-globin LCR HS2 track stack + IGV 33-bp sequence & NFE2 PWM zoom
    right_gs = gs[1].subgridspec(2, 1, height_ratios=[1.57, 0.96], hspace=0.23)
    axes_1e = embed_pygenometracks(
        fig,
        right_gs[0, 0],
        TRACK_DIR / "fig1_hs2_globin.ini",
        chrom="chr11",
        start=5223500,
        end=5286500,
        track_label_width=0.22,
        panel_letter="e",
        panel_title="NFE2 at the HS2 enhancer in K562",
        header_ratio=0.17,
        label_fontsize=7.0,
    )
    g_ax1e = axes_1e[-1]
    g_ax1e.set_ylim(2.45, -0.22)
    for gx, gname, ha in [
        (5226267, "HBB", "center"),
        (5233660, "HBD", "center"),
        (5249400, "HBG1", "right"),
        (5253400, "HBG2", "left"),
        (5269145, "HBE1", "center"),
    ]:
        g_ax1e.text(
            gx,
            1.42,
            gname,
            ha=ha,
            va="top",
            fontsize=7.0,
            fontstyle="italic",
            color=BLACK,
        )
    draw_igv_base_track(
        fig,
        right_gs[1, 0],
        chrom="chr11",
        win_start0=5280746,
        win_end0=5280779,
        fp_start0=5280748,
        fp_end0=5280777,
        fp_label="FOODIE (29 bp)",
        motif_intervals0=[],
        motif_right_label="",
        pwm_logo_spec=("MA0841.2", 5280751, 5280761, "+", "NFE2 PWM\n(MA0841.2)"),
        track_label_width=0.22,
        parent_gene_ax=axes_1e[-1],
        zoom_title="HS2 footprint K562_fp_0032006",
        base_fontsize=7.0,
    )

    save_nature_fig(fig, OUT, "Figure_1d_HS2_network")


def compare_genes(fig, top, letter, rsid, genes, promoters, cage):
    """Contrast observed replicate TPM with the predicted CAGE response."""
    records = read_tsv(
        REPORTS / "manuscript_locus_review_20261104/chain_pair_extract.tsv"
    )
    w, h = fig.get_size_inches() * 72

    def label(x, y, text, **kwargs):
        fig.text(
            x / w,
            1 - (top + y) / h,
            text,
            fontsize=kwargs.pop("fontsize", 7),
            va="center",
            **kwargs,
        )

    label(
        279,
        0,
        letter
        + "   "
        + (
            "Both genes are expressed in K562"
            if letter == "c"
            else "K562 expression favours HOMEZ"
        ),
        fontsize=8,
        weight="bold",
    )
    label(280, 18, "RNA-seq (TPM)", weight="bold")
    label(371, 18, "Predicted CAGE attenuation (%)", weight="bold")
    ax = fig.add_subplot(slot(fig, 370, 504, top + 27, top + 99))
    ax.set(xlim=(-40, 90), ylim=(-0.58, 1.65), xticks=[-40, 0, 40, 80])
    ax.axvline(0, color=DARK_GREY, lw=0.65)
    ax.axhline(0.5, xmin=-0.68, color="#DBE3EE", lw=0.6, clip_on=False)
    for i, gene in enumerate(genes):
        (expr,) = {
            (float(r["target_tpm_rep1"]), float(r["target_tpm_rep2"]))
            for r in records
            if r["rsid"] == rsid and r["target_gene_symbol"] == gene
        }
        (prom,) = [r for r in promoters if r["gene"] == gene and r["rsid"] == rsid]
        y = 1 - i
        cy = 27 + (1.65 - y) / 2.23 * 72
        label(280, cy - 5, gene, fontstyle="italic", weight="bold")
        label(
            280,
            cy + 5,
            " / ".join(format(x, ".3f" if letter == "f" else ".2f") for x in expr),
        )
        for grp, off, col, mark in [
            ("motif_span", 0.21, BLUE, "o"),
            ("flank", -0.21, MID_GREY, "s"),
        ]:
            (record,) = [
                r
                for r in cage
                if r["endpoint_id"] == prom["endpoint_id"]
                and r["rsid"] == rsid
                and r["group"] == grp
            ]
            lo, hi = [100 * float(record[k]) for k in ("fraction_min", "fraction_max")]
            ax.plot(
                [lo, hi],
                [y + off] * 2,
                color=col,
                lw=2.0,
                marker=mark,
                ms=3.6,
                zorder=3,
            )
            left = lo > 20
            ax.text(
                lo - 6 if left else hi + 6,
                y + off,
                f"{lo:.1f} to {hi:.1f}",
                va="center",
                ha="right" if left else "left",
                fontsize=7,
                bbox=dict(fc="white", ec="none", pad=0.3),
            )
    style_nature_axis(ax, grid_axis="x")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="x", labelsize=7)
    ax.legend(
        handles=[
            Line2D([0], [0], marker=m, lw=2, markersize=4, color=c, label=l)
            for m, c, l in [("o", BLUE, "Motif edits"), ("s", MID_GREY, "Flank edits")]
        ],
        ncol=2,
        loc="upper center",
        bbox_to_anchor=(0.16, -0.17),
        frameon=False,
        fontsize=7,
    )


def render_fig4_and_fig5():
    prom_all = read_tsv(
        REPORTS
        / "three_case_promoter_integration_20261109/v2/promoter_transcript_ledger.tsv"
    )
    cage_all = read_tsv(
        REPORTS
        / "three_case_promoter_integration_20261109/v2/all_endpoint_evidence.tsv"
    )
    hk1_ed = read_tsv(
        REPORTS
        / "hk1_motif_splice_20261109/completed_20261109/review/endpoint_ranges.tsv"
    )

    # ---- FIGURE 4: HK1 (183 mm x 6.15 in) ----
    p_hk = sorted(
        [r for r in prom_all if r["rsid"] == "rs187500777"],
        key=lambda r: int(r["tss1"]),
    )

    fig4 = plt.figure(figsize=(NATURE_2COL_IN, 6.15), facecolor="white")
    locus_panel(fig4, slot(fig4, 59, 259, 26, 249), "a", "RC")
    hk1_detail(fig4, slot(fig4, 289, 502, 24, 111))
    draw_igv_base_track(
        fig4,
        slot(fig4, 277, 515, 150, 250),
        chrom="chr10",
        win_start0=69315753,
        win_end0=69315788,
        fp_start0=int(p_hk[0]["fp_start0"]),
        fp_end0=int(p_hk[0]["fp_end0"]),
        fp_label="FOODIE (21 bp)",
        motif_intervals0=[(69315759, 69315767), (69315758, 69315768)],
        motif_right_label="JUN / MAFK",
        pwm_logo_spec=("MA0099.4", 69315758, 69315767, "-", "FOS::JUN PWM\n(MA0099.4)"),
        variants=[(69315762, "A", "G", "rs187500777 A>G", "right")],
        tss_marker1=(69315785, "+", "Alt TSS"),
        track_label_width=0.23,
        zoom_title="K562_fp_0030549 (AP-1/MAFK core)",
        base_fontsize=7.0,
    )

    ax4c = fig4.add_subplot(slot(fig4, 108, 506, 307, 390))
    nature_panel_heading(
        ax4c,
        "c",
        "AlphaGenome predicts stronger attenuation after motif edits at the HK1 promoter",
        pad=6.5,
    )
    names4 = [
        "Alt. promoter CAGE",
        "First-exon RNA",
        "First-junction count",
        "First-donor usage",
        "Same-acceptor share",
    ]
    keys4 = [
        ("alt_promoter_CAGE", "CAGE_sum_reused"),
        ("alt_first_exon", "RNA_sum"),
        ("alt_first_junction", "junction_count"),
        ("alt_first_donor", "site_usage"),
        ("alt_first_junction", "same_acceptor_share"),
    ]
    levels4 = list(range(len(names4) - 1, -1, -1))
    ax4c.set(xlim=(-32, 86), ylim=(-0.55, len(names4) - 0.35))
    ax4c.axvline(0, color=DARK_GREY, lw=0.75)
    for (ep, ro), y in zip(keys4, levels4):
        sub = {
            r["group"]: r for r in hk1_ed if r["endpoint"] == ep and r["readout"] == ro
        }
        for grp, off, col in [("motif_span", 0.16, BLUE), ("flank", -0.16, MID_GREY)]:
            r = sub[grp]
            lo, hi = 100 * float(r["fraction_min"]), 100 * float(r["fraction_max"])
            ax4c.plot(
                [lo, hi],
                [y + off, y + off],
                color=col,
                lw=2.3,
                solid_capstyle="round",
                zorder=3,
            )
            ax4c.scatter(
                [lo, hi],
                [y + off, y + off],
                s=15,
                color=col,
                marker="s" if grp == "flank" else "o",
                zorder=4,
            )
            ax4c.text(
                hi + 1.6,
                y + off,
                f"{lo:.1f} to {hi:.1f}%",
                va="center",
                color=BLACK,
                fontsize=7.0,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.4),
                zorder=5,
            )
    style_nature_axis(ax4c, grid_axis="x")
    ax4c.set_yticks(levels4, names4, fontsize=7.2)
    ax4c.tick_params(axis="y", length=0, pad=5)
    ax4c.set_xlabel("Attenuation of predicted allelic contrast (%)", fontsize=7.5)
    ax4c.legend(
        handles=[
            Line2D(
                [0],
                [0],
                marker="o",
                color=BLUE,
                lw=2.0,
                markersize=4.5,
                label="Motif edits (20/27 attenuate all five)",
            ),
            Line2D(
                [0],
                [0],
                marker="s",
                color=MID_GREY,
                lw=2.0,
                markersize=4.5,
                label="Flank edits (7/60 attenuate all five)",
            ),
        ],
        loc="upper center",
        bbox_to_anchor=(0.45, -0.24),
        ncol=2,
        frameon=False,
        fontsize=7.2,
    )
    save_nature_fig(fig4, OUT, "Figure_4_HK1")

    # ---- FIGURE 5: 6-panel within single Nature page (183 mm x 8.85 in <= 225 mm) ----
    fig5 = plt.figure(figsize=(NATURE_2COL_IN, 8.85), facecolor="white")
    p_tk = {r["gene"]: r for r in prom_all if r["rsid"] == "rs144204502"}
    locus_panel(fig5, slot(fig5, 59, 259, 26, 271), "a", "MCV")
    draw_igv_base_track(
        fig5,
        slot(fig5, 276, 514, 22, 135),
        chrom="chr17",
        win_start0=78187139,
        win_end0=78187167,
        fp_start0=int(p_tk["TK1"]["fp_start0"]),
        fp_end0=int(p_tk["TK1"]["fp_end0"]),
        fp_label="FOODIE (16 bp)",
        motif_intervals0=[(78187149, 78187157)],
        motif_right_label="TFDP1",
        pwm_logo_spec=("MA0865.3", 78187148, 78187157, "-", "E2F8 PWM\n(MA0865.3)"),
        variants=[(78187152, "C", "T", "rs144204502 C>T", "right")],
        track_label_width=0.23,
        zoom_title="b   K562_fp_0049210 (predicted E2F motif loss)",
        base_fontsize=7.0,
    )

    compare_genes(fig5, 164, "c", "rs144204502", ("TK1", "AFMID"), prom_all, cage_all)

    p_hm = sorted(
        [r for r in prom_all if r["rsid"] == "rs10133795"], key=lambda r: int(r["tss1"])
    )
    locus_panel(fig5, slot(fig5, 59, 259, 341, 586), "d", "MRV")
    draw_igv_base_track(
        fig5,
        slot(fig5, 276, 514, 337, 450),
        chrom="chr14",
        win_start0=23280396,
        win_end0=23280433,
        fp_start0=int(p_hm[0]["fp_start0"]),
        fp_end0=int(p_hm[0]["fp_end0"]),
        fp_label="FOODIE (34 bp)",
        motif_intervals0=[(23280402, 23280409)],
        motif_right_label="GATA1",
        pwm_logo_spec=("MA0140.3", 23280403, 23280420, "+", "TAL1::GATA1\n(MA0140.3)"),
        variants=[(23280407, "A", "T", "rs10133795 A>T", "right")],
        track_label_width=0.23,
        zoom_title="e   K562_fp_0039246 (predicted GATA motif gain)",
        base_fontsize=7.0,
    )

    compare_genes(
        fig5, 479, "f", "rs10133795", ("HOMEZ", "RNF212B"), prom_all, cage_all
    )
    save_nature_fig(fig5, OUT, "Figure_5_TK1_AFMID_HOMEZ")


def render_supp_fig_s1():
    """Render Supplementary Figure S1 in Nature style (non-destructively preserving Supplementary_blood_S_LDSC)."""
    traits = ["rbc", "hgb", "hct", "mcv", "mch", "mchc", "rdw_cv", "mscv", "ret", "ret_p", "irf", "hlr", "hlr_p", "mrv", "wbc", "neut", "neut_p", "lym", "lym_p", "mono", "mono_p", "eo", "eo_p", "baso", "baso_p", "plt", "pct", "pdw", "mpv"]
    names = [t.upper().replace("RDW_CV", "RDW-CV").replace("_P", " %") for t in traits]
    atlas = read_tsv(REPORTS / "chip_enrichment_20261123/blood29_sldsc.tsv")
    lookup = {
        (r["cell"], r["annotation"], r["trait"]): r
        for r in atlas
        if r["cell"] in ("K562", "GM12878")
    }

    fig = plt.figure(figsize=(NATURE_15COL_IN, 7.60), facecolor="white")
    gs = fig.add_gridspec(
        1, 2, left=0.16, right=0.97, top=0.91, bottom=0.14, wspace=0.12
    )

    handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="w",
            markerfacecolor="white",
            markeredgecolor=BLACK,
            markeredgewidth=0.6,
            markersize=4.8,
            label="Nominal $\\mathit{P}$ < 0.05",
        ),
        Line2D(
            [0],
            [0],
            marker="*",
            color="w",
            markerfacecolor="white",
            markeredgecolor=BLACK,
            markeredgewidth=0.5,
            markersize=8.5,
            label="BH $\\mathit{q}$ < 0.05 (5,166 tests)",
        ),
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.54, 0.985),
        ncol=2,
        frameon=False,
        fontsize=7.2,
    )

    axs = []
    im = None
    for i, (letter, cell, sub_lbl) in enumerate(
        [("a", "K562", "K562 (erythroid)"), ("b", "GM12878", "GM12878 (lymphoid)")]
    ):
        ax = fig.add_subplot(gs[i])
        axs.append(ax)
        values = np.ma.masked_all((29, 3))
        for x, annotation in enumerate(("FPraw", "FP10", "NDRraw")):
            for y, trait in enumerate(traits):
                r = lookup[cell, annotation, trait]
                if r["qc_flags"].strip():
                    continue
                values[y, x] = float(r["Enrichment"])
                star = float(r["q_three_annotations_5166"]) < 0.05
                if star or float(r["Enrichment_p"]) < 0.05:
                    ax.plot(
                        x,
                        y,
                        "*" if star else "o",
                        ms=8.5 if star else 3.8,
                        mfc="white",
                        mec=BLACK,
                        mew=0.45,
                    )
        im = ax.imshow(
            values,
            aspect="auto",
            cmap=ENRICHMENT_MAP,
            norm=Normalize(1 - 52.5255, 1 + 52.5255),
        )
        ax.set_xticks(
            range(3),
            labels=["Raw FP", "FP ± 10 bp", "NDR"],
            rotation=30,
            ha="right",
            fontsize=7.0,
        )
        ax.set_yticks(range(29), labels=names if i == 0 else [""] * 29, fontsize=7.0)
        nature_panel_heading(ax, letter, sub_lbl, pad=6.5)
        for y_sep in [7.5, 13.5, 24.5]:
            ax.axhline(y_sep, color=DARK_GREY, lw=0.55)
        for sp in ax.spines.values():
            sp.set_color(DARK_GREY)
            sp.set_linewidth(0.6)

    cax = fig.add_axes([0.23, 0.055, 0.62, 0.018])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="both")
    cb.set_ticks([-40, -20, 1, 20, 40])
    cb.set_label("S-LDSC heritability enrichment (fold)", fontsize=7.5, color=BLACK)
    cb.ax.tick_params(labelsize=7.0, colors=BLACK)
    save_nature_fig(fig, OUT, "Supplementary_Figure_S1_blood_SLDSC")


def render_supp_fig_s2():
    sum_rows = {
        r["annotation"]: r
        for r in read_tsv(
            REPORTS / "k562_3partition_sldsc_20261224/3part_sldsc_summary.tsv"
        )
    }
    all_rows = read_tsv(
        REPORTS / "k562_3partition_sldsc_20261224/3part_sldsc_all_rows.tsv"
    )
    vsum = json.loads(
        (
            REPORTS
            / "k562_3partition_sldsc_20261224/s1_s2_variant_partition_summary.json"
        ).read_text()
    )

    fig = plt.figure(figsize=(NATURE_2COL_IN, 3.35), facecolor="white")
    gs = fig.add_gridspec(
        1,
        3,
        width_ratios=[1.02, 1.28, 1.05],
        left=0.075,
        right=0.985,
        top=0.86,
        bottom=0.17,
        wspace=0.30,
    )

    # Panel a: Median enrichment across 3 disjoint partitions
    ax1 = fig.add_subplot(gs[0])
    nature_panel_heading(ax1, "a", "Disjoint 3-partition S-LDSC", pad=6.5)
    parts = ["Shared_F_D", "FOODIE_only", "DNaseFP_only"]
    plbls = ["Shared", "FOODIE\nonly", "DNase\nonly"]
    er_v = [float(sum_rows[p]["eryth14_med_Enrich"]) for p in parts]
    ne_v = [float(sum_rows[p]["noneryth15_med_Enrich"]) for p in parts]
    x = np.arange(3)
    w = 0.34
    ax1.bar(
        x - w / 2,
        er_v,
        width=w,
        color=NAVY,
        label="Erythroid (14)",
        edgecolor=DARK_GREY,
        linewidth=0.4,
    )
    ax1.bar(
        x + w / 2,
        ne_v,
        width=w,
        color=LIGHT_GREY,
        edgecolor=MID_GREY,
        lw=0.5,
        label="Non-erythroid (15)",
    )
    for xi, ev in zip(x, er_v):
        ax1.text(
            xi - w / 2, ev + 2.0, f"{ev:.0f}×", ha="center", fontsize=7.0, color=BLACK
        )
    ax1.set_xticks(x, plbls, fontsize=7.0)
    ax1.set_ylim(0, 106)
    ax1.set_ylabel("Median enrichment (fold)", fontsize=7.5)
    ax1.legend(loc="upper right", frameon=False, fontsize=7.0, handlelength=1.0)
    style_nature_axis(ax1, grid_axis="y")

    # Panel b: Erythroid-14 conditional Z
    ax2 = fig.add_subplot(gs[1])
    nature_panel_heading(ax2, "b", "Erythroid conditional Z", pad=6.5)
    by_t = {}
    for r in all_rows:
        if r["lineage"] == "erythroid14":
            by_t.setdefault(r["trait"], {})[r["annotation"]] = float(r["Coefficient_Z"])
    t_ord = sorted(by_t, key=lambda t: by_t[t]["Shared_F_D"], reverse=True)
    yy = np.arange(len(t_ord))
    ax2.axvline(0, color=DARK_GREY, lw=0.7)
    ax2.axvline(1.96, color=MID_GREY, lw=0.65, ls="--")
    for i, t in enumerate(t_ord):
        d = by_t[t]
        ax2.scatter(
            d["Shared_F_D"],
            i - 0.32,
            color=SKY,
            edgecolors=NAVY,
            linewidths=0.45,
            marker="D",
            s=8.5,
            zorder=4,
            label="Shared" if i == 0 else "",
        )
        ax2.scatter(
            d["FOODIE_only"],
            i,
            color=BLUE,
            marker="o",
            s=10.5,
            linewidth=0,
            zorder=4,
            label="FOODIE only" if i == 0 else "",
        )
        ax2.scatter(
            d["DNaseFP_only"],
            i + 0.32,
            color=MID_GREY,
            marker="s",
            s=9.5,
            linewidth=0,
            zorder=3,
            label="DNase only" if i == 0 else "",
        )
    ax2.set_yticks(
        yy,
        [t.upper().replace("RDW_CV", "RDW-CV").replace("_P", " %") for t in t_ord],
        fontsize=7.0,
    )
    ax2.set_xlim(-1.35, 2.90)
    ax2.set_ylim(len(t_ord) - 0.35, -2.35)
    for k in range(0, len(t_ord), 2):
        ax2.axhspan(k - 0.48, k + 0.48, facecolor="#F3F6FA", lw=0, zorder=0)
    ax2.set_xlabel("Joint conditional $\\mathit{Z}$-score", fontsize=7.5)
    ax2.legend(
        loc="upper center",
        frameon=True,
        framealpha=1,
        facecolor="white",
        edgecolor="none",
        fontsize=7.0,
        ncol=3,
        handlelength=0.9,
        handletextpad=0.25,
        columnspacing=0.55,
        borderaxespad=0.1,
    )
    style_nature_axis(ax2, grid_axis="x")
    ax2.tick_params(axis="y", length=2.0, pad=2)

    # Panel c: Variant-level partition mapping
    ax3 = fig.add_subplot(gs[2])
    nature_panel_heading(ax3, "c", "Candidates in FOODIE only", pad=6.5)
    grps = [
        ("1A/1B\n(8)", "TIER1AB_8"),
        ("2A\n(4)", "Tier2A_Mismatch_Sensitive_Fixed_Rescue"),
        ("2B\n(32)", "Tier2B_Credible_Qualified"),
        ("S2\n(44)", "ALL_S2_44"),
        ("S1\n(210)", "ALL_S1_210"),
    ]
    xg = np.arange(len(grps))
    fo_pct = [
        100.0 * vsum[k]["foodie_only_vs_dnase_m10"] / vsum[k]["n"] for _, k in grps
    ]
    sh_pct = [100.0 * vsum[k]["in_dnase_m10"] / vsum[k]["n"] for _, k in grps]
    ax3.bar(
        xg,
        fo_pct,
        width=0.58,
        color=BLUE,
        label="FOODIE only",
        edgecolor=DARK_GREY,
        linewidth=0.4,
    )
    ax3.bar(
        xg,
        sh_pct,
        width=0.58,
        bottom=fo_pct,
        color=SKY,
        label="Shared",
        edgecolor=DARK_GREY,
        linewidth=0.4,
    )
    for xi, fp in zip(xg, fo_pct):
        if fp > 0:
            ax3.text(
                xi,
                fp / 2,
                f"{fp:.0f}%",
                ha="center",
                va="center",
                fontsize=7.0,
                color="white",
                fontweight="bold",
            )
        else:
            ax3.text(
                xi,
                50.0,
                "0%",
                ha="center",
                va="center",
                fontsize=7.0,
                color=BLACK,
                fontweight="bold",
            )
    ax3.set_xticks(xg, [lbl for lbl, _ in grps], fontsize=7.0)
    ax3.set_ylim(0, 122)
    ax3.set_yticks([0, 50, 100])
    ax3.set_ylabel("Candidate share (%)", fontsize=7.5)
    ax3.legend(
        loc="upper right",
        frameon=False,
        fontsize=7.0,
        ncol=2,
        columnspacing=0.7,
        handlelength=0.9,
    )
    style_nature_axis(ax3, grid_axis="y")

    save_nature_fig(fig, OUT, "Supplementary_Figure_S2_3partition_SLDSC")


if __name__ == "__main__":
    apply_nature_rcparams()
    TRACK_DIR.mkdir(parents=True, exist_ok=True)
    write_pygt_inis()
    render_fig1d()
    render_fig4_and_fig5()
    render_supp_fig_s1()
    render_supp_fig_s2()
