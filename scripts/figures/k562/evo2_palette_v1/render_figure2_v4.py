#!/usr/bin/env python3
"""Render Figure 2 v4 in strict Nature Portfolio style (183 mm = 7.205 in two-column width,
Helvetica/Arial 7-8 pt primary black typography, Evo 2-inspired palette, 300 dpi).

Non-destructively preserves Figure_2_K562, Figure_2_equal_coverage_v2, and Figure_2_equal_coverage_v3.
Run with: python
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from palette import BLACK, BLUE, CORAL, DARK_GREY, ERYTH_BG, MID_GREY, ROSE
from pygt_embed import (
    NATURE_2COL_IN,
    apply_nature_rcparams,
    nature_panel_heading,
    save_nature_fig,
    style_nature_axis,
)

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[3]


def read_tsv(path: Path):
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def med(vals: list[float]) -> float:
    v = sorted(vals)
    n = len(v)
    return v[n // 2] if n % 2 else 0.5 * (v[n // 2 - 1] + v[n // 2])


def load_joint(path: Path, model: str, a1: str, a2: str):
    rows = read_tsv(path)
    by_t: dict[str, dict[str, dict[str, str]]] = {}
    for r in rows:
        if r["model"] == model:
            by_t.setdefault(r["trait"], {})[r["annotation"]] = r
    er, ne = [], []
    for t, d in by_t.items():
        r1, r2 = d[a1], d[a2]
        item = {
            "raw": t,
            "trait": t.upper().replace("RDW_CV", "RDW-CV").replace("_P", " %"),
            "lineage": r1["lineage"],
            "z1": float(r1["Coefficient_Z"]),
            "q1": float(r1["q_pos_BH29"]),
            "z2": float(r2["Coefficient_Z"]),
            "q2": float(r2["q_pos_BH29"]),
        }
        (er if item["lineage"] == "erythroid14" else ne).append(item)
    er.sort(key=lambda x: x["z1"], reverse=True)
    ne.sort(key=lambda x: x["z1"], reverse=True)
    return er, ne


def draw_grouped_dumbbell(
    ax, er, ne, c2, mk2_base, letter, heading, show_q_vals=False, highlight_best_q=False
):
    pos, data = [], []
    y = 0.0
    for d in er:
        pos.append(y)
        data.append(d)
        y += 1.0
    sep_y = y - 0.1
    y += 0.85
    for d in ne:
        pos.append(y)
        data.append(d)
        y += 1.0
    max_y = y - 0.35

    ax.axhspan(-0.55, len(er) - 0.45, color=ERYTH_BG, zorder=0, lw=0)
    ax.axhline(sep_y, color=MID_GREY, lw=0.65, ls=":", zorder=1)
    ax.axvline(0, color=DARK_GREY, lw=0.75, zorder=1)
    ax.axvline(1.96, color=MID_GREY, lw=0.65, ls="--", zorder=1)

    for yi, d in zip(pos, data):
        lc = "#AFC6E9" if d["z1"] > d["z2"] else "#CBD5E1"
        # Separate close point pairs within the trait row, preserving exact Z values.
        dy = 0.245 if abs(d["z1"] - d["z2"]) < 0.17 else 0.0
        ax.plot([d["z1"], d["z2"]], [yi - dy, yi + dy], color=lc, lw=1.35, zorder=2)
        mk2 = "D" if d["q2"] < 0.05 else mk2_base
        ax.scatter(
            d["z2"],
            yi + dy,
            s=22 if mk2 == "D" else 17,
            marker=mk2,
            color=c2,
            edgecolor=BLACK if mk2 == "D" else "none",
            lw=0.55,
            zorder=3,
        )
        mk1 = "D" if d["q1"] < 0.05 else "o"
        ax.scatter(
            d["z1"],
            yi - dy,
            s=26 if mk1 == "D" else 19,
            marker=mk1,
            color=BLUE,
            edgecolor=BLACK if mk1 == "D" else "none",
            lw=0.6,
            zorder=4,
        )
        if show_q_vals and d["q1"] < 0.05:
            ax.text(
                d["z1"] + 0.20,
                yi,
                f"{d['q1']:.3f}",
                va="center",
                ha="left",
                fontsize=7.0,
                color=BLACK,
            )
        elif highlight_best_q and d["raw"] == "mchc":
            ax.text(
                d["z1"] + 0.20,
                yi,
                f"{d['q1']:.3f}",
                va="center",
                ha="left",
                fontsize=7.0,
                color=BLACK,
                fontstyle="italic",
            )

    ax.set_yticks(pos)
    ax.set_yticklabels([d["trait"] for d in data], fontsize=7.0, color=BLACK)
    ax.tick_params(axis="y", length=2.2, pad=2.5)

    ax.text(
        -2.88,
        0.35,
        "Erythroid (14)",
        fontsize=7.0,
        color=BLACK,
        fontweight="bold",
        va="top",
    )
    ax.text(
        -2.88,
        sep_y + 0.78,
        "Non-erythroid (15)",
        fontsize=7.0,
        color=BLACK,
        fontweight="bold",
        va="top",
    )
    ax.text(
        1.96,
        max_y - 0.15,
        "P = 0.05",
        fontsize=7.0,
        color=BLACK,
        fontstyle="italic",
        ha="center",
        va="bottom",
        bbox=dict(
            boxstyle="round,pad=0.08", facecolor="white", edgecolor="none", alpha=0.9
        ),
    )

    ax.set_ylim(max_y, -0.6)
    ax.set_xlim(-3.0, 3.88)
    ax.set_xticks([-2, 0, 1.96, 3])
    ax.set_xticklabels(["−2", "0", "1.96", "3"], fontsize=7.0)
    ax.set_xlabel("Joint conditional $\\mathit{Z}$-score", fontsize=7.5)
    nature_panel_heading(ax, letter, heading, pad=6.5)
    style_nature_axis(ax, grid_axis="x")


def main():
    apply_nature_rcparams()

    tf_rows = read_tsv(
        ROOT / "reports/k562_chip_target_stratification_20261224/per_tf_overlap_310.tsv"
    )
    ms_rows = read_tsv(
        ROOT
        / "reports/k562_chip_target_stratification_20261224/matched_summit100_per_target_310.tsv"
    )
    mg_rows = {
        r["group"]: r
        for r in read_tsv(
            ROOT
            / "reports/k562_chip_target_stratification_20261224/matched_summit100_groups.tsv"
        )
    }
    cf_er, cf_ne = load_joint(
        ROOT / "reports/k562_cfoot_matched_foodie_20261223/matched_sldsc_all_rows.tsv",
        "joint_FOODIE_vs_cFOOT_matched_FP10",
        "FOODIE_FP10",
        "cFOOT_matched_FP10",
    )
    dn_er, dn_ne = load_joint(
        ROOT
        / "reports/k562_dnasefp_matched_foodie_20261223/matched_sldsc_all_rows.tsv",
        "joint_FOODIE_vs_DNaseFP_matched_FP10",
        "FOODIE_FP10",
        "DNaseFP_matched_FP10",
    )

    # Preserve the same trait rows across both comparisons.
    for first, second in [(cf_er, dn_er), (cf_ne, dn_ne)]:
        order = {row["raw"]: i for i, row in enumerate(first)}
        assert set(order) == {row["raw"] for row in second}
        second.sort(key=lambda row: order[row["raw"]])
    fig = plt.figure(figsize=(NATURE_2COL_IN, 8.45), facecolor="white")
    outer = fig.add_gridspec(
        2,
        1,
        height_ratios=[1.02, 1.82],
        left=0.085,
        right=0.985,
        top=0.905,
        bottom=0.055,
        hspace=0.24,
    )
    top = outer[0].subgridspec(1, 3, width_ratios=[1.04, 1.04, 1.14], wspace=0.46)
    bot = outer[1].subgridspec(1, 2, wspace=0.26)

    # Clean Nature symbol key (8 pt black roman, concise labels)
    handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="w",
            markerfacecolor=BLUE,
            markersize=6.0,
            label="FOODIE",
        ),
        Line2D(
            [0],
            [0],
            marker="s",
            color="w",
            markerfacecolor=MID_GREY,
            markersize=5.6,
            label="DNase footprint",
        ),
        Line2D(
            [0],
            [0],
            marker="^",
            color="w",
            markerfacecolor=ROSE,
            markersize=6.0,
            label="cFOOT-seq",
        ),
        Line2D(
            [0],
            [0],
            marker="D",
            color="w",
            markerfacecolor=BLUE,
            markeredgecolor=BLACK,
            markeredgewidth=0.6,
            markersize=5.4,
            label="One-sided BH q < 0.05",
        ),
        Patch(facecolor=ERYTH_BG, edgecolor="#AFC6E9", label="Erythroid traits (14)"),
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.52, 0.992),
        ncol=3,
        frameon=False,
        fontsize=7.3,
        columnspacing=1.2,
        handletextpad=0.4,
    )

    # Independent S-LDSC models at the original and matched genomic spans.
    ax_a = fig.add_subplot(top[0])
    base = read_tsv(
        ROOT / "results/K562_cFOOT_new_FOODIE_DNaseFP_29traits/matched_29traits.tsv"
    )
    for name, folder, mk, c, shift in [
        ("DNase FP", "dnasefp", "s", MID_GREY, 4),
        ("cFOOT", "cfoot", "^", ROSE, 0),
        ("New FOODIE", None, "o", BLUE, -4),
    ]:
        rows = [r for r in base if r["annotation"] == "FP10" and r["method"] == name]
        default = med([float(r["Enrichment"]) for r in rows])
        matched = default
        if folder:
            fit = read_tsv(
                ROOT
                / f"reports/k562_{folder}_matched_foodie_20261223/matched_sldsc_all_rows.tsv"
            )
            selected = [r for r in fit if not r["model"].startswith("joint_")]
            assert len(rows) == len(selected) == 29 and {
                {"lym": "lymph", "lym_p": "lymph_p"}.get(r["trait"], r["trait"])
                for r in rows
            } == {r["trait"] for r in selected}
            matched = med([float(r["Enrichment"]) for r in selected])
        ax_a.plot([0, 1], [default, matched], color=c, lw=1.3, zorder=2)
        ax_a.scatter(
            [0],
            [default],
            marker=mk,
            facecolor="white" if folder else c,
            edgecolor=c,
            s=23,
            lw=1,
            zorder=3,
        )
        ax_a.scatter([1], [matched], marker=mk, color=c, s=23, zorder=4)
        ax_a.text(-0.07, default, f"{default:.2f}", ha="right", va="center", fontsize=7)
        ax_a.annotate(
            f"{matched:.2f}",
            (1, matched),
            xytext=(6, shift),
            textcoords="offset points",
            va="center",
            fontsize=7,
        )
    ax_a.set(xlim=(-0.45, 1.45), ylim=(0, 40), yticks=[0, 10, 20, 30, 40])
    ax_a.set_xticks([0, 1], ["Default", "2.30 Mb"], fontsize=7)
    ax_a.set_xlabel("Annotation span", fontsize=7.5)
    ax_a.set_ylabel("Median enrichment (fold)", fontsize=7.5)
    nature_panel_heading(ax_a, "a", "Blood traits (n = 29)", pad=6.5)
    style_nature_axis(ax_a, grid_axis="y")

    # Panel b: Non-saturated per-target overlap across Lambert categories
    ax_b = fig.add_subplot(top[1])
    cats = [
        ("All\n(310)", tf_rows),
        ("TF\n(161)", [r for r in tf_rows if r["lambert_is_tf"] == "Yes"]),
        ("No\n(96)", [r for r in tf_rows if r["lambert_is_tf"] == "No"]),
        ("Unl.\n(53)", [r for r in tf_rows if r["lambert_is_tf"] == "Unlisted"]),
        (
            "Ery.\n(7)",
            [
                r
                for r in tf_rows
                if r["target"]
                in {"GATA1", "GATA2", "TAL1", "NFE2", "BACH1", "MAFF", "MAFK"}
            ],
        ),
    ]
    x = np.arange(len(cats))
    w = 0.25
    fv = [med([float(r["FOODIE_FP10_pct"]) for r in sub]) for _, sub in cats]
    dv = [med([float(r["DNaseFP_matched_FP10_pct"]) for r in sub]) for _, sub in cats]
    cv = [med([float(r["cFOOT_matched_FP10_pct"]) for r in sub]) for _, sub in cats]
    ax_b.bar(
        x - w, fv, width=w, color=BLUE, zorder=3, edgecolor=DARK_GREY, linewidth=0.4
    )
    ax_b.bar(
        x, dv, width=w, color=MID_GREY, zorder=3, edgecolor=DARK_GREY, linewidth=0.4
    )
    ax_b.bar(
        x + w, cv, width=w, color=CORAL, zorder=3, edgecolor=DARK_GREY, linewidth=0.4
    )
    ax_b.set_xticks(x)
    ax_b.set_xticklabels([lbl for lbl, _ in cats], fontsize=7.0)
    ax_b.set_ylim(0, 19.5)
    ax_b.set_yticks([0, 5, 10, 15])
    ax_b.set_ylabel("Median target overlap (% bp)", fontsize=7.5)
    nature_panel_heading(ax_b, "b", "Per-target overlap", pad=6.5)
    style_nature_axis(ax_b, grid_axis="y")

    # Panel c: Covariate-matched summit ± 100 bp (top 5 + bottom 5 + 3 groups per Nature 5-item grouping rule!)
    ax_c = fig.add_subplot(top[2])
    s_pos = sorted(ms_rows, key=lambda r: float(r["F_minus_D_pp"]), reverse=True)[:5]
    s_neg = sorted(ms_rows, key=lambda r: float(r["F_minus_D_pp"]))[:5]
    g_order = [
        ("CTCF/coh. (3)", mg_rows["CTCF_Cohesin_3"]),
        ("Pol II core (4)", mg_rows["Pol2_CorePromoter_4"]),
        ("Erythroid (7)", mg_rows["Erythroid_core_7"]),
    ]
    labels_c = [
        f"{r['target']}{'*' if r['lambert_is_tf'] == 'Yes' else ''}" for r in s_pos
    ]
    labels_c += [
        f"{r['target']}{'*' if r['lambert_is_tf'] == 'Yes' else ''}"
        for r in reversed(s_neg)
    ]
    vals_c = [float(r["F_minus_D_pp"]) for r in s_pos] + [
        float(r["F_minus_D_pp"]) for r in reversed(s_neg)
    ]
    los_c = [
        (float(r["boot95_lo_pp"]) if r["boot95_lo_pp"] else None) for r in s_pos
    ] + [
        (float(r["boot95_lo_pp"]) if r["boot95_lo_pp"] else None)
        for r in reversed(s_neg)
    ]
    his_c = [
        (float(r["boot95_hi_pp"]) if r["boot95_hi_pp"] else None) for r in s_pos
    ] + [
        (float(r["boot95_hi_pp"]) if r["boot95_hi_pp"] else None)
        for r in reversed(s_neg)
    ]
    is_grp = [False] * len(vals_c)
    for gl, gr in g_order:
        labels_c.append(gl)
        vals_c.append(float(gr["F_minus_D_pp"]))
        los_c.append(float(gr["boot95_lo_pp"]))
        his_c.append(float(gr["boot95_hi_pp"]))
        is_grp.append(True)

    yy = (
        list(range(5))
        + list(range(5.7, 10.7) if False else [5.7 + i for i in range(5)])
        + [11.8, 12.8, 13.8]
    )
    cols_c = [BLUE if v > 0 else MID_GREY for v in vals_c]
    ax_c.barh(
        yy,
        vals_c,
        color=cols_c,
        height=0.68,
        zorder=3,
        edgecolor=DARK_GREY,
        linewidth=0.4,
    )
    for yv, lo, hi in zip(yy, los_c, his_c):
        if lo is not None and hi is not None:
            ax_c.plot([lo, hi], [yv, yv], color=BLACK, lw=0.85, zorder=4)
    ax_c.axhline(5.05, color="#CBD5E1", lw=0.6, ls=":")
    ax_c.axhline(11.1, color=DARK_GREY, lw=0.7, ls="-")
    ax_c.axvline(0, color=BLACK, lw=0.75, zorder=4)
    ax_c.set_yticks(yy)
    ax_c.set_yticklabels(labels_c, fontsize=7.0, color=BLACK)
    ax_c.tick_params(axis="y", length=2.0, pad=2.5)
    for lbl, gflag in zip(ax_c.get_yticklabels(), is_grp):
        if gflag:
            lbl.set_fontweight("bold")
    ax_c.set_ylim(14.6, -0.7)
    ax_c.set_xlim(-6.2, 11.0)
    ax_c.set_xticks([-5, 0, 5, 10])
    ax_c.set_xticklabels(["−5", "0", "5", "10"], fontsize=7.0)
    ax_c.set_xlabel("FOODIE − DNase (pp)", fontsize=7.5)
    nature_panel_heading(ax_c, "c", "Matched summit ± 100 bp", pad=6.5)
    style_nature_axis(ax_c, grid_axis="x")

    # Panels d & e: Joint S-LDSC dumbbells
    ax_d = fig.add_subplot(bot[0])
    draw_grouped_dumbbell(
        ax_d,
        cf_er,
        cf_ne,
        ROSE,
        "^",
        "d",
        "Joint S-LDSC with cFOOT-seq",
        show_q_vals=True,
    )
    ax_e = fig.add_subplot(bot[1])
    draw_grouped_dumbbell(
        ax_e,
        dn_er,
        dn_ne,
        MID_GREY,
        "s",
        "e",
        "Joint S-LDSC with DNase footprints",
        highlight_best_q=True,
    )

    save_nature_fig(fig, OUT, "Figure_2_equal_coverage_v4")


if __name__ == "__main__":
    main()
