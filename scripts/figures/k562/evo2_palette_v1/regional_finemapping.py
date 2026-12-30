"""Display archived marginal PIPs and local GWAS on shared GRCh38 coordinates."""

import csv
import json
from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

from palette import BLACK, BLUE, CORAL, DARK_GREY, MID_GREY, NAVY, STEEL

DATA = (
    Path(__file__).resolve().parents[4]
    / "reports/manuscript_finemapping_figures_20261224"
)
LD = LinearSegmentedColormap.from_list("r2", ["#C6CDD6", "#8DCCEB", "#408ECC", NAVY])
PARTNERS = {"IRF": "rs649540", "RC": "rs182898363"}
YMAX = {"IRF": 8, "RC": 220, "MCV": 40, "MRV": 10}


def load_locus(trait):
    (meta,) = [
        m
        for m in json.loads((DATA / "regional_fits.json").read_text())["meta"]
        if m["region"].startswith(trait + "clump_")
    ]
    with (DATA / "regional_plot.tsv").open() as f:
        rows = [
            row for row in csv.DictReader(f, delimiter="\t") if row["trait"] == trait
        ]
    assert len(rows) == meta["plotted_n"]
    return meta, rows


TRACKS = DATA.parent / "manuscript_shared_axes_20261224/tracks"
SETTINGS = {
    "IRF": ("fig3", "fig3_kcnn4.ini", "K562_fp_0054070", "KCNN4", 32, "MAZ / CTCFL"),
    "RC": ("fig4", "fig4_hk1.ini", "K562_fp_0030549", "HK1", 21, "AP-1 / MAF"),
    "MCV": (
        "fig5a",
        "fig5a_tk1_afmid.ini",
        "K562_fp_0049210",
        "TK1–AFMID",
        16,
        "E2F6 / E2F8",
    ),
    "MRV": (
        "fig5b",
        "fig5b_homez.ini",
        "K562_fp_0039246",
        "HOMEZ",
        34,
        "GATA / TAL1\nHMBOX1",
    ),
}


def slot(fig, left, right, top, bottom):
    """Place a subfigure using points from the upper left corner."""
    w, h = fig.get_size_inches() * 72
    return fig.add_gridspec(
        1, 1, left=left / w, right=right / w, top=1 - top / h, bottom=1 - bottom / h
    )[0, 0]


def intervals(trait, kind):
    path = TRACKS / (SETTINGS[trait][0] + "_" + kind + ".bed")
    with path.open() as f:
        return [
            (int(a), int(b), name[0] if name else "")
            for _, a, b, *name in csv.reader(f, delimiter="\t")
        ]


def track_depth(trait):
    return (
        21
        + (20 if trait == "MRV" else 12)
        + 14 * {"IRF": 2, "RC": 0, "MCV": 0, "MRV": 1}[trait]
        + (42 if trait in ("RC", "MRV") else 25)
        + 3
    )


def regional_tracks(fig, trait, axes, anchor, chrom, top):
    """Use one shared bp coordinate system and keep annotations outside the data."""
    import matplotlib.pyplot as plt
    from pygenometracks.tracksClass import PlotTracks

    from palette import ERYTH_BG, SKY
    from pygt_embed import draw_contact_arcs

    _, ini, focal, _, length, chip = SETTINGS[trait]
    w, h = fig.get_size_inches() * 72
    box = axes[0].get_position()
    x0, dx = box.x0, box.width
    lo, hi = axes[0].get_xlim()
    expected_bottom = top - track_depth(trait)
    all_axes = list(axes)

    def strip(label, height, bold=False):
        nonlocal top
        top -= height
        ax = fig.add_axes([x0, top / h, dx, height / h], sharex=axes[0])
        all_axes.append(ax)
        ax.set_axis_off()
        ax.set_ylim(0, 1)
        fig.text(
            x0 - 5 / w,
            (top + height / 2) / h,
            label,
            fontsize=7,
            ha="right",
            va="center",
            fontweight="bold" if bold else "normal",
            color=BLACK,
        )
        return ax

    fp = strip("", 21)
    fig.text(
        x0 - 5 / w,
        (top + 14.4) / h,
        "FOODIE",
        ha="right",
        va="center",
        fontsize=7,
        weight="bold",
        color=BLACK,
    )
    fp.axhspan(0.08, 0.92, facecolor=ERYTH_BG, lw=0)
    raw = intervals(trait, "foodie")
    ((a, b, _),) = [s for s in raw if s[2] == focal]
    assert a < anchor <= b and b - a == length
    for start, end, name in raw:
        fp.vlines((start + end + 1) / 2, 0.27, 0.73, color=STEEL, lw=1.05)
    fp.plot(
        [(a + b + 1) / 2],
        [0.5],
        marker="D",
        ms=4.5,
        mfc=BLUE,
        mec=BLACK,
        mew=0.45,
        zorder=5,
    )
    fig.text(
        x0 - 5 / w,
        (top + 6.1) / h,
        f"$n$ = {len(raw)}",
        ha="right",
        va="center",
        fontsize=7,
        color=DARK_GREY,
    )
    peaks = strip(chip, 20 if trait == "MRV" else 12)
    for a, b, _ in intervals(trait, "chip"):
        peaks.add_patch(
            Rectangle((a + 0.5, 0.28), b - a, 0.44, fc=SKY, ec=STEEL, lw=0.65)
        )
    ini_path = Path(__file__).parent / "pygt_tracks" / ini
    with plt.rc_context():
        trp = PlotTracks(
            str(ini_path),
            fig_width=12,
            fontsize=7,
            dpi=300,
            plot_regions=[(chrom, int(lo), int(hi))],
        )
        try:
            for track in trp.track_obj_list:
                kind = track.TRACK_TYPE
                if kind not in ("links", "gtf"):
                    continue
                if kind == "links":
                    ar = strip(track.properties["title"], 14)
                    draw_contact_arcs(ar, track, chrom, label_pet=trait == "MRV")
                else:
                    gene = strip(
                        "Isoforms" if trait == "RC" else "Genes",
                        42 if trait in ("RC", "MRV") else 25,
                    )
                    track.plot(gene, chrom, int(lo), int(hi))
        finally:
            trp.close_files()

    def name(x, y, s, ha="center", va="top"):
        gene.text(x, y, s, ha=ha, va=va, fontsize=7, fontstyle="italic", color=BLACK)

    if trait == "IRF":
        gene.set_ylim(2.55, -0.35)
        name(43772200, 1.40, "KCNN4", "right")
        name(43796900, 1.40, "LYPD5")
    if trait == "RC":
        gene.set_ylim(4.95, -1.75)
        name(69318850, -0.4, "HK1 erythroid", "left", "bottom")
        name(69318850, 3.58, "HK1 MANE", "left")
    if trait == "MCV":
        gene.set_ylim(2.55, -0.35)
        name(78184400, 1.4, "TK1 (−)", "right")
        name(78190400, 1.4, "AFMID (+)", "left")
    if trait == "MRV":
        gene.set_ylim(5.65, -0.35)
        name(23255000, 1.42, "RNF212B (+)")
        name(23283100, 3.8, "HOMEZ (−)", "left")
    for ax in all_axes[3:]:
        ax.axvline(anchor, color=MID_GREY, linestyle=(0, (2, 2)), lw=0.55, zorder=1.6)
    ruler = strip("", 3)
    assert abs(top - expected_bottom) < 1e-6
    ruler.set_axis_on()
    ruler.spines[["top", "left", "right"]].set_visible(False)
    ruler.spines["bottom"].set_linewidth(0.55)
    ruler.set_yticks([])
    mid = (lo + hi) / 2
    ticks = mid + np.arange(-40000, 40001, 20000)
    ruler.set_xticks(ticks, [f"{v / 1e6:.3f}" for v in ticks])
    ruler.tick_params(axis="x", pad=2, length=2.5, labelsize=7, width=0.5)
    ruler.set_xlabel(f"{chrom} position (Mb, GRCh38)", fontsize=7.2, labelpad=2.5)
    for ax in axes:
        ax.tick_params(axis="x", bottom=False, labelbottom=False)
    assert np.allclose(axes[0].get_xlim(), (lo, hi))
    for x in (lo, anchor, hi):
        points = [a.transData.transform((x, 0))[0] for a in all_axes]
        assert np.ptp(points) < 1e-6
    print(
        trait,
        len(raw),
        "raw footprints",
        len(all_axes),
        "aligned axes",
        focal,
        length,
        "bp",
        top,
    )


def hk1_detail(fig, spec):
    """Resolve both RC credible-set members against all raw calls in 300 bp."""
    from palette import ERYTH_BG

    _, rows = load_locus("RC")
    ax = fig.add_subplot(spec)
    lo, hi = 69315520, 69315820
    ax.set(xlim=(lo + 0.5, hi + 0.5), ylim=(0, 1))
    ax.set_title(
        "b   HK1 promoter  ·  300 bp", loc="left", fontweight="bold", fontsize=8, pad=6
    )
    ax.set_yticks([])
    ax.axhspan(0.43, 0.61, color=ERYTH_BG, lw=0)
    ax.axhspan(0.055, 0.235, color="#F1F3F6", lw=0)
    raw = [(a, b) for a, b, _ in intervals("RC", "foodie") if a < hi and b > lo]
    with (
        DATA.parent
        / "k562_dnasefp_matched_foodie_20261223/DNaseFP_matched_FOODIE.FP10.bed3"
    ).open() as fh:
        dnase = [
            (int(a), int(b))
            for chrom, a, b in csv.reader(fh, delimiter="	")
            if chrom == "chr10" and int(a) < hi and int(b) > lo
        ]
    for base, spans, label, colour in [
        (0.52, raw, "FOODIE", BLUE),
        (0.145, dnase, "DNase FP", MID_GREY),
    ]:
        ax.text(lo + 5, base, label, ha="left", va="center", fontsize=7, weight="bold")
        for a, b in spans:
            ax.add_patch(
                Rectangle((a + 0.5, base - 0.06), b - a, 0.12, fc=colour, lw=0)
            )
            if spans is raw:
                ax.text(
                    (a + b + 1) / 2,
                    0.415,
                    f"{b - a} bp",
                    ha="center",
                    va="top",
                    fontsize=7,
                )
        assert {
            r["rsid"]
            for r in rows
            if r["rsid"] in ("rs187500777", "rs182898363")
            and any(a < int(r["position"]) <= b for a, b in spans)
        } == {"rs187500777"}
    for rs, mark, color in [("rs182898363", "s", CORAL), ("rs187500777", "D", BLUE)]:
        (x,) = [int(r["position"]) for r in rows if r["rsid"] == rs]
        for bottom, top in [(0.44, 0.735), (0.045, 0.23)]:
            ax.plot([x, x], [bottom, top], color=DARK_GREY, ls=":", lw=0.7)
        ax.plot([x], [0.735], marker=mark, mfc=color, mec=BLACK, mew=0.45, ms=4.8)
        ax.text(x, 0.81, rs, ha="center", va="bottom", fontsize=7.2)
    ax.spines[["left", "top", "right"]].set_visible(False)
    ax.spines["bottom"].set_linewidth(0.55)
    ticks = range(69315550, 69315801, 100)
    ax.set_xticks(ticks, [f"{x:,}" for x in ticks], fontsize=7)
    ax.tick_params(length=2.5, width=0.5, pad=2)


def locus_panel(fig, spec, letter, trait):
    """Use point offsets for typography. All dots retain their exact genomic positions."""
    meta, rows = load_locus(trait)
    w, h = fig.get_size_inches() * 72
    box = spec.get_position(fig)
    x0 = box.x0 * w
    x1 = box.x1 * w
    top = box.y1 * h
    # Footprints, ChIP, optional arcs, transcript rows and the common ruler.
    bot = box.y0 * h + track_depth(trait) + 4
    width = x1 - x0

    def label(x, y, s, **kw):
        fig.text(
            x / w,
            y / h,
            s,
            va="center",
            color=BLACK,
            fontsize=kw.pop("fontsize", 7),
            **kw,
        )

    def marker(x, y, shape, col):
        from matplotlib.lines import Line2D

        fig.add_artist(
            Line2D(
                [x / w],
                [y / h],
                transform=fig.transFigure,
                lw=0,
                marker=shape,
                markerfacecolor=col,
                markeredgecolor=BLACK,
                markeredgewidth=0.45,
                markersize=4.4,
            )
        )

    label(x0 - 43, top + 9, letter, fontsize=9, weight="bold")
    label(
        x0 - 32,
        top + 9,
        trait + " fine-mapping  ·  " + SETTINGS[trait][3],
        fontsize=8,
        weight="bold",
    )
    label(x1 - 55, top + 9, "LD $r^2$", ha="right")
    label(x1 - 49, top + 9, "0", ha="center")
    label(x1 - 2, top + 9, "1", ha="center")
    for j in range(48):
        fig.add_artist(
            Rectangle(
                ((x1 - 44 + j * 37 / 48) / w, (top + 7) / h),
                37 / 48 / w,
                4 / h,
                facecolor=LD(j / 47),
                lw=0,
                transform=fig.transFigure,
            )
        )
    names = [meta["anchor"]] + ([PARTNERS[trait]] if trait in PARTNERS else [])
    symbols = [("D", BLUE), ("s", CORAL)]
    for i, name in enumerate(names):
        off = x0 + 2 + 58 * i
        marker(off, top - 5, *symbols[i])
        label(off + 6, top - 5, name)
    label(x1, top - 5, f"{len(rows)} variants", ha="right")
    gs_top = top - 14
    pad = 5.3
    area = gs_top - bot - 2 * pad
    heights = [area * 0.48, area * 0.26, area * 0.26]
    axes = []
    for height in heights:
        gs_top -= height
        axes.append(
            fig.add_axes(
                [x0 / w, gs_top / h, width / w, height / h],
                sharex=axes[0] if axes else None,
            )
        )
        gs_top -= pad

    def column(k):
        return np.array([float(r[k]) for r in rows])

    chrom = rows[0]["chromosome"]
    pos = column("position")
    ids = [r["rsid"] for r in rows]
    sel = [ids.index(name) for name in names]
    center = meta["center"]
    ld = column("signed_r") ** 2
    order = np.argsort(ld)
    for i, ax in enumerate(axes):
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color(DARK_GREY)
        ax.spines[["left", "bottom"]].set_linewidth(0.5)
        ax.set_xlim(center - 50000, center + 50000)
        ax.tick_params(length=2.1, width=0.5, pad=2, labelsize=7)
        ax.axvline(
            pos[sel[0]], color=MID_GREY, linestyle=(0, (2, 2)), lw=0.55, zorder=1
        )
        if i == 0:
            y = -np.log10(column("p"))
            ax.set_ylim(-YMAX[trait] * 0.032, YMAX[trait])
            ax.set_yticks(
                [0, 100, 200] if trait == "RC" else [0, YMAX[trait] / 2, YMAX[trait]]
            )
            ax.set_ylabel(r"$-\log_{10}P$", fontsize=7.2, labelpad=1)
            assert max(y) < YMAX[trait]
            ax.scatter(
                pos[order],
                y[order],
                s=6.5,
                c=LD(ld[order]),
                edgecolors="#52647B",
                linewidths=0.21,
                zorder=2,
            )
            if len(sel) == 2:
                # The two labels would coincide at print size. Show LD on a leader.
                ay = (0.735, 0.74) if trait == "IRF" else (0.185, 0.35)
                ax.annotate(
                    "Pair $r^2$ = " + f"{ld[sel[1]]:.3f}",
                    xy=(pos[sel[0]], y[sel[0]]),
                    xytext=ay,
                    textcoords="axes fraction",
                    ha="center",
                    va="center",
                    fontsize=7,
                    arrowprops={
                        "arrowstyle": "-",
                        "lw": 0.45,
                        "color": DARK_GREY,
                        "shrinkB": 5,
                    },
                )
            if trait == "RC":
                lead = np.argmax(y)
                ax.annotate(
                    ids[lead],
                    xy=(pos[lead], y[lead]),
                    xytext=(0.35, 0.83),
                    textcoords="axes fraction",
                    ha="right",
                    va="center",
                    fontsize=7,
                    arrowprops={
                        "arrowstyle": "-",
                        "color": BLACK,
                        "lw": 0.5,
                        "shrinkB": 2,
                    },
                )
        else:
            method = ["", "FINEMAP", "SuSiE"][i]
            col = method.lower()
            y = column(col + "_pip")
            ax.set_ylim(-0.07, 1.13)
            ax.set_yticks([0, 1])
            ax.set_ylabel("PIP", fontsize=7, labelpad=2)
            ax.scatter(pos, y, s=3.0, c="#A5AFBE", lw=0, zorder=2)
            other = np.array(
                [j for j in range(len(y)) if j not in sel and y[j] >= 0.01], dtype=int
            )
            ax.vlines(pos[other], 0, y[other], lw=0.65, color=DARK_GREY, zorder=2)
            ax.scatter(pos[other], y[other], s=8, c=DARK_GREY, lw=0, zorder=3)
            ax.text(
                0.072,
                0.76,
                method,
                va="center",
                ha="left",
                fontsize=7,
                transform=ax.transAxes,
            )
            ax.text(
                0.072,
                0.41,
                "CS size = " + str(meta[col + "_n"]),
                va="center",
                ha="left",
                color=DARK_GREY,
                fontsize=7,
                transform=ax.transAxes,
            )
            for j, idx in enumerate(sel):
                ax.vlines(pos[idx], 0, y[idx], lw=0.78, color=symbols[j][1], zorder=3)
                # Resolve the two variants sharing a horizontal coordinate without jitter.
                dy = 0
                left = trait == "RC" and j == 1
                ax.annotate(
                    f"{y[idx]:.3f}",
                    (pos[idx], y[idx]),
                    xytext=(-6 if left else 6, dy),
                    textcoords="offset points",
                    ha="right" if left else "left",
                    va="center",
                    fontsize=7,
                    color=BLACK,
                    zorder=7,
                )
        for j in reversed(range(len(sel))):
            idx = sel[j]
            shape, col = symbols[j]
            ax.scatter(
                pos[idx],
                y[idx],
                marker=shape,
                s=(47 if j else 14) if i == 0 and len(sel) == 2 else 19,
                facecolor=col,
                edgecolor=BLACK,
                linewidths=0.4,
                zorder=6 - j,
            )
    regional_tracks(fig, trait, axes, int(pos[sel[0]]), "chr" + chrom, bot - 4)
    return axes


def conditional_panel(fig, spec, cases):
    """Label conditional signal weights apart from both marginal PIP tracks."""
    box = spec.get_position(fig)
    w, h = fig.get_size_inches() * 72
    x0 = box.x0 * w + 7
    bottom = box.y0 * h + 2
    width = box.width * w - 22
    ax = fig.add_axes([x0 / w, bottom / h, width / w, 80 / h])
    from matplotlib.patches import Patch

    ax.set_title("Local signal weights", fontsize=7.5, loc="left", weight="bold", pad=6)
    ax.legend(
        handles=[
            Patch(fc=color, ec=DARK_GREY, lw=0.3, label=name)
            for color, name in [
                (BLUE, "rs563995"),
                (CORAL, "rs649540"),
                ("#D8DEE6", "Other CS members"),
            ]
        ],
        loc="lower center",
        bbox_to_anchor=(0.33, 1.20),
        fontsize=7,
        ncol=3,
        handletextpad=0.5,
        handlelength=1.3,
        columnspacing=1.6,
        frameon=False,
    )

    labels = [
        "SuSiE L6",
        "FINEMAP k = 7",
        "FINEMAP k = 8",
        "RSparsePro auto",
        "RSparsePro 0.001",
        "RSparsePro 0.01",
    ]
    for i, r in enumerate(cases):
        v1, v2, total = [
            float(r[k]) for k in ("rs563995", "rs649540", "reported_member_mass")
        ]
        assert total >= v1 + v2 - 1e-8
        left = 0
        for j, (val, c) in enumerate(
            zip([v1, v2, max(0, total - v1 - v2)], [BLUE, CORAL, "#D8DEE6"])
        ):
            ax.barh(i, val, left=left, color=c, height=0.80, edgecolor="white", lw=0.3)
            if val > 0.14:
                ax.text(
                    left + val / 2,
                    i,
                    f"{val:.2f}",
                    fontsize=7,
                    color="white" if j == 0 else BLACK,
                    ha="center",
                    va="center",
                )
            left += val
        ax.text(1.07, i, r["n"], ha="center", va="center", fontsize=7)
    ax.text(1.07, -1.02, "CS", fontsize=7, ha="center", va="center", weight="bold")
    ax.set(xlim=(0, 1), ylim=(5.6, -0.6))
    ax.set_yticks(range(6), labels, fontsize=7)
    ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"], fontsize=7)
    ax.tick_params(axis="y", length=0, pad=3)
    ax.tick_params(axis="x", length=2, pad=2)
    ax.spines[["top", "right", "left"]].set_visible(False)


def review_sheet():
    """Standalone comparison for manuscript review. This is not an additional panel."""
    import matplotlib.pyplot as plt

    from pygt_embed import NATURE_2COL_IN, apply_nature_rcparams

    apply_nature_rcparams()
    base = Path(__file__).resolve().parent
    table = next(
        (base.parents[1] / "supplementary_tables").glob(
            "Supplementary_Table_S2_K562*.tsv"
        )
    )

    def read(path):
        with path.open() as f:
            return list(csv.DictReader(f, delimiter="\t"))

    s2 = {(r["trait"], r["rsid"]): r for r in read(table)}
    irf = {
        r["branch"]: r
        for r in read(
            DATA.parent / "rs563995_irf_rsparsepro_20261125/local_signal_summary.tsv"
        )
        if r["method"] == "RSparsePro"
    }
    fig = plt.figure(figsize=(NATURE_2COL_IN, 11.6))
    gs = fig.add_gridspec(
        2, 2, left=0.109, right=0.972, top=0.892, bottom=0.27, wspace=0.38, hspace=0.25
    )
    fig.text(
        0.039,
        0.968,
        "Fine-mapping at four erythroid trait loci",
        fontsize=12,
        weight="bold",
    )
    fig.text(
        0.039,
        0.946,
        "GRCh38   •   100-kb windows   •   LD in 24,986 UK Biobank participants of European ancestry",
        fontsize=7.5,
    )
    fig.text(
        0.039,
        0.929,
        "FOODIE ticks mark raw K562 footprint centres. Blue diamonds identify the focal variant and its footprint.",
        fontsize=7.5,
    )
    records = []
    for letter, trait, box in zip("abcd", ["IRF", "RC", "MCV", "MRV"], gs):
        locus_panel(fig, box, letter, trait)
        meta, rows = load_locus(trait)
        for name in (
            [meta["anchor"], "rs649540"] if trait == "IRF" else [meta["anchor"]]
        ):
            (row,) = [r for r in rows if r["rsid"] == name]
            if trait == "IRF":
                scores = [
                    irf[k][name + "_variant_score"]
                    for k in ("adaptive", "vare_0.001", "vare_0.01")
                ]
            else:
                t = s2[(trait, name)]
                assert t["locus_id"] == meta["region"]
                scores = [t[k] for k in ("eff_score", "f001_score", "f01_score")]
            records.append(
                [trait, name]
                + [
                    f"{float(v):.3f}"
                    for v in [row["finemap_pip"], row["susie_pip"], *scores]
                ]
            )
    ax = fig.add_axes([0.039, 0.078, 0.922, 0.148])
    ax.set(xlim=(0, 1), ylim=(0, 8))
    ax.axis("off")
    ax.text(
        0,
        7.58,
        "e   Variant support across methods",
        fontsize=8.5,
        weight="bold",
        va="center",
    )
    xs = [0.018, 0.12, 0.38, 0.51, 0.658, 0.80, 0.935]
    for xx, xx2, title in [
        (0.314, 0.574, "Marginal PIP"),
        (0.60, 0.995, "RSparsePro score"),
    ]:
        ax.text(
            (xx + xx2) / 2,
            6.4,
            title,
            ha="center",
            va="center",
            fontsize=7.5,
            weight="bold",
        )
        ax.hlines(5.97, xx, xx2, lw=0.6, color=STEEL)
    for i, row in enumerate(
        [
            [
                "Trait",
                "Variant",
                "FINEMAP",
                "SuSiE",
                "Adaptive",
                "Fixed 0.001",
                "Fixed 0.01",
            ]
        ]
        + records
    ):
        if i % 2:
            ax.axhspan(5 - i, 6 - i, color="#EFF5FB", lw=0)
        for j, (x, name) in enumerate(zip(xs, row)):
            ax.text(
                x,
                5.48 - i,
                name,
                ha="left" if j < 2 else "center",
                va="center",
                fontsize=7.5,
                weight="bold" if not i else "normal",
            )
    ax.hlines([0, 5], 0, 1, color=MID_GREY, lw=0.55)
    fig.text(
        0.039,
        0.063,
        "CS size counts all variants in the target 95% credible set, including those outside the window. FINEMAP sets use the modal model size.",
        fontsize=7,
    )
    fig.text(
        0.039,
        0.045,
        "Fixed columns give the RSparsePro mismatch parameter. The adaptive MRV fit used K = 1 after K = 10 failed to converge.",
        fontsize=7,
    )
    fig.text(
        0.039,
        0.027,
        "IRF uses the chromosome 19 IRF fit for both variants. The MCHC record for rs563995 is excluded from this comparison.",
        fontsize=7,
    )
    fig.savefig(base / "Fine_mapping_overview.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    review_sheet()
