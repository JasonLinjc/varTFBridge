#!/usr/bin/env python3
"""Nature Portfolio-compliant (natrev-artworkguide.pdf) shared styling, pyGenomeTracks
embedding, and IGV + 0-2 bit PWM sequence-logo renderer.

Key Nature Artwork Standards enforced:
- Physical two-column width: 183 mm (7.205 in), 300 dpi raster + vector PDF (fonttype 42).
- Typography: Helvetica / Arial sans-serif; bold lowercase panel labels (9 pt);
  bold concise headings (8 pt); regular 7-8 pt body/axis text (strict >=7 pt floor).
- Primarily black type (#111111) rather than coloured text; italic gene symbols & math variables.
- Evo 2-inspired palette (strictly avoiding red/green pairs across plots and DNA bases).

Run with: python
"""
from __future__ import annotations

import logging
import math
import re
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import mpl_toolkits.axisartist as axisartist
from matplotlib.font_manager import FontProperties
from matplotlib.patches import ConnectionPatch, PathPatch, Rectangle
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D
import pysam
from pygenometracks.tracksClass import PlotTracks

from palette import (
    BLACK, BLUE, DARK_GREY, DNA_INK, DNA_SOFT, DNA_SOLID, HAIRLINE, MID_GREY,
    PANEL_BG, STEEL,
)

logging.getLogger("pygenometracks").setLevel(logging.WARNING)
logging.getLogger("tracksClass").setLevel(logging.WARNING)

# Nature physical widths (inches)
NATURE_2COL_IN = 183.0 / 25.4   # 7.205 in (183 mm full page width)
NATURE_15COL_IN = 136.0 / 25.4  # 5.354 in (136 mm 1.5-column width)

ROOT = Path(__file__).resolve().parents[4]
HG38_FA = ROOT / "data/reference/hg38.fa"
JASPAR2026_MEME = ROOT / "data/JASPAR_MEME/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt"

_FASTA: pysam.FastaFile | None = None
_MEME_DB: dict[str, tuple[str, list[list[float]]]] | None = None
_GLYPH_CACHE: dict[str, tuple[TextPath, matplotlib.transforms.Bbox]] = {}


def apply_nature_rcparams():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 7.5,
        "axes.titlesize": 8.0,
        "axes.labelsize": 7.5,
        "xtick.labelsize": 7.0,
        "ytick.labelsize": 7.0,
        "legend.fontsize": 7.2,
        "text.color": BLACK,
        "axes.labelcolor": BLACK,
        "xtick.color": BLACK,
        "ytick.color": BLACK,
        "axes.edgecolor": DARK_GREY,
        "axes.linewidth": 0.65,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def save_nature_fig(fig: matplotlib.figure.Figure, out_dir: Path, stem: str):
    """Export true vector PDF and 300-dpi final-size raster PNG per Nature artwork guide."""
    # Centre the ink without changing the physical size of the page or type.
    fig.canvas.draw()
    ink = fig.get_tightbbox(fig.canvas.get_renderer())
    w, h = fig.get_size_inches()
    if ink.width > w or ink.height > h:
        raise ValueError(f"{stem}: ink {ink.width:.3f} x {ink.height:.3f} exceeds {w:.3f} x {h:.3f} in")
    page = matplotlib.transforms.Bbox.from_bounds(
        (ink.x0 + ink.x1 - w) / 2, (ink.y0 + ink.y1 - h) / 2, w, h
    )
    fig.savefig(out_dir / f"{stem}.pdf", bbox_inches=page)
    fig.savefig(out_dir / f"{stem}.png", dpi=300, bbox_inches=page)
    plt.close(fig)
    print(f"Saved {stem}.{{pdf,png}} (300 dpi)")


def nature_panel_heading(ax: matplotlib.axes.Axes, letter: str, heading: str = "", pad: float = 6.5, x_letter: float = -0.10):
    """Nature house style: 9 pt bold lowercase letter + 8 pt bold black subheading."""
    if heading:
        ax.set_title(f"{letter}  {heading}", loc="left", fontsize=8.0, fontweight="bold", color=BLACK, pad=pad)
    else:
        ax.text(x_letter, 1.04, letter, transform=ax.transAxes, fontsize=9.0, fontweight="bold", color=BLACK, va="bottom", ha="left")


def style_nature_axis(ax: matplotlib.axes.Axes, grid_axis: str | None = None):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(DARK_GREY)
    ax.spines["bottom"].set_color(DARK_GREY)
    ax.spines["left"].set_linewidth(0.65)
    ax.spines["bottom"].set_linewidth(0.65)
    ax.tick_params(axis="both", colors=BLACK, width=0.6, length=2.8, labelsize=7.0)
    if grid_axis in ("x", "y", "both"):
        ax.grid(axis=grid_axis, color=HAIRLINE, lw=0.45, zorder=0)
        ax.set_axisbelow(True)


def get_fasta() -> pysam.FastaFile:
    global _FASTA
    if _FASTA is None:
        _FASTA = pysam.FastaFile(str(HG38_FA))
    return _FASTA


def get_jaspar2026() -> dict[str, tuple[str, list[list[float]]]]:
    global _MEME_DB
    if _MEME_DB is None:
        motifs: dict[str, tuple[str, list[list[float]]]] = {}
        cur_id, cur_name, rows, expect = None, "", [], 0
        for line in JASPAR2026_MEME.read_text().splitlines():
            if line.startswith("MOTIF "):
                if cur_id and rows:
                    motifs[cur_id] = (cur_name, rows)
                parts = line.split()
                cur_id = parts[1]
                cur_name = parts[2] if len(parts) > 2 else cur_id
                rows, expect = [], 0
            elif line.startswith("letter-probability matrix:"):
                m = re.search(r"w=\s*(\d+)", line)
                expect = int(m.group(1)) if m else 999
            elif cur_id and expect > 0 and len(rows) < expect:
                vals = line.strip().split()
                if len(vals) == 4:
                    try:
                        rows.append([float(x) for x in vals])
                    except ValueError:
                        pass
        if cur_id and rows:
            motifs[cur_id] = (cur_name, rows)
        _MEME_DB = motifs
    return _MEME_DB


def _get_glyph(letter: str) -> tuple[TextPath, matplotlib.transforms.Bbox]:
    if letter not in _GLYPH_CACHE:
        fp = FontProperties(family="sans-serif", weight="bold")
        tp = TextPath((0.0, 0.0), letter, size=10.0, prop=fp)
        _GLYPH_CACHE[letter] = (tp, tp.get_extents())
    return _GLYPH_CACHE[letter]


def draw_pwm_logo_band(
    ax: matplotlib.axes.Axes,
    motif_id: str,
    start0: int,
    end0: int,
    strand: str,
    y_bot: float,
    band_h: float,
):
    """Render a 0-2 bit Shannon information-content vector PWM logo in Nature DNA colours."""
    db = get_jaspar2026()
    _, raw_mat = db[motif_id]
    assert len(raw_mat) == (end0 - start0), f"{motif_id} width {len(raw_mat)} != interval {end0 - start0}"
    mat = raw_mat if strand == "+" else [[r[3], r[2], r[1], r[0]] for r in reversed(raw_mat)]

    x0 = start0 + 0.5
    x1 = end0 + 0.5
    # Keep the axis clear of the first base at every genomic zoom. Offsets
    # are in typographic points, while the motif stays in genomic coordinates.
    def offset(x, y=0.0):
        return matplotlib.transforms.offset_copy(
            ax.transData, fig=ax.figure, x=x, y=y, units="points"
        )

    height_per_bit = band_h / 2.0
    ax.add_patch(Rectangle(
        (x0, y_bot), x1 - x0, band_h, facecolor=PANEL_BG,
        edgecolor="none", zorder=2,
    ))
    ax.plot([x0, x1], [y_bot, y_bot], color=DARK_GREY, lw=0.45,
            solid_capstyle="butt", zorder=3)
    ax.plot([x0, x1], [y_bot + height_per_bit] * 2, color="#CED8E2",
            lw=0.4, ls=(0, (2, 1.5)), zorder=3)
    axis_transform = offset(-1.5)
    ax.plot([x0, x0], [y_bot, y_bot + band_h], color=DARK_GREY, lw=0.55,
            transform=axis_transform, solid_capstyle="butt", zorder=4)
    for bit in (0, 1, 2):
        y = y_bot + bit * height_per_bit
        ax.plot(x0, y, marker=matplotlib.markers.TICKLEFT, markersize=2.1,
                markeredgewidth=0.55, color=DARK_GREY, transform=axis_transform,
                zorder=4)
        ax.text(x0, y, str(bit), transform=offset(-5.0, -0.6), ha="right",
                va="center", fontsize=7.0, color=BLACK, zorder=5)
    ax.text(x0, y_bot + height_per_bit, "bits", transform=offset(-14.0),
            rotation=90, ha="center", va="center", fontsize=7.0,
            color=BLACK, zorder=5)

    alphabet = ("A", "C", "G", "T")
    col_w = 0.86

    for j, probs in enumerate(mat):
        pos1 = start0 + j + 1
        s = sum(probs) or 1.0
        ps = [max(p / s, 1e-9) for p in probs]
        entropy = -sum(p * math.log2(p) for p in ps)
        ic_bits = max(0.0, 2.0 - entropy)
        col_heights = sorted((ps[i] * ic_bits, alphabet[i]) for i in range(4))

        y_cursor = y_bot
        for h_bits, base in col_heights:
            dy = h_bits * height_per_bit
            tp, bb = _get_glyph(base)
            # Tiny letters still count towards the total stack height.
            if bb.width > 0 and bb.height > 0 and dy > 0.002:
                tx = (
                    Affine2D()
                    .translate(-bb.x0, -bb.y0)
                    .scale(col_w / bb.width, dy / bb.height)
                    .translate(pos1 - col_w * 0.5, y_cursor)
                )
                ax.add_patch(PathPatch(tx.transform_path(tp), facecolor=DNA_SOLID[base], edgecolor="none", lw=0.0, zorder=4))
            y_cursor += dy


def draw_contact_arcs(ax, track, chrom, *, label_pet=False):
    """Draw the curated intrachromosomal contacts in the current genomic window.

    End bars show BEDPE intervals. The apex order depends only on the
    within-track rank of midpoint distance. No score is mapped to stroke.
    """
    from matplotlib.path import Path as MplPath

    colour = track.properties["color"]
    contacts = []
    for line in Path(track.properties["file"]).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        left, a, b, right, c, d, count = line.split()
        a, b, c, d = map(int, (a, b, c, d))
        x, y = (a + b) / 2, (c + d) / 2
        lo, hi = ax.get_xlim()
        if not (left == chrom == right and lo <= a < b <= c < d <= hi):
            raise ValueError(f"Unexpected contact in {track.properties['file']}: {line}")
        contacts.append((y - x, x, y, a, b, c, d, float(count)))
    if not contacts:
        raise ValueError(f"No contacts for {chrom}")

    ax.set_ylim(0, 1)
    crowded = len(contacts) > 2
    base = 0.115 if crowded else 0.18
    stroke = 0.62 if crowded else 0.85
    heights = sorted({item[0] for item in contacts})
    for span, x, y, a, b, c, d, count in sorted(contacts):
        rank = heights.index(span) / (len(heights) - 1) if len(heights) > 1 else 1
        apex = (0.32 + 0.61 * rank) if crowded else (0.57 + 0.30 * rank)
        # For a symmetric cubic, the midpoint lies 3/4 of the way to the controls.
        control = base + (apex - base) * 4 / 3
        inset = span * (0.045 if crowded else 0.12)
        curve = MplPath(
            [(x, base), (x + inset, control), (y - inset, control), (y, base)],
            [MplPath.MOVETO] + [MplPath.CURVE4] * 3,
        )
        for width, ink in [(stroke + 0.7, "white"), (stroke, colour)]:
            ax.add_patch(PathPatch(curve, fc="none", ec=ink, lw=width, zorder=3))
        for start, end in ((a, b), (c, d)):
            ax.plot([start, end], [base, base], color=colour, lw=1.5,
                    solid_capstyle="butt", zorder=4)
        if label_pet:
            # Centre a label under a wide arch. Keep it outside a narrow one.
            pixels = ax.transData.transform([(x, 0), (y, 0)])[:, 0]
            inside = (pixels[1] - pixels[0]) * 72 / ax.figure.dpi > 48
            ax.annotate(f"{count:g} PETs", ((x + y) / 2, 0.33) if inside else (d, 0.46),
                        xytext=(0 if inside else 4, 0), textcoords="offset points",
                        ha="center" if inside else "left", va="center",
                        color=BLACK, fontsize=7)
    print(chrom, track.properties["title"], len(contacts), "contacts",
          [int(t[-1]) for t in contacts])


def embed_pygenometracks(
    fig: matplotlib.figure.Figure,
    subspec: matplotlib.gridspec.SubplotSpec,
    ini_path: Path,
    chrom: str,
    start: int,
    end: int,
    track_label_width: float = 0.23,
    panel_letter: str | None = None,
    panel_title: str | None = None,
    header_ratio: float = 0.17,
    label_fontsize: float = 7.0,
):
    """Embed pyGenomeTracks tracks natively inside `subspec` with Nature 7-8 pt black typography."""
    saved_fs = plt.rcParams.get("font.size", 7.5)
    trp = PlotTracks(
        str(ini_path),
        fig_width=12.0,
        fontsize=7.0,
        dpi=300,
        track_label_width=track_label_width,
        plot_regions=[(chrom, start, end)],
    )
    plt.rcParams["font.size"] = saved_fs

    if panel_letter is not None or panel_title is not None:
        outer = subspec.subgridspec(2, 1, height_ratios=[header_ratio, 1.0], hspace=0.06)
        h_ax = fig.add_subplot(outer[0, 0])
        h_ax.axis("off")
        ttl = f"{panel_letter}  {panel_title}" if panel_letter else (panel_title or "")
        if panel_letter in ("b", "d", "e") and not ini_path.name.startswith("fig1_"):
            # Align the title baseline with the neighbouring association panel.
            pos = subspec.get_position(fig)
            fig.text(pos.x0, pos.y1 + 9/(fig.get_figheight()*72), ttl, ha="left", va="center",
                     fontsize=8, fontweight="bold", color=BLACK)
        else:
            h_ax.text(0.0, 0.30, ttl, ha="left", va="center", fontsize=8.0, fontweight="bold", color=BLACK)
        body_spec = outer[1, 0]
    else:
        body_spec = subspec

    track_height = trp.get_tracks_height(start_region=start, end_region=end)
    w_ratios = (0.005, 1.0 - track_label_width, track_label_width)
    grids = body_spec.subgridspec(
        len(track_height),
        3,
        height_ratios=track_height,
        width_ratios=w_ratios,
        wspace=0.02,
        hspace=0.11,
    )

    axis_list = []
    skipped_tracks = 0
    plot_axis = None
    y_axis = None
    label_axis = None

    for idx, track in enumerate(trp.track_obj_list):
        if track.properties["overlay_previous"] in ["yes", "share-y"]:
            overlay = True
            skipped_tracks += 1
        else:
            overlay = False

        if track.properties["overlay_previous"] == "share-y":
            ylim = plot_axis.get_ylim()
        else:
            row_idx = idx - skipped_tracks
            plot_axis = axisartist.Subplot(fig, grids[row_idx, 1])
            fig.add_subplot(plot_axis)
            plot_axis.axis[:].set_visible(False)
            plot_axis.patch.set_visible(False)
            if not overlay:
                y_axis = fig.add_subplot(grids[row_idx, 0])
                y_axis.set_axis_off()
                label_axis = fig.add_subplot(grids[row_idx, 2])
                label_axis.set_axis_off()

        plot_axis.set_xlim(start, end)
        is_xaxis = getattr(track, "TRACK_TYPE", None) == "x_axis"
        if is_xaxis:
            plot_axis.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=4))
        if track.TRACK_TYPE == "links":
            draw_contact_arcs(plot_axis, track, chrom)
        else:
            track.plot(plot_axis, chrom, start, end)
        if is_xaxis and plot_axis.texts:
            # Place chromosome label inline at left of genomic ruler ticks so it never touches center ticks or panel title
            t_chr = plot_axis.texts[-1]
            t_chr.set_position((-0.02, 0.48))
            t_chr.set_horizontalalignment("right")
            t_chr.set_verticalalignment("center")
            t_chr.set_color(BLACK)
        track.plot_y_axis(y_axis, plot_axis)

        if not overlay and track.properties.get("title"):
            # Nature rule: primarily black type rather than coloured
            label_axis.text(
                0.04,
                0.50,
                track.properties["title"],
                ha="left",
                va="center",
                fontsize=label_fontsize,
                color=BLACK,
                transform=label_axis.transAxes,
            )

        if track.properties["overlay_previous"] == "share-y":
            plot_axis.set_ylim(ylim)

        if not overlay:
            axis_list.append(plot_axis)

    for current_type in trp.type_obj_list:
        # Start the HS2 guide below the arcs to keep anchor intervals legible.
        first = 2 if ini_path.name == "fig1_hs2_globin.ini" else 1
        current_type.plot(axis_list[first:], fig, chrom, start, end)

    trp.close_files()
    return axis_list


def draw_igv_base_track(
    fig: matplotlib.figure.Figure,
    subspec: matplotlib.gridspec.SubplotSpec,
    chrom: str,
    win_start0: int,
    win_end0: int,
    fp_start0: int,
    fp_end0: int,
    fp_label: str,
    motif_intervals0: list[tuple[int, int]],
    motif_right_label: str,
    pwm_logo_spec: tuple[str, int, int, str, str] | None = None,
    variants: list[tuple[int, str, str, str, str]] | None = None,
    extra_bar0: tuple[int, int, str, str] | None = None,
    tss_marker1: tuple[int, str, str] | None = None,
    track_label_width: float = 0.23,
    parent_gene_ax=None,
    zoom_title: str | None = None,
    base_fontsize: float = 7.0,
):
    """Draw a Nature-styled, IGV nucleotide + 0-2 bit PWM logo zoom track."""
    fa = get_fasta()
    seq = fa.fetch(chrom, win_start0, win_end0).upper()
    variants = variants or []
    var_map = {pos1: (ref_b, alt_b, txt, side) for pos1, ref_b, alt_b, txt, side in variants}
    for pos1, (ref_b, _, txt, _) in var_map.items():
        obs = seq[pos1 - 1 - win_start0]
        assert obs == ref_b, f"hg38 mismatch at {chrom}:{pos1} ({txt}): observed {obs} != expected {ref_b}"

    w_ratios = (0.005, 1.0 - track_label_width, track_label_width)
    gs = subspec.subgridspec(1, 3, width_ratios=w_ratios, wspace=0.02)
    ax = fig.add_subplot(gs[0, 1])
    lbl_ax = fig.add_subplot(gs[0, 2])
    lbl_ax.axis("off")

    x_left = win_start0 + 0.5
    x_right = win_end0 + 0.5
    ax.set_xlim(x_left, x_right)
    ax.set_ylim(0.0, 1.04)
    lbl_ax.set_ylim(ax.get_ylim())

    if zoom_title:
        # Nature house style: bold 8 pt black subheading (never coloured)
        ax.set_title(zoom_title, loc="left", fontsize=7.6, fontweight="bold", color=BLACK, pad=3.5)

    has_alt = len(variants) > 0
    has_logo = pwm_logo_spec is not None
    has_mot_bars = len(motif_intervals0) > 0
    has_extra = extra_bar0 is not None

    if has_logo and has_alt and has_extra:
        y_ref, h_ref = 0.85, 0.14
        y_alt, h_alt = 0.67, 0.14
        y_logo, h_logo = 0.38, 0.25
        y_fp, h_fp = 0.24, 0.082
        y_mot_top, y_mot_bot = 0.165, 0.15
        y_ext, h_ext = 0.04, 0.075
    elif has_logo and has_alt and has_mot_bars:
        y_ref, h_ref = 0.84, 0.15
        y_alt, h_alt = 0.65, 0.15
        y_logo, h_logo = 0.35, 0.277
        y_fp, h_fp = 0.18, 0.087
        y_mot_top, y_mot_bot = 0.12, 0.05
        y_ext, h_ext = 0.0, 0.0
    elif has_logo and not has_alt:
        y_ref, h_ref = 0.80, 0.17
        y_alt, h_alt = 0.0, 0.0
        y_logo, h_logo = 0.36, 0.36
        y_fp, h_fp = 0.14, 0.14
        y_mot_top, y_mot_bot = 0.06, 0.06
        y_ext, h_ext = 0.0, 0.0
    else:
        y_ref, h_ref = 0.78, 0.19
        y_alt, h_alt = (0.52, 0.19) if has_alt else (0.0, 0.0)
        y_logo, h_logo = 0.0, 0.0
        y_fp, h_fp = 0.31 if has_alt else 0.48, 0.13
        y_mot_top, y_mot_bot = 0.22, 0.07
        y_ext, h_ext = (0.05, 0.08) if has_extra else (0.0, 0.0)

    ax.add_patch(Rectangle((x_left, y_ref - 0.008), x_right - x_left, h_ref + 0.016,
                           facecolor=PANEL_BG, edgecolor="#CBD5E1", lw=0.45, zorder=1))

    # 1. REF nucleotide tiles
    for k, base in enumerate(seq):
        pos0 = win_start0 + k
        pos1 = pos0 + 1
        in_fp = (fp_start0 <= pos0 < fp_end0)
        if pos1 in var_map:
            fill = DNA_SOLID.get(base, "#64748B")
            fg = DNA_INK[base]
            ec = BLACK
            lw = 0.85
            alpha = 1.0
        else:
            fill, fg = DNA_SOFT.get(base, DNA_SOFT["N"])
            ec = "#E2E8F0"
            lw = 0.3
            alpha = 1.0 if in_fp else 0.55

        ax.add_patch(Rectangle((pos1 - 0.47, y_ref), 0.94, h_ref,
                               facecolor=fill, edgecolor=ec, lw=lw, alpha=alpha, zorder=3))
        ax.text(pos1, y_ref + h_ref * 0.50, base,
                ha="center", va="center", fontsize=base_fontsize,
                fontfamily="sans-serif", fontweight="bold", color=fg,
                alpha=1.0 if in_fp or (pos1 in var_map) else 0.78, zorder=4)

    lbl_ax.text(0.04, y_ref + h_ref * 0.50, "REF (hg38)", ha="left", va="center",
                fontsize=7.0, color=BLACK, transform=lbl_ax.transData)

    # 2. ALT allele tile(s) & callouts (black type)
    if has_alt:
        for pos1, ref_b, alt_b, callout, side in variants:
            # Keep the genomic guide behind letters, including their open counters.
            ax.plot([pos1, pos1], [0.03, y_ref], color=DARK_GREY, lw=0.65,
                    ls=":", alpha=0.65, zorder=1.5)
            ax.annotate("", xy=(pos1, y_alt + h_alt + 0.004), xytext=(pos1, y_ref - 0.004),
                        arrowprops=dict(arrowstyle="-|>", lw=0.75, color=BLACK, mutation_scale=5.5), zorder=6)
            alt_fill = DNA_SOLID.get(alt_b, "#64748B")
            ax.add_patch(Rectangle((pos1 - 0.47, y_alt), 0.94, h_alt,
                                   facecolor=alt_fill, edgecolor=BLACK, lw=0.85, zorder=6))
            ax.text(pos1, y_alt + h_alt * 0.50, alt_b,
                    ha="center", va="center", fontsize=base_fontsize,
                    fontfamily="sans-serif", fontweight="bold", color=DNA_INK[alt_b], zorder=7)
            if side == "left":
                ax.text(pos1 - 0.85, y_alt + h_alt * 0.50, callout,
                        ha="right", va="center", fontsize=7.0, color=BLACK, zorder=7)
            else:
                ax.text(pos1 + 0.85, y_alt + h_alt * 0.50, callout,
                        ha="left", va="center", fontsize=7.0, color=BLACK, zorder=7)

        lbl_ax.text(0.04, y_alt + h_alt * 0.50, "ALT allele", ha="left", va="center",
                    fontsize=7.0, color=BLACK, transform=lbl_ax.transData)

    if tss_marker1 is not None:
        t_pos1, t_strand, t_lbl = tss_marker1
        d_sign = 1 if t_strand == "+" else -1
        y_base = y_alt + 0.01 if has_alt else y_fp + h_fp + 0.04
        y_tip = y_base + 0.12
        ax.plot([t_pos1 - 0.5, t_pos1 - 0.5], [y_base, y_tip], color=BLACK, lw=0.95, zorder=6)
        ax.annotate("", xy=(t_pos1 - 0.5 + d_sign * 2.1, y_tip), xytext=(t_pos1 - 0.5, y_tip),
                    arrowprops=dict(arrowstyle="-|>", lw=0.9, color=BLACK, mutation_scale=6.0), zorder=6)
        ax.text(t_pos1 - 0.5 - 0.5, y_tip, t_lbl, ha="right", va="center",
                fontsize=7.0, color=BLACK, zorder=7)

    # 3. PWM sequence logo
    if has_logo:
        mid, ls0, le0, lst, llbl = pwm_logo_spec
        draw_pwm_logo_band(ax, mid, ls0, le0, lst, y_logo, h_logo)
        lbl_ax.text(0.04, y_logo + h_logo * 0.50, llbl, ha="left", va="center",
                    fontsize=7.0, color=BLACK, linespacing=1.1, transform=lbl_ax.transData)

    # 4. FOODIE footprint bar
    fp_x0 = fp_start0 + 0.5
    fp_x1 = fp_end0 + 0.5
    ax.add_patch(Rectangle((fp_x0, y_fp), fp_x1 - fp_x0, h_fp,
                           facecolor=BLUE, edgecolor="none", zorder=3))
    lbl_ax.text(0.04, y_fp + h_fp * 0.50, fp_label, ha="left", va="center",
                fontsize=7.0, color=BLACK, transform=lbl_ax.transData)

    # 5. Companion motif span bar(s)
    if has_mot_bars:
        n_m = len(motif_intervals0)
        ys = [y_mot_top - i * ((y_mot_top - y_mot_bot) / max(1, n_m - 1)) for i in range(n_m)] if n_m > 1 else [(y_mot_top + y_mot_bot) * 0.5]
        bar_h = min(0.042, (y_mot_top - y_mot_bot + 0.045) / max(1.2, n_m * 1.25))
        for y_c, (ms0, me0) in zip(ys, motif_intervals0):
            ax.add_patch(Rectangle((ms0 + 0.5, y_c - bar_h * 0.5), me0 - ms0, bar_h,
                                   facecolor=STEEL, alpha=0.88, edgecolor="none", zorder=3))
        if motif_right_label:
            lbl_ax.text(0.04, (y_mot_top + y_mot_bot) * 0.50, motif_right_label, ha="left", va="center",
                        fontsize=7.0, color=BLACK, transform=lbl_ax.transData)

    # 6. Extra interval bar (e.g., CRISPR element)
    if has_extra:
        es0, ee0, ecol, elbl = extra_bar0
        ax.add_patch(Rectangle((es0 + 0.5, y_ext), ee0 - es0, h_ext,
                               facecolor=ecol, edgecolor="none", alpha=0.9, zorder=3))
        lbl_ax.text(0.04, y_ext + h_ext * 0.50, elbl, ha="left", va="center",
                    fontsize=7.0, color=BLACK, transform=lbl_ax.transData)

    # 7. Coordinate axis (units + black 7 pt ticks)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(DARK_GREY)
    ax.spines["bottom"].set_linewidth(0.65)
    ax.set_yticks([])

    first_major = ((win_start0 + 1 + 9) // 10) * 10
    majors = list(range(first_major, win_end0 + 1, 10))
    if len(majors) > 3:
        # Keep at most 3 major 10-bp or 15-bp coordinate labels so 7 pt numbers never crowd at 183 mm width
        step = 15 if (win_end0 - win_start0) >= 34 else 10
        majors = list(range(first_major, win_end0 + 1, step))
    ax.set_xticks(majors, [f"{m:,}" for m in majors], fontsize=7.0, color=BLACK)
    ax.set_xticks([p + 0.5 for p in range(win_start0, win_end0 + 1)], minor=True)
    ax.tick_params(axis="x", which="major", length=2.8, width=0.65, colors=BLACK, pad=2)
    ax.tick_params(axis="x", which="minor", length=1.3, width=0.4, colors="#CBD5E1")

    if parent_gene_ax is not None:
        y_bot_parent = parent_gene_ax.get_ylim()[0]
        fp_mid = 0.5 * (fp_start0 + fp_end0)
        y_cone_landing = 1.0 + (14 if zoom_title else 3) / (ax.get_position().height * fig.get_figheight() * 72)
        for x_parent, x_axes in [(max(parent_gene_ax.get_xlim()[0], fp_mid - 15), 0.0),
                                 (min(parent_gene_ax.get_xlim()[1], fp_mid + 15), 1.0)]:
            con = ConnectionPatch(
                xyA=(x_parent, y_bot_parent),
                xyB=(x_axes, y_cone_landing),
                coordsA=matplotlib.transforms.offset_copy(parent_gene_ax.transData, fig=fig, y=-5, units="points"),
                coordsB=ax.transAxes,
                axesA=parent_gene_ax,
                axesB=ax,
                color=MID_GREY,
                lw=0.55,
                ls="--",
                alpha=0.7,
                zorder=1,
            )
            fig.add_artist(con)

    return ax
