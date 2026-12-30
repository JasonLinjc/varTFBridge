#!/usr/bin/env python3
"""Integrate K562 accessibility effects with AlphaGenome TF ChIP effects.

ChromBPNet and Cherimoya contribute matched K562 ATAC/DNase accessibility
predictions. AlphaGenome contributes only the motif-matched K562 TF ChIP-seq
prediction. Its ATAC, DNase, H3K27ac, and expression predictions remain
annotations and do not create additional AlphaGenome voting opportunities.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


PILOT_VARIANTS = {
    "rs79548834",
    "rs144204502",
    "rs140674337",
    "rs4332427",
    "rs187500777",
}

CLASS_ORDER = {
    "strong_3of3": 0,
    "strong_2of3_q99": 1,
    "reliable_2of3": 2,
    "conflicting_models": 3,
    "single_model_only": 4,
    "no_high_confidence_consensus": 5,
}

ALPHAGENOME_HISTONE_MARKS = [
    "H2AFZ",
    "H3K27ac",
    "H3K27me3",
    "H3K36me3",
    "H3K4me1",
    "H3K4me2",
    "H3K4me3",
    "H3K79me2",
    "H3K9ac",
    "H4K20me1",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chrombpnet", type=Path, required=True)
    parser.add_argument("--cherimoya", type=Path, required=True)
    parser.add_argument("--alphagenome", type=Path, required=True)
    parser.add_argument("--motifs", type=Path, required=True)
    parser.add_argument("--re2g", type=Path, required=True)
    parser.add_argument("--prioritization", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--effect-threshold", type=float, default=0.95)
    parser.add_argument("--strong-threshold", type=float, default=0.99)
    parser.add_argument("--activity-threshold", type=float, default=0.80)
    return parser.parse_args()


def direction(value: float) -> str:
    if value > 0:
        return "gain"
    if value < 0:
        return "loss"
    return "neutral"


def summarize_oracle(group: pd.DataFrame, threshold: float) -> dict:
    rows = []
    for _, row in group.iterrows():
        raw = float(row["alt_vs_ref_log2fc"])
        quantile = float(row["effect_percentile"])
        rows.append(
            {
                "assay": row["assay"],
                "raw": raw,
                "q": quantile,
                "activity": float(row["reference_activity_percentile"]),
                "direction": direction(raw),
            }
        )
    rows.sort(key=lambda value: value["q"], reverse=True)
    high = [row for row in rows if row["q"] >= threshold and abs(row["raw"]) >= 1e-3]
    high_directions = {row["direction"] for row in high if row["direction"] != "neutral"}

    if len(high_directions) > 1:
        vote_direction = "conflict"
        vote_q = max(row["q"] for row in high)
    elif high_directions:
        vote_direction = next(iter(high_directions))
        vote_q = max(row["q"] for row in high if row["direction"] == vote_direction)
    else:
        vote_direction = rows[0]["direction"]
        vote_q = rows[0]["q"]

    result = {
        "vote_direction": vote_direction,
        "vote_q": vote_q,
        "n_high_tracks": len(high),
        "high_confidence": vote_direction in {"gain", "loss"} and vote_q >= threshold,
        "best_assay": rows[0]["assay"],
        "max_reference_activity_q": max(row["activity"] for row in rows),
        "assay_directions_agree": len({row["direction"] for row in rows}) == 1,
    }
    for row in rows:
        assay = row["assay"].lower()
        result[f"{assay}_raw"] = row["raw"]
        result[f"{assay}_q"] = row["q"]
        result[f"{assay}_activity_q"] = row["activity"]
    return result


def summarize_alphagenome_tracks(
    row: pd.Series,
    specifications: list[tuple[str, str, str]],
    threshold: float,
) -> dict:
    """Collapse a prespecified set of AlphaGenome tracks into one family vote."""
    tracks = []
    for name, raw_column, q_column in specifications:
        if pd.isna(row.get(raw_column)) or pd.isna(row.get(q_column)):
            continue
        raw = float(row[raw_column])
        signed_q = float(row[q_column])
        tracks.append(
            {
                "name": name,
                "raw": raw,
                "q": abs(signed_q),
                "direction": direction(raw),
            }
        )

    high = [track for track in tracks if track["q"] >= threshold and abs(track["raw"]) >= 1e-3]
    high_directions = {track["direction"] for track in high if track["direction"] != "neutral"}
    if len(high_directions) > 1:
        vote_direction = "conflict"
        vote_q = max(track["q"] for track in high)
    elif high_directions:
        vote_direction = next(iter(high_directions))
        vote_q = max(track["q"] for track in high if track["direction"] == vote_direction)
    elif tracks:
        best = max(tracks, key=lambda track: track["q"])
        vote_direction = best["direction"]
        vote_q = best["q"]
    else:
        vote_direction = "neutral"
        vote_q = np.nan

    return {
        "vote_direction": vote_direction,
        "vote_q": vote_q,
        "n_high_tracks": len(high),
        "high_confidence": vote_direction in {"gain", "loss"} and vote_q >= threshold,
        "high_tracks": ";".join(track["name"] for track in high),
        "track_conflict": len(high_directions) > 1,
        "available": bool(tracks),
    }


def summarize_alphagenome(row: pd.Series, threshold: float) -> dict:
    """Summarize only the motif-matched AlphaGenome TF ChIP prediction.

    AlphaGenome ATAC/DNase and histone predictions are summarized separately.
    Keeping one TF ChIP track in this vote prevents modality multiplicity from
    inflating the accessibility/TF-binding consensus.
    """
    result = summarize_alphagenome_tracks(
        row,
        [("motif_TF_CHIP", "alphag_motif_tf_raw", "alphag_motif_tf_quantile")],
        threshold,
    )
    result["chip_available"] = result.pop("available")
    return result


def summarize_alphagenome_accessibility(row: pd.Series, threshold: float) -> dict:
    """Create one matched AlphaGenome accessibility vote from ATAC and DNase."""
    return summarize_alphagenome_tracks(
        row,
        [
            ("ATAC", "alphag_ATAC_raw", "alphag_ATAC_quantile"),
            ("DNASE", "alphag_DNASE_raw", "alphag_DNASE_quantile"),
        ],
        threshold,
    )


def summarize_alphagenome_histones(row: pd.Series, threshold: float) -> dict:
    """Summarize high-effect histone marks without treating them as model votes."""
    tracks = []
    for mark in ALPHAGENOME_HISTONE_MARKS:
        raw = pd.to_numeric(row.get(f"alphag_{mark}_raw"), errors="coerce")
        signed_q = pd.to_numeric(row.get(f"alphag_{mark}_quantile"), errors="coerce")
        if pd.isna(raw) or pd.isna(signed_q):
            continue
        tracks.append(
            {
                "mark": mark,
                "raw": float(raw),
                "q": abs(float(signed_q)),
                "direction": direction(float(raw)),
            }
        )

    high = [track for track in tracks if track["q"] >= threshold and abs(track["raw"]) >= 1e-3]
    best = max(tracks, key=lambda track: track["q"]) if tracks else None
    return {
        "n_available_marks": len(tracks),
        "n_high_marks": len(high),
        "high_marks": ";".join(track["mark"] for track in high),
        "max_abs_q": np.nan if best is None else best["q"],
        "best_mark": "" if best is None else best["mark"],
        "best_direction": "neutral" if best is None else best["direction"],
    }


def two_oracle_consensus(chrom: dict, cherry: dict, threshold: float) -> str:
    chrom_high = chrom["high_confidence"]
    cherry_high = cherry["high_confidence"]
    if chrom_high and cherry_high:
        if chrom["vote_direction"] == cherry["vote_direction"]:
            return f"high_confidence_{chrom['vote_direction']}"
        return "high_confidence_discordant"
    if chrom["vote_direction"] == "conflict" or cherry["vote_direction"] == "conflict":
        return "within_oracle_conflict"
    if chrom["vote_direction"] == cherry["vote_direction"]:
        if max(chrom["vote_q"], cherry["vote_q"]) >= threshold:
            return f"single_high_same_direction_{chrom['vote_direction']}"
        return f"weak_same_direction_{chrom['vote_direction']}"
    return "weak_or_single_discordant"


def integrated_consensus(
    model_summaries: list[dict],
    effect_threshold: float,
    strong_threshold: float,
) -> tuple[str, str, int, float]:
    high_votes = [
        summary
        for summary in model_summaries
        if summary["high_confidence"] and summary["vote_direction"] in {"gain", "loss"}
    ]
    directions = {summary["vote_direction"] for summary in high_votes}
    if len(directions) > 1 or any(summary["vote_direction"] == "conflict" for summary in model_summaries):
        return "conflicting_models", "uncertain", len(high_votes), min(
            (summary["vote_q"] for summary in high_votes), default=np.nan
        )
    if not high_votes:
        return "no_high_confidence_consensus", "uncertain", 0, np.nan

    consensus_direction = high_votes[0]["vote_direction"]
    same_direction = [
        summary for summary in high_votes if summary["vote_direction"] == consensus_direction
    ]
    n_models = len(same_direction)
    minimum_q = min(summary["vote_q"] for summary in same_direction)
    if n_models == 3:
        return "strong_3of3", consensus_direction, n_models, minimum_q
    if n_models == 2 and minimum_q >= strong_threshold:
        return "strong_2of3_q99", consensus_direction, n_models, minimum_q
    if n_models == 2 and minimum_q >= effect_threshold:
        return "reliable_2of3", consensus_direction, n_models, minimum_q
    return "single_model_only", consensus_direction, n_models, minimum_q


def best_motif_table(path: Path) -> pd.DataFrame:
    motifs = pd.read_csv(path)
    motifs["priority_score"] = pd.to_numeric(motifs["priority_score"], errors="coerce")
    motifs = motifs.sort_values("priority_score", ascending=False).drop_duplicates("rsID")
    return motifs[
        [
            "rsID",
            "normalized_TF",
            "TF_change",
            "effect_magnitude",
            "K562_ChIP_support",
            "priority_score",
        ]
    ].rename(
        columns={
            "rsID": "variant_id",
            "normalized_TF": "motif_TF",
            "TF_change": "motif_change",
            "effect_magnitude": "motif_effect_magnitude",
            "K562_ChIP_support": "reference_K562_ChIP_support",
            "priority_score": "motif_priority_score",
        }
    )


def best_re2g_table(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path)
    return table[
        ["variant_id", "TargetGene", "ENCODE_rE2G_Extended_Score", "isSelfPromoter"]
    ].rename(
        columns={
            "TargetGene": "rE2G_top_target_gene",
            "ENCODE_rE2G_Extended_Score": "rE2G_score",
            "isSelfPromoter": "rE2G_self_promoter",
        }
    )


def prior_gene_table(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path, sep="\t")
    return table[["variant_id", "primary_gene_hypothesis"]]


def make_plot(table: pd.DataFrame, output_dir: Path) -> None:
    colors = {
        "strong_3of3": "#1b9e77",
        "strong_2of3_q99": "#66a61e",
        "reliable_2of3": "#7570b3",
        "conflicting_models": "#d95f02",
        "single_model_only": "#e6ab02",
        "no_high_confidence_consensus": "#bdbdbd",
    }
    fig, axes = plt.subplots(1, 2, figsize=(14, 6), gridspec_kw={"width_ratios": [1.35, 1]})

    signed_chrom = table["chrombpnet_vote_q"] * table["chrombpnet_vote_direction"].map(
        {"gain": 1, "loss": -1, "conflict": 0, "neutral": 0}
    )
    signed_cherry = table["cherimoya_vote_q"] * table["cherimoya_vote_direction"].map(
        {"gain": 1, "loss": -1, "conflict": 0, "neutral": 0}
    )
    for category, group in table.assign(x=signed_chrom, y=signed_cherry).groupby("consensus_class"):
        axes[0].scatter(
            group["x"],
            group["y"],
            s=18 + 35 * group["max_PIP"],
            alpha=0.72,
            color=colors[category],
            label=f"{category} (n={len(group)})",
            linewidths=0,
        )
    axes[0].axhline(0, color="#777777", linewidth=0.7)
    axes[0].axvline(0, color="#777777", linewidth=0.7)
    axes[0].plot([-1, 1], [-1, 1], linestyle="--", color="#333333", linewidth=0.8)
    axes[0].set_xlim(-1.03, 1.03)
    axes[0].set_ylim(-1.03, 1.03)
    axes[0].set_xlabel("ChromBPNet signed effect percentile")
    axes[0].set_ylabel("Cherimoya signed effect percentile")
    axes[0].set_title("K562 accessibility allele effects")
    label_offsets = {
        "rs4332427": (6, 4),
        "rs187500777": (6, 17),
        "rs140674337": (6, 30),
        "rs79548834": (6, 43),
        "rs144204502": (6, 5),
    }
    for _, row in table[table["variant_id"].isin(PILOT_VARIANTS)].iterrows():
        axes[0].annotate(
            row["variant_id"],
            (signed_chrom.loc[row.name], signed_cherry.loc[row.name]),
            xytext=label_offsets[row["variant_id"]],
            textcoords="offset points",
            fontsize=8,
            arrowprops={"arrowstyle": "-", "color": "#555555", "linewidth": 0.5},
        )
    axes[0].legend(loc="lower right", fontsize=7, frameon=False)

    counts = table["consensus_class"].value_counts().reindex(CLASS_ORDER, fill_value=0)
    axes[1].barh(
        [label.replace("_", " ") for label in counts.index],
        counts.values,
        color=[colors[label] for label in counts.index],
    )
    axes[1].invert_yaxis()
    axes[1].set_xlabel("Variants")
    axes[1].set_title("Accessibility + AlphaGenome TF ChIP consensus")
    for index, value in enumerate(counts.values):
        axes[1].text(value + max(counts.max() * 0.01, 0.5), index, str(value), va="center")

    fig.tight_layout()
    fig.savefig(output_dir / "K562_sequence_oracle_consensus.png", dpi=220, bbox_inches="tight")
    fig.savefig(output_dir / "K562_sequence_oracle_consensus.pdf", bbox_inches="tight")
    plt.close(fig)


def make_alphagenome_multimodal_plot(table: pd.DataFrame, output_dir: Path) -> None:
    """Plot AlphaGenome effect counts and signed pilot-variant predictions."""
    modalities = [
        ("ATAC", "alphag_ATAC_quantile"),
        ("DNase", "alphag_DNASE_quantile"),
        ("TF ChIP", "alphag_motif_tf_quantile"),
        *[(mark, f"alphag_{mark}_quantile") for mark in ALPHAGENOME_HISTONE_MARKS],
    ]
    labels = [label for label, _ in modalities]
    counts = [
        int(pd.to_numeric(table[column], errors="coerce").abs().ge(0.95).sum())
        for _, column in modalities
    ]

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(18, 7),
        gridspec_kw={"width_ratios": [0.85, 1.8]},
    )
    positions = np.arange(len(labels))
    colors = ["#4c78a8", "#4c78a8", "#7b3294"] + ["#e08214"] * len(
        ALPHAGENOME_HISTONE_MARKS
    )
    axes[0].barh(positions, counts, color=colors)
    axes[0].set_yticks(positions, labels)
    axes[0].invert_yaxis()
    axes[0].set_xlabel("Variants with abs(Q) ≥ 0.95")
    axes[0].set_title("AlphaGenome K562 effect predictions")
    for position, value in zip(positions, counts):
        axes[0].text(value + 3, position, str(value), va="center", fontsize=9)

    pilot_order = [
        "rs4332427",
        "rs187500777",
        "rs140674337",
        "rs79548834",
        "rs144204502",
    ]
    pilot = table.set_index("variant_id").reindex(pilot_order)
    matrix = np.column_stack(
        [pd.to_numeric(pilot[column], errors="coerce").to_numpy() for _, column in modalities]
    )
    masked = np.ma.masked_invalid(matrix)
    image = axes[1].imshow(masked, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    axes[1].set_xticks(np.arange(len(labels)), labels, rotation=50, ha="right")
    axes[1].set_yticks(np.arange(len(pilot_order)), pilot_order)
    axes[1].set_title("Signed AlphaGenome quantiles for pilot variants")
    for row_index in range(matrix.shape[0]):
        for column_index in range(matrix.shape[1]):
            value = matrix[row_index, column_index]
            text_value = "NA" if np.isnan(value) else f"{value:.2f}"
            text_color = "white" if np.isfinite(value) and abs(value) >= 0.65 else "black"
            axes[1].text(
                column_index,
                row_index,
                text_value,
                ha="center",
                va="center",
                fontsize=7,
                color=text_color,
            )
    colorbar = fig.colorbar(image, ax=axes[1], fraction=0.025, pad=0.03)
    colorbar.set_label("Signed effect quantile (loss ← 0 → gain)")

    fig.tight_layout()
    fig.savefig(
        output_dir / "K562_alphagenome_multimodal_predictions.png",
        dpi=220,
        bbox_inches="tight",
    )
    fig.savefig(
        output_dir / "K562_alphagenome_multimodal_predictions.pdf",
        bbox_inches="tight",
    )
    plt.close(fig)


def markdown_table(table: pd.DataFrame, columns: list[str]) -> str:
    selected = table[columns].copy()
    for column in selected.select_dtypes(include="number").columns:
        selected[column] = selected[column].map(lambda value: "" if pd.isna(value) else f"{value:.3f}")
    header = "| " + " | ".join(columns) + " |"
    separator = "| " + " | ".join("---" for _ in columns) + " |"
    rows = [
        "| " + " | ".join(str(value) if not pd.isna(value) else "" for value in row) + " |"
        for row in selected.itertuples(index=False, name=None)
    ]
    return "\n".join([header, separator, *rows])


def write_report(table: pd.DataFrame, output_dir: Path, args: argparse.Namespace) -> None:
    counts = table["consensus_class"].value_counts()
    two_counts = table["two_oracle_consensus"].value_counts()
    high_activity = table["reference_activity_supported"].sum()
    reliable = table[table["consensus_class"].isin({"strong_3of3", "strong_2of3_q99", "reliable_2of3"})]
    signed_map = {"gain": 1, "loss": -1, "conflict": 0, "neutral": 0}
    signed_chrom = table["chrombpnet_vote_q"] * table["chrombpnet_vote_direction"].map(signed_map)
    signed_cherry = table["cherimoya_vote_q"] * table["cherimoya_vote_direction"].map(signed_map)
    signed_spearman = signed_chrom.rank().corr(signed_cherry.rank())
    direction_agreement = (
        table["chrombpnet_vote_direction"] == table["cherimoya_vote_direction"]
    ) & table["chrombpnet_vote_direction"].isin({"gain", "loss"})
    reliable_directions = reliable["consensus_direction"].value_counts()
    motif_total = int(table["motif_TF"].notna().sum())
    motif_reliable = int(reliable["motif_TF"].notna().sum())
    chip_available = int(table["alphagenome_chip_available"].sum())
    chip_high = int(table["alphagenome_high_confidence"].sum())
    alpha_accessibility_high = int(
        table["alphagenome_accessibility_high_confidence"].sum()
    )
    h3k27ac_high = int(table["alphagenome_h3k27ac_high_confidence"].sum())
    any_histone_high = int(table["alphagenome_histone_n_high_marks"].gt(0).sum())
    alpha_multilayer_concordant = int(
        table["alphagenome_multilayer_concordant"].sum()
    )
    top = reliable.head(20)
    pilots = table[table["variant_id"].isin(PILOT_VARIANTS)].copy()
    pilots["position"] = pilots["chromosome"] + ":" + pilots["position_1based"].astype(str)

    lines = [
        "# K562 accessibility–TF-binding consensus",
        "",
        "## Result",
        "",
        f"All {len(table):,} fine-mapped variants in new K562 FOODIE footprints (all max PIP ≥ 0.1) were scored with matched K562 DNase and ATAC accessibility models. "
        f"ChromBPNet and Cherimoya produced {len(table) * 2:,} calibrated assay scores each with no failed variants. "
        f"AlphaGenome supplied motif-matched K562 TF ChIP-seq predictions for {chip_available:,} variants, of which {chip_high:,} reach absolute effect quantile ≥{args.effect_threshold:.2f}. "
        f"{len(reliable):,} variants meet the prespecified ≥2-of-3 evidence-source consensus rule, and {high_activity:,} variants have ≥{args.activity_threshold:.2f} reference activity in at least one accessibility model.",
        "",
        f"ChromBPNet and Cherimoya give the same directional vote for {int(direction_agreement.sum()):,}/{len(table):,} variants ({direction_agreement.mean():.1%}); their signed effect percentiles have Spearman ρ={signed_spearman:.3f}. Among the {len(reliable):,} reliable calls, {int(reliable_directions.get('loss', 0))} are losses and {int(reliable_directions.get('gain', 0))} are gains. {motif_reliable}/{motif_total} variants with a prioritized altered motif pass the consensus rule.",
        "",
        "Three evidence-source classes:",
        "",
    ]
    for category in CLASS_ORDER:
        lines.append(f"- `{category}`: {int(counts.get(category, 0)):,}")
    lines.extend(
        [
            "",
            "## AlphaGenome multimodal predictions",
            "",
            f"AlphaGenome ATAC/DNase gives a high-confidence accessibility-family prediction for **{alpha_accessibility_high:,} / {len(table):,}** variants. H3K27ac reaches |Q| ≥ {args.effect_threshold:.2f} for **{h3k27ac_high:,}** variants, and at least one of the 10 K562 histone tracks reaches that threshold for **{any_histone_high:,}** variants.",
            "",
            f"Across the three interpretable AlphaGenome families—ATAC/DNase accessibility, motif-matched TF ChIP, and H3K27ac—**{alpha_multilayer_concordant:,}** variants have at least two high-confidence families pointing in the same direction.",
            "",
            "| AlphaGenome modality | Variants with abs(Q) ≥ 0.95 |",
            "|---|---:|",
            f"| ATAC | {int(table['alphag_ATAC_quantile'].abs().ge(args.effect_threshold).sum()):,} |",
            f"| DNase | {int(table['alphag_DNASE_quantile'].abs().ge(args.effect_threshold).sum()):,} |",
            f"| Motif-matched TF ChIP | {chip_high:,} |",
        ]
    )
    for mark in ALPHAGENOME_HISTONE_MARKS:
        values = pd.to_numeric(table[f"alphag_{mark}_quantile"], errors="coerce")
        lines.append(
            f"| {mark} | {int(values.abs().ge(args.effect_threshold).sum()):,} |"
        )
    lines.extend(["", "ChromBPNet–Cherimoya comparison:", ""])
    for category, count in two_counts.items():
        lines.append(f"- `{category}`: {int(count):,}")

    lines.extend(
        [
            "",
            "## Decision rules",
            "",
            f"ChromBPNet and Cherimoya each receive one accessibility vote from their K562 DNase/ATAC tracks. A track is high-confidence at effect percentile ≥{args.effect_threshold:.2f}; opposing high-confidence assays make that model internally conflicting. AlphaGenome receives one distinct TF-binding vote from only the motif-matched K562 TF ChIP-seq prediction. AlphaGenome ChIP quantiles are signed, so their absolute values define magnitude and the raw score defines gain/loss.",
            "",
            f"`reliable_2of3` requires two evidence sources to agree at ≥{args.effect_threshold:.2f} with no high-confidence opposing source. `strong_2of3_q99` requires both supporting sources at ≥{args.strong_threshold:.2f}; `strong_3of3` requires both accessibility models plus AlphaGenome TF ChIP. Experimental ENCODE ChIP peak overlap is retained as reference occupancy, whereas AlphaGenome TF ChIP predicts allele-specific gain/loss. AlphaGenome ATAC/DNase and all 10 histone predictions are reported as separate supporting layers and do not inflate the primary ≥2-of-3 vote.",
            "",
            "Raw ChromBPNet and Cherimoya log2 fold changes are not compared directly because CATv1 is bias-aware while the ChromBPNet model is the recommended bias-corrected `chrombpnet_nobias`. Their within-track effect percentiles are comparable.",
            "",
            "## Pinned model provenance",
            "",
            "- DNase: ChromBPNet file `ENCFF574YLK` (`chrombpnet_nobias`, fold 0) and Cherimoya `DNASE:ENCSR000EOT` (CATv1, fold 0) both represent ENCODE experiment `ENCSR000EOT`.",
            "- ATAC: ChromBPNet file `ENCFF984RAF` (`chrombpnet_nobias`, fold 0) and Cherimoya `ATAC:ENCSR868FGK` (CATv1, fold 0) both represent ENCODE experiment `ENCSR868FGK`.",
            "- CHORUS source checkout: git `cc8aabe` (v0.7.5 code). The shipped schema-v4 nulls use the same accessibility reference set (9,063 DHS + 9,609 random variant positions; 18,672 total) for both model families.",
            "",
            "Coordinates in the source tables are BED-style 0-based starts. Model calls use 1-based positions (`position_1based = start_0based + 1`) after exact GRCh38 reference-allele validation. SNVs and all 28 indels passed; indels were scored from separate allele profiles because elementwise ref/alt arrays have different lengths.",
            "",
            "## Pilot variants",
            "",
            markdown_table(
                pilots,
                [
                    "variant_id",
                    "position",
                    "motif_TF",
                    "gene_hypothesis",
                    "chrombpnet_vote_direction",
                    "chrombpnet_vote_q",
                    "cherimoya_vote_direction",
                    "cherimoya_vote_q",
                    "alphagenome_accessibility_vote_direction",
                    "alphagenome_accessibility_vote_q",
                    "alphag_H3K27ac_quantile",
                    "alphagenome_vote_direction",
                    "alphagenome_vote_q",
                    "consensus_class",
                ],
            ),
            "",
            "## Highest-ranked consensus candidates",
            "",
            markdown_table(
                top,
                [
                    "variant_id",
                    "max_PIP",
                    "top_trait",
                    "motif_TF",
                    "gene_hypothesis",
                    "consensus_direction",
                    "consensus_class",
                    "consensus_min_q",
                    "consensus_rank_score",
                ],
            ),
            "",
            "## Outputs",
            "",
            "- `K562_sequence_oracle_consensus_all.csv`: one integrated row per variant.",
            "- `K562_alphagenome_multimodal_predictions.csv`: AlphaGenome ATAC, DNase, motif-matched TF ChIP, and all 10 K562 histone predictions plus modality summaries.",
            "- `K562_alphagenome_multimodal_predictions.png` and `.pdf`: modality-level high-effect counts and signed predictions for the five pilot variants.",
            "- `K562_sequence_oracle_reliable_links.csv`: variants passing the ≥2-of-3 accessibility/TF-binding rule.",
            "- `K562_sequence_oracle_consensus.png` and `.pdf`: two-oracle agreement and class counts.",
            "- The two accessibility raw-score files retain exact model/track accessions, fold, weight path, weight SHA-256, raw effect, effect percentile, and reference activity percentile. AlphaGenome TF ChIP values retain the matched TF, raw allele effect, and signed effect quantile.",
            "",
        ]
    )
    (output_dir / "report.md").write_text("\n".join(lines))


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    chrombpnet = pd.read_csv(args.chrombpnet)
    cherimoya = pd.read_csv(args.cherimoya)
    alphagenome = pd.read_csv(args.alphagenome)
    expected_rows = len(alphagenome)
    for name, scores in (("ChromBPNet", chrombpnet), ("Cherimoya", cherimoya)):
        if len(scores) != expected_rows * 2:
            raise ValueError(f"{name} has {len(scores)} rows; expected {expected_rows * 2}")
        if not (scores["status"] == "ok").all():
            raise ValueError(f"{name} contains failed rows")
        if scores.groupby("variant_id")["assay"].nunique().min() != 2:
            raise ValueError(f"{name} is missing DNase or ATAC for at least one variant")

    chrom_groups = dict(tuple(chrombpnet.groupby("variant_id")))
    cherry_groups = dict(tuple(cherimoya.groupby("variant_id")))
    alpha_rows = alphagenome.set_index("variant_id", drop=False)
    integrated = []

    for variant_id in alphagenome["variant_id"]:
        chrom = summarize_oracle(chrom_groups[variant_id], args.effect_threshold)
        cherry = summarize_oracle(cherry_groups[variant_id], args.effect_threshold)
        alpha_source = alpha_rows.loc[variant_id]
        alpha = summarize_alphagenome(alpha_source, args.effect_threshold)
        alpha_accessibility = summarize_alphagenome_accessibility(
            alpha_source, args.effect_threshold
        )
        alpha_histones = summarize_alphagenome_histones(
            alpha_source, args.effect_threshold
        )
        alpha_h3k27ac = summarize_alphagenome_tracks(
            alpha_source,
            [("H3K27ac", "alphag_H3K27ac_raw", "alphag_H3K27ac_quantile")],
            args.effect_threshold,
        )
        category, consensus_direction, n_models, min_q = integrated_consensus(
            [chrom, cherry, alpha], args.effect_threshold, args.strong_threshold
        )

        alpha_high_layers = [
            summary
            for summary in (alpha_accessibility, alpha, alpha_h3k27ac)
            if summary["high_confidence"]
            and summary["vote_direction"] in {"gain", "loss"}
        ]
        alpha_high_directions = {
            summary["vote_direction"] for summary in alpha_high_layers
        }
        if len(alpha_high_directions) == 1:
            alpha_multilayer_direction = next(iter(alpha_high_directions))
        elif len(alpha_high_directions) > 1:
            alpha_multilayer_direction = "conflict"
        else:
            alpha_multilayer_direction = "uncertain"

        metadata = chrom_groups[variant_id].iloc[0]
        row = {
            "variant_id": variant_id,
            "chromosome": metadata["chromosome"],
            "start_0based": int(metadata["start_0based"]),
            "position_1based": int(metadata["position_1based"]),
            "reference_allele": metadata["reference_allele"],
            "alternate_allele": metadata["alternate_allele"],
            "is_indel": len(str(metadata["reference_allele"])) != len(str(metadata["alternate_allele"])),
            "max_PIP": float(metadata["max_PIP"]),
            "top_trait": metadata["top_trait"],
            "footprint_region": metadata["footprint_region"],
            "two_oracle_consensus": two_oracle_consensus(chrom, cherry, args.effect_threshold),
            "consensus_class": category,
            "consensus_direction": consensus_direction,
            "consensus_model_count": n_models,
            "consensus_min_q": min_q,
            "reference_activity_supported": max(
                chrom["max_reference_activity_q"], cherry["max_reference_activity_q"]
            )
            >= args.activity_threshold,
            "alphagenome_multilayer_high_count": len(alpha_high_layers),
            "alphagenome_multilayer_direction": alpha_multilayer_direction,
            "alphagenome_multilayer_concordant": (
                len(alpha_high_layers) >= 2 and len(alpha_high_directions) == 1
            ),
        }
        for prefix, summary in (
            ("chrombpnet", chrom),
            ("cherimoya", cherry),
            ("alphagenome", alpha),
            ("alphagenome_accessibility", alpha_accessibility),
            ("alphagenome_h3k27ac", alpha_h3k27ac),
            ("alphagenome_histone", alpha_histones),
        ):
            row.update({f"{prefix}_{key}": value for key, value in summary.items()})

        for column in alpha_source.index:
            if not column.startswith("alphag_"):
                continue
            row[column] = alpha_source.get(column)
        integrated.append(row)

    table = pd.DataFrame(integrated)
    table = table.merge(best_motif_table(args.motifs), on="variant_id", how="left")
    table = table.merge(best_re2g_table(args.re2g), on="variant_id", how="left")
    table = table.merge(prior_gene_table(args.prioritization), on="variant_id", how="left")
    table["gene_hypothesis"] = table["primary_gene_hypothesis"].fillna(
        table["rE2G_top_target_gene"]
    )
    table["consensus_rank_score"] = (
        table["max_PIP"]
        * table["consensus_min_q"].fillna(0)
        * np.where(table["consensus_model_count"] == 3, 1.0, 2.0 / 3.0)
    )
    table["class_order"] = table["consensus_class"].map(CLASS_ORDER)
    table = table.sort_values(
        ["class_order", "consensus_rank_score", "max_PIP"],
        ascending=[True, False, False],
    ).drop(columns="class_order").reset_index(drop=True)

    table.to_csv(args.output_dir / "K562_sequence_oracle_consensus_all.csv", index=False)
    multimodal_columns = [
        "variant_id",
        "chromosome",
        "position_1based",
        "reference_allele",
        "alternate_allele",
        "max_PIP",
        "top_trait",
        "footprint_region",
        "consensus_class",
        "consensus_direction",
        *[
            column
            for column in table.columns
            if column.startswith("alphagenome_") or column.startswith("alphag_")
        ],
    ]
    table[multimodal_columns].to_csv(
        args.output_dir / "K562_alphagenome_multimodal_predictions.csv", index=False
    )
    reliable = table[
        table["consensus_class"].isin({"strong_3of3", "strong_2of3_q99", "reliable_2of3"})
    ]
    reliable.to_csv(args.output_dir / "K562_sequence_oracle_reliable_links.csv", index=False)
    make_plot(table, args.output_dir)
    make_alphagenome_multimodal_plot(table, args.output_dir)
    write_report(table, args.output_dir, args)


if __name__ == "__main__":
    main()
