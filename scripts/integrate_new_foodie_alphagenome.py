#!/usr/bin/env python
"""Integrate AlphaGenome predictions into the new K562 FOODIE shortlist.

The script keeps signed AlphaGenome quantiles for interpretation and also
computes an absolute support value for ranking. RNA predictions are trusted
only when RNA and H3K27ac have the same direction and both signed quantiles
have absolute value >= 0.95. It does not replace the existing PIP x
motif-effect x rE2G score; the AlphaGenome-augmented score is reported as a
separate sensitivity ranking.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


EPIGENOMIC_OUTPUTS = {
    "ATAC": "alphag_ATAC",
    "DNASE": "alphag_DNASE",
    "CHIP_HISTONE:H2AFZ": "alphag_H2AFZ",
    "CHIP_HISTONE:H3K27ac": "alphag_H3K27ac",
    "CHIP_HISTONE:H3K27me3": "alphag_H3K27me3",
    "CHIP_HISTONE:H3K36me3": "alphag_H3K36me3",
    "CHIP_HISTONE:H3K4me1": "alphag_H3K4me1",
    "CHIP_HISTONE:H3K4me2": "alphag_H3K4me2",
    "CHIP_HISTONE:H3K4me3": "alphag_H3K4me3",
    "CHIP_HISTONE:H3K79me2": "alphag_H3K79me2",
    "CHIP_HISTONE:H3K9ac": "alphag_H3K9ac",
    "CHIP_HISTONE:H4K20me1": "alphag_H4K20me1",
}
HISTONE_MARKS = [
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
EXPRESSION_CONCORDANCE_THRESHOLD = 0.95


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", required=True, help="K562-only AlphaGenome TSV")
    parser.add_argument(
        "--variants", required=True, help="All fine-mapped FOODIE overlap variants"
    )
    parser.add_argument("--priority", required=True, help="Priority motif CSV")
    parser.add_argument("--pairs", required=True, help="Variant-gene evidence CSV")
    parser.add_argument("--out-dir", required=True, help="Output directory")
    parser.add_argument(
        "--pairs-output-name",
        default="experimental_shortlist_with_alphagenome.csv",
        help="Filename for the augmented variant-gene table",
    )
    return parser.parse_args()


def numeric_scores(frame):
    frame = frame.copy()
    frame["raw_score"] = pd.to_numeric(frame["raw_score"], errors="coerce")
    frame["quantile_score"] = pd.to_numeric(
        frame["quantile_score"], errors="coerce"
    )
    return frame.dropna(subset=["quantile_score"])


def most_extreme(frame):
    if frame.empty:
        return None
    return frame.loc[frame["quantile_score"].abs().idxmax()]


def summarize_epigenomic(scores, rsids):
    rows = []
    for rsid in rsids:
        record = {"variant_id": rsid}
        variant = scores[scores["rsID"] == rsid]
        selected_quantiles = []
        for selector, prefix in EPIGENOMIC_OUTPUTS.items():
            if ":" in selector:
                output_type, mark = selector.split(":", 1)
                subset = variant[
                    (variant["output_type"] == output_type)
                    & (variant["histone_mark"] == mark)
                ]
            else:
                subset = variant[variant["output_type"] == selector]
            if "variant_scorer" in subset:
                subset = subset[
                    subset["variant_scorer"].str.contains(
                        "DIFF_LOG2_SUM", na=False
                    )
                ]
            hit = most_extreme(subset)
            if hit is None:
                record[f"{prefix}_raw"] = np.nan
                record[f"{prefix}_quantile"] = np.nan
                record[f"{prefix}_track"] = ""
                continue
            record[f"{prefix}_raw"] = hit["raw_score"]
            record[f"{prefix}_quantile"] = hit["quantile_score"]
            record[f"{prefix}_track"] = hit.get("track_name", "")
            selected_quantiles.append(abs(hit["quantile_score"]))
        record["alphag_epigenomic_max_abs_quantile"] = (
            max(selected_quantiles) if selected_quantiles else np.nan
        )
        rows.append(record)
    return pd.DataFrame(rows)


def summarize_motif_tf(scores, priority):
    rows = []
    expected_negative = {"DISRUPT", "DECREASE"}
    expected_positive = {"CREATE", "INCREASE"}
    for candidate in priority.itertuples(index=False):
        rsid = candidate.rsID
        motif_tf = str(candidate.normalized_TF)
        components = {item.upper() for item in motif_tf.split("::")}
        subset = scores[
            (scores["rsID"] == rsid)
            & (scores["output_type"] == "CHIP_TF")
            & scores["transcription_factor"].str.upper().isin(components)
        ]
        if "variant_scorer" in subset:
            subset = subset[
                subset["variant_scorer"].str.contains("DIFF_LOG2_SUM", na=False)
            ]
        hit = most_extreme(subset)
        record = {
            "variant_id": rsid,
            "alphag_motif_tf_requested": motif_tf,
            "alphag_motif_tf": "",
            "alphag_motif_tf_raw": np.nan,
            "alphag_motif_tf_quantile": np.nan,
            "alphag_motif_tf_direction_concordant": np.nan,
        }
        if hit is not None:
            raw = hit["raw_score"]
            change = str(candidate.TF_change).upper()
            concordant = (
                (change in expected_negative and raw < 0)
                or (change in expected_positive and raw > 0)
            )
            record.update(
                {
                    "alphag_motif_tf": hit.get("transcription_factor", ""),
                    "alphag_motif_tf_raw": raw,
                    "alphag_motif_tf_quantile": hit["quantile_score"],
                    "alphag_motif_tf_direction_concordant": concordant,
                }
            )
        rows.append(record)
    return pd.DataFrame(rows)


def add_gene_expression_scores(pairs, scores):
    output = pairs.copy()
    for output_type, prefix in (("RNA_SEQ", "RNA"), ("CAGE", "CAGE")):
        raw_values = []
        quantile_values = []
        for pair in output.itertuples(index=False):
            subset = scores[
                (scores["rsID"] == pair.variant_id)
                & (scores["output_type"] == output_type)
                & (scores["gene_name"].str.upper() == str(pair.TargetGene).upper())
            ]
            hit = most_extreme(subset)
            raw_values.append(np.nan if hit is None else hit["raw_score"])
            quantile_values.append(
                np.nan if hit is None else hit["quantile_score"]
            )
        output[f"alphag_{prefix}_raw"] = raw_values
        output[f"alphag_{prefix}_quantile"] = quantile_values
    return output


def add_h3k27ac_rna_concordance(frame):
    """Classify RNA support using a proximal H3K27ac direction check."""
    output = frame.copy()
    h3 = pd.to_numeric(output["alphag_H3K27ac_quantile"], errors="coerce")
    rna = pd.to_numeric(output["alphag_RNA_quantile"], errors="coerce")
    assessable = h3.notna() & rna.notna() & h3.ne(0) & rna.ne(0)
    same_direction = assessable & np.sign(h3).eq(np.sign(rna))
    both_strong = (
        assessable
        & h3.abs().ge(EXPRESSION_CONCORDANCE_THRESHOLD)
        & rna.abs().ge(EXPRESSION_CONCORDANCE_THRESHOLD)
    )
    trusted = same_direction & both_strong

    support = np.select(
        [
            trusted,
            same_direction & ~both_strong,
            assessable & ~same_direction,
        ],
        [
            "trusted_same_direction_both_strong",
            "same_direction_not_both_strong",
            "discordant_direction",
        ],
        default="not_assessable",
    )
    output["alphag_H3K27ac_RNA_same_direction"] = same_direction
    output["alphag_H3K27ac_RNA_both_strong"] = both_strong
    output["alphag_RNA_expression_support"] = support
    output["alphag_RNA_trusted"] = trusted
    output["alphag_RNA_trusted_abs_quantile"] = rna.abs().where(trusted)
    return output


def fmt(value, digits=3):
    if pd.isna(value):
        return "NA"
    return f"{value:.{digits}f}"


def write_report(out_path, variant_summary, augmented_pairs, priority_rsids):
    slc = augmented_pairs[
        (augmented_pairs["variant_id"] == "rs79548834")
        & (augmented_pairs["TargetGene"] == "SLC25A37")
    ]
    lines = [
        "# AlphaGenome integration for new K562 FOODIE candidates",
        "",
        "Signed quantiles retain predicted direction; absolute quantiles measure ",
        "effect extremity. RNA is trusted only when RNA and H3K27ac have the same ",
        f"direction and both have |Q| >= {EXPRESSION_CONCORDANCE_THRESHOLD}. The ",
        "augmented score is a sensitivity ranking defined as `(PIP × motif effect × ",
        "rE2G) × max |eligible AlphaGenome K562 quantile|`. It does not replace the ",
        "original score.",
        "",
        "## All fine-mapped variants",
        "",
        f"AlphaGenome returned K562 scores for **{variant_summary['variant_id'].nunique()} / {variant_summary['variant_id'].nunique()}** fine-mapped variants.",
        "",
        "| Modality | Variants with abs(Q) >= 0.95 | Negative Q | Positive Q |",
        "|---|---:|---:|---:|",
    ]
    modality_columns = [
        ("ATAC", "alphag_ATAC_quantile"),
        ("DNase", "alphag_DNASE_quantile"),
        *[(mark, f"alphag_{mark}_quantile") for mark in HISTONE_MARKS],
    ]
    for label, column in modality_columns:
        values = variant_summary[column]
        lines.append(
            f"| {label} | {int(values.abs().ge(0.95).sum())} | "
            f"{int(values.lt(0).sum())} | {int(values.gt(0).sum())} |"
        )
    any_strong = variant_summary[
        [column for _, column in modality_columns]
    ].abs().max(axis=1).ge(0.95).sum()
    lines.extend(
        [
            "",
            f"Across AlphaGenome ATAC, DNase, and all {len(HISTONE_MARKS)} K562 histone tracks, **{int(any_strong)} / {len(variant_summary)}** variants have at least one |Q| >= 0.95 prediction.",
            "",
        ]
    )
    if not slc.empty:
        row = slc.iloc[0]
        lines.extend(
            [
                "## rs79548834–SLC25A37",
                "",
                f"- ATAC: raw {fmt(row.alphag_ATAC_raw, 6)}, quantile {fmt(row.alphag_ATAC_quantile)}",
                f"- DNase: raw {fmt(row.alphag_DNASE_raw, 6)}, quantile {fmt(row.alphag_DNASE_quantile)}",
                f"- H3K27ac: raw {fmt(row.alphag_H3K27ac_raw, 6)}, quantile {fmt(row.alphag_H3K27ac_quantile)}",
                f"- Motif-matched TF ChIP: {row.alphag_motif_tf or 'not available'}, raw {fmt(row.alphag_motif_tf_raw, 6)}, quantile {fmt(row.alphag_motif_tf_quantile)}",
                f"- SLC25A37 RNA: raw {fmt(row.alphag_RNA_raw, 6)}, quantile {fmt(row.alphag_RNA_quantile)}",
                f"- H3K27ac/RNA support: {row.alphag_RNA_expression_support}",
                f"- Original contribution score: {fmt(row.variant_gene_contribution)}",
                f"- AlphaGenome-augmented score: {fmt(row.alphag_augmented_variant_gene_score)}",
                "",
            ]
        )
    lines.extend(
        [
            "## Priority variant summary",
            "",
            "| Variant | ATAC Q | DNase Q | H3K27ac Q | Motif TF | TF Q | Max abs(Q) |",
            "|---|---:|---:|---:|---|---:|---:|",
        ]
    )
    priority_summary = variant_summary[
        variant_summary["variant_id"].isin(priority_rsids)
    ]
    for row in priority_summary.sort_values("variant_id").itertuples(index=False):
        lines.append(
            f"| {row.variant_id} | {fmt(row.alphag_ATAC_quantile)} | "
            f"{fmt(row.alphag_DNASE_quantile)} | {fmt(row.alphag_H3K27ac_quantile)} | "
            f"{row.alphag_motif_tf or 'NA'} | {fmt(row.alphag_motif_tf_quantile)} | "
            f"{fmt(row.alphag_variant_max_abs_quantile)} |"
        )
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    args = parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    scores = numeric_scores(pd.read_csv(args.scores, sep="\t", low_memory=False))
    variants = pd.read_csv(args.variants, low_memory=False)
    priority = pd.read_csv(args.priority)
    pairs = pd.read_csv(args.pairs, low_memory=False)

    variant_id_column = "SNP" if "SNP" in variants.columns else "rsID"
    rsids = variants[variant_id_column].drop_duplicates().tolist()
    epigenomic = summarize_epigenomic(scores, rsids)
    motif_tf = summarize_motif_tf(scores, priority)
    variant_summary = epigenomic.merge(motif_tf, on="variant_id", how="left")
    variant_summary["alphag_variant_max_abs_quantile"] = variant_summary[
        [
            "alphag_epigenomic_max_abs_quantile",
            "alphag_motif_tf_quantile",
        ]
    ].abs().max(axis=1)

    variant_metadata = variants.rename(columns={variant_id_column: "variant_id"})
    variant_summary = variant_metadata.merge(
        variant_summary, on="variant_id", how="left", validate="one_to_one"
    )

    alphag_columns = [
        column
        for column in variant_summary.columns
        if column == "variant_id" or column.startswith("alphag_")
    ]
    augmented = pairs.merge(
        variant_summary[alphag_columns], on="variant_id", how="left"
    )
    augmented = add_gene_expression_scores(augmented, scores)
    augmented = add_h3k27ac_rna_concordance(augmented)
    augmented["alphag_pair_max_abs_quantile_legacy"] = augmented[
        [
            "alphag_variant_max_abs_quantile",
            "alphag_RNA_quantile",
            "alphag_CAGE_quantile",
        ]
    ].abs().max(axis=1)
    augmented["alphag_pair_max_abs_quantile"] = augmented[
        [
            "alphag_variant_max_abs_quantile",
            "alphag_RNA_trusted_abs_quantile",
        ]
    ].max(axis=1)
    augmented["alphag_augmented_variant_gene_score"] = (
        augmented["variant_gene_contribution"]
        * augmented["alphag_pair_max_abs_quantile"]
    )

    variant_summary.to_csv(
        out_dir / "all_finemapped_variant_alphagenome_summary.csv", index=False
    )
    variant_summary[
        variant_summary["variant_id"].isin(priority["rsID"])
    ].to_csv(out_dir / "priority_variant_alphagenome_summary.csv", index=False)
    augmented.to_csv(out_dir / args.pairs_output_name, index=False)
    write_report(
        out_dir / "report.md",
        variant_summary,
        augmented,
        set(priority["rsID"]),
    )

    print(f"AlphaGenome variants summarized: {variant_summary['variant_id'].nunique()}")
    print(f"Variant-gene pairs augmented: {len(augmented)}")
    print(f"Output: {out_dir}")


if __name__ == "__main__":
    main()
