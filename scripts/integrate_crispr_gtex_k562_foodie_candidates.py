#!/usr/bin/env python3
"""Integrate K562 CRISPR and GTEx evidence for FOODIE variant-gene links.

The analysis starts from the PIP x motif-effect x ENCODE-rE2G contribution
table. It asks two independent questions for every variant-gene pair:

1. Does the FOODIE footprint overlap a K562 CRISPR-perturbed element, and was
   the same gene tested and regulated?
2. Is the exact variant/allele in a GTEx SuSiE credible set for the same gene?

Absence from either assay is reported as untested/unsupported, not as negative
evidence. A CRISPR result is called a powered negative only when the pair is
valid, non-regulated, and has >=80% power to detect a 20% expression effect.
"""

import argparse
import gzip
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd


GTEX_VARID_RE = re.compile(
    r"^(chr(?:[0-9]+|X|Y|M|MT))_(\d+)_([ACGTN]+)_([ACGTN]+)_b38$"
)
FOOTPRINT_RE = re.compile(r"^(chr(?:[0-9]+|X|Y|M|MT)):(\d+)-(\d+)$")

HIGHLIGHTED_PAIRS = [
    ("rs144204502", "TK1"),
    ("rs144204502", "AFMID"),
    ("rs79548834", "SLC25A37"),
    ("rs79548834", "LOXL2"),
    ("rs3213141", "E2F1"),
    ("rs140674337", "RUNX1"),
    ("rs187500777", "HK1"),
]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variant-gene-contributions", required=True, type=Path)
    parser.add_argument("--motif-changes", required=True, type=Path)
    parser.add_argument("--priority-motifs", required=True, type=Path)
    parser.add_argument("--crispr", required=True, type=Path)
    parser.add_argument("--gtex", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--crispr-power-threshold", type=float, default=0.8)
    parser.add_argument("--gtex-moderate-pip", type=float, default=0.1)
    parser.add_argument("--gtex-strong-pip", type=float, default=0.5)
    return parser.parse_args()


def as_bool(series):
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)
    return series.astype(str).str.upper().eq("TRUE")


def semicolon(values):
    cleaned = {
        str(value).strip()
        for value in values
        if pd.notna(value) and str(value).strip()
    }
    return ";".join(sorted(cleaned))


def parse_footprint(foodie_id):
    match = FOOTPRINT_RE.match(str(foodie_id))
    if match is None:
        return None
    return match.group(1), int(match.group(2)), int(match.group(3))


def parse_gtex_varid(var_id):
    match = GTEX_VARID_RE.match(str(var_id))
    if match is None:
        return None
    return match.group(1), int(match.group(2)), match.group(3), match.group(4)


def load_pairs(path, motifs_path):
    pairs = pd.read_csv(path)
    pairs["TargetGene"] = pairs["TargetGene"].astype(str).str.upper()
    if pairs.duplicated(["variant_id", "TargetGene"]).any():
        raise ValueError("Expected one row per variant_id/TargetGene contribution")

    motifs = pd.read_csv(
        motifs_path,
        usecols=[
            "rsID",
            "harmonized_chromosome",
            "harmonized_position",
            "reference_allele",
            "alternate_allele",
            "footprint_region_fasta",
        ],
    )
    motifs = motifs.dropna(subset=["rsID"]).drop_duplicates("rsID")
    motifs = motifs.rename(
        columns={
            "rsID": "variant_id",
            "harmonized_chromosome": "harmonized_chr",
            "harmonized_position": "harmonized_start",
            "reference_allele": "harmonized_ref",
            "alternate_allele": "harmonized_alt",
            "footprint_region_fasta": "harmonized_footprint",
        }
    )
    pairs = pairs.merge(motifs, on="variant_id", how="left")
    pairs["harmonized_chr"] = pairs["harmonized_chr"].fillna(pairs["variant_chr"])
    pairs["harmonized_start"] = pd.to_numeric(
        pairs["harmonized_start"], errors="coerce"
    ).fillna(pairs["variant_start"]).astype(int)
    pairs["harmonized_ref"] = pairs["harmonized_ref"].fillna(pairs["A1"])
    pairs["harmonized_alt"] = pairs["harmonized_alt"].fillna(pairs["A2"])
    pairs["harmonized_footprint"] = pairs["harmonized_footprint"].fillna(
        pairs["foodie_id"]
    )
    return pairs


def unique_variants(pairs):
    columns = [
        "variant_id",
        "variant_chr",
        "variant_start",
        "variant_end",
        "foodie_id",
        "harmonized_chr",
        "harmonized_start",
        "harmonized_ref",
        "harmonized_alt",
        "harmonized_footprint",
        "max_PIP",
        "top_trait",
        "normalized_TF",
        "TF_change",
        "motif_effect_capped",
        "K562_ChIP_support",
    ]
    return pairs[columns].drop_duplicates("variant_id").reset_index(drop=True)


def overlap_crispr(variants, crispr_path):
    crispr = pd.read_csv(crispr_path, sep="\t")
    crispr["crispr_regulated"] = as_bool(crispr["Regulated"])
    crispr["crispr_significant"] = as_bool(crispr["Significant"])
    crispr["crispr_valid"] = as_bool(crispr["ValidConnection"])
    crispr_by_chrom = {chrom: frame for chrom, frame in crispr.groupby("chrom")}

    overlap_rows = []
    for variant in variants.itertuples(index=False):
        footprint = parse_footprint(variant.harmonized_footprint)
        if footprint is None:
            footprint = parse_footprint(variant.foodie_id)
        if footprint is None:
            footprint = (
                variant.variant_chr,
                int(variant.variant_start),
                int(variant.variant_end),
            )
        chrom, fp_start, fp_end = footprint
        tested = crispr_by_chrom.get(chrom)
        if tested is None:
            continue
        mask = (tested["chromStart"] < fp_end) & (tested["chromEnd"] > fp_start)
        for _, row in tested.loc[mask].iterrows():
            record = row.to_dict()
            record.update(
                {
                    "variant_id": variant.variant_id,
                    "foodie_id": variant.foodie_id,
                    "footprint_start": fp_start,
                    "footprint_end": fp_end,
                    "variant_direct_overlap": (
                        row["chromStart"] < int(variant.variant_end)
                        and row["chromEnd"] > int(variant.variant_start)
                    ),
                }
            )
            overlap_rows.append(record)

    if not overlap_rows:
        return pd.DataFrame(), crispr
    details = pd.DataFrame(overlap_rows)
    details["measuredGeneSymbol"] = details["measuredGeneSymbol"].str.upper()
    keep = [
        "variant_id",
        "foodie_id",
        "footprint_start",
        "footprint_end",
        "variant_direct_overlap",
        "chrom",
        "chromStart",
        "chromEnd",
        "measuredGeneSymbol",
        "measuredGeneEnsemblId",
        "EffectSize",
        "pValueAdjusted",
        "PowerAtEffectSize20",
        "crispr_regulated",
        "crispr_significant",
        "crispr_valid",
        "Dataset",
        "Reference",
        "distanceToTSS",
        "elementChromatinCategory",
        "DHS.percentile",
        "H3K27ac.percentile",
    ]
    return details[keep].drop_duplicates(), crispr


def summarize_crispr(pairs, variants, details, power_threshold):
    variant_spatial = variants[["variant_id"]].copy()
    if details.empty:
        variant_spatial["crispr_spatial_overlap"] = False
        variant_spatial["crispr_n_overlapping_tests"] = 0
        variant_spatial["crispr_tested_genes"] = ""
    else:
        spatial = details.groupby("variant_id").agg(
            crispr_n_overlapping_tests=("measuredGeneSymbol", "size"),
            crispr_tested_genes=("measuredGeneSymbol", semicolon),
        ).reset_index()
        spatial["crispr_spatial_overlap"] = True
        variant_spatial = variant_spatial.merge(spatial, on="variant_id", how="left")
        variant_spatial["crispr_spatial_overlap"] = variant_spatial[
            "crispr_spatial_overlap"
        ].apply(lambda value: bool(value) if pd.notna(value) else False)
        variant_spatial["crispr_n_overlapping_tests"] = variant_spatial[
            "crispr_n_overlapping_tests"
        ].fillna(0).astype(int)
        variant_spatial["crispr_tested_genes"] = variant_spatial[
            "crispr_tested_genes"
        ].fillna("")

    annotated = pairs.merge(variant_spatial, on="variant_id", how="left")
    if details.empty:
        same = pd.DataFrame(columns=["variant_id", "TargetGene"])
    else:
        same = details.rename(columns={"measuredGeneSymbol": "TargetGene"})
        same = same[same["crispr_valid"]].copy()

    records = []
    for keys, frame in same.groupby(["variant_id", "TargetGene"]):
        positive = frame["crispr_regulated"].any()
        powered_negative = (
            (~frame["crispr_regulated"])
            & (frame["PowerAtEffectSize20"] >= power_threshold)
        ).any()
        if positive:
            status = "positive"
        elif powered_negative:
            status = "powered_negative"
        elif frame["crispr_significant"].any():
            status = "significant_nonregulatory_effect"
        else:
            status = "negative_low_power"
        records.append(
            {
                "variant_id": keys[0],
                "TargetGene": keys[1],
                "crispr_same_gene_status": status,
                "crispr_same_gene_tested": True,
                "crispr_n_same_gene_tests": len(frame),
                "crispr_any_positive": positive,
                "crispr_any_powered_negative": powered_negative,
                "crispr_effect_sizes": semicolon(
                    f"{value:.6g}" for value in frame["EffectSize"]
                ),
                "crispr_min_adjusted_p": frame["pValueAdjusted"].min(),
                "crispr_max_power20": frame["PowerAtEffectSize20"].max(),
                "crispr_datasets": semicolon(frame["Dataset"]),
                "crispr_intervals": semicolon(
                    f"{row.chrom}:{row.chromStart}-{row.chromEnd}"
                    for row in frame.itertuples(index=False)
                ),
            }
        )
    pair_summary = pd.DataFrame(records)
    annotated = annotated.merge(
        pair_summary, on=["variant_id", "TargetGene"], how="left"
    )
    for column in [
        "crispr_same_gene_tested",
        "crispr_any_positive",
        "crispr_any_powered_negative",
    ]:
        annotated[column] = annotated[column].apply(
            lambda value: bool(value) if pd.notna(value) else False
        )
    annotated["crispr_n_same_gene_tests"] = annotated[
        "crispr_n_same_gene_tests"
    ].fillna(0).astype(int)
    missing_status = np.where(
        annotated["crispr_spatial_overlap"],
        "spatial_overlap_other_gene_only",
        "no_spatial_overlap",
    )
    annotated["crispr_same_gene_status"] = annotated[
        "crispr_same_gene_status"
    ].fillna(pd.Series(missing_status, index=annotated.index))
    return annotated


def load_gtex_matches(variants, gtex_path):
    lookup = {}
    for row in variants.itertuples(index=False):
        key = (str(row.harmonized_chr), int(row.harmonized_start))
        lookup.setdefault(key, []).append(
            {
                "variant_id": row.variant_id,
                "ref": str(row.harmonized_ref).upper(),
                "alt": str(row.harmonized_alt).upper(),
            }
        )

    rows = []
    with gzip.open(gtex_path, "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        index = {column: position for position, column in enumerate(header)}
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            chrom = fields[index["chr"]]
            start = int(fields[index["start"]])
            candidates = lookup.get((chrom, start))
            if candidates is None:
                continue
            parsed = parse_gtex_varid(fields[index["varID_hg38"]])
            if parsed is None:
                continue
            _, _, gtex_ref, gtex_alt = parsed
            gtex_alleles = {gtex_ref, gtex_alt}
            for candidate in candidates:
                expected = {candidate["ref"], candidate["alt"]}
                if expected != gtex_alleles:
                    continue
                orientation = (
                    "same"
                    if (candidate["ref"], candidate["alt"])
                    == (gtex_ref, gtex_alt)
                    else "swapped"
                )
                rows.append(
                    {
                        "variant_id": candidate["variant_id"],
                        "gtex_varID_hg38": fields[index["varID_hg38"]],
                        "gtex_ref": gtex_ref,
                        "gtex_alt": gtex_alt,
                        "gtex_allele_orientation": orientation,
                        "gtex_tissue": fields[index["tissue"]],
                        "gtex_pip": float(fields[index["pip"]]),
                        "gtex_gene": fields[index["gene_hgnc"]].upper(),
                    }
                )
    return pd.DataFrame(rows)


def summarize_gtex(annotated, variants, details, moderate_pip, strong_pip):
    variant_summary = variants[["variant_id"]].copy()
    if details.empty:
        variant_summary["gtex_variant_match"] = False
        variant_summary["gtex_variant_max_pip"] = np.nan
        variant_summary["gtex_variant_genes"] = ""
        variant_summary["gtex_variant_tissues"] = ""
    else:
        aggregate = details.groupby("variant_id").agg(
            gtex_variant_max_pip=("gtex_pip", "max"),
            gtex_variant_genes=("gtex_gene", semicolon),
            gtex_variant_tissues=("gtex_tissue", semicolon),
        ).reset_index()
        aggregate["gtex_variant_match"] = True
        variant_summary = variant_summary.merge(aggregate, on="variant_id", how="left")
        variant_summary["gtex_variant_match"] = variant_summary[
            "gtex_variant_match"
        ].apply(lambda value: bool(value) if pd.notna(value) else False)
        variant_summary["gtex_variant_genes"] = variant_summary[
            "gtex_variant_genes"
        ].fillna("")
        variant_summary["gtex_variant_tissues"] = variant_summary[
            "gtex_variant_tissues"
        ].fillna("")

    annotated = annotated.merge(variant_summary, on="variant_id", how="left")
    records = []
    if not details.empty:
        same = details.rename(columns={"gtex_gene": "TargetGene"})
        for keys, frame in same.groupby(["variant_id", "TargetGene"]):
            max_pip = frame["gtex_pip"].max()
            if max_pip >= strong_pip:
                status = "same_gene_pip_ge_0.5"
            elif max_pip >= moderate_pip:
                status = "same_gene_pip_ge_0.1"
            else:
                status = "same_gene_low_pip"
            whole_blood = frame.loc[
                frame["gtex_tissue"] == "Whole_Blood", "gtex_pip"
            ]
            records.append(
                {
                    "variant_id": keys[0],
                    "TargetGene": keys[1],
                    "gtex_same_gene_status": status,
                    "gtex_same_gene_match": True,
                    "gtex_same_gene_max_pip": max_pip,
                    "gtex_same_gene_n_tissues": frame["gtex_tissue"].nunique(),
                    "gtex_same_gene_tissues": semicolon(frame["gtex_tissue"]),
                    "gtex_same_gene_tissues_pip_ge_0.1": semicolon(
                        frame.loc[
                            frame["gtex_pip"] >= moderate_pip, "gtex_tissue"
                        ]
                    ),
                    "gtex_same_gene_whole_blood_pip": (
                        whole_blood.max() if not whole_blood.empty else np.nan
                    ),
                }
            )
    pair_summary = pd.DataFrame(records)
    annotated = annotated.merge(
        pair_summary, on=["variant_id", "TargetGene"], how="left"
    )
    annotated["gtex_same_gene_match"] = annotated["gtex_same_gene_match"].apply(
        lambda value: bool(value) if pd.notna(value) else False
    )
    annotated["gtex_same_gene_n_tissues"] = annotated[
        "gtex_same_gene_n_tissues"
    ].fillna(0).astype(int)
    missing_status = np.where(
        annotated["gtex_variant_match"], "variant_other_gene_only", "no_variant_match"
    )
    annotated["gtex_same_gene_status"] = annotated[
        "gtex_same_gene_status"
    ].fillna(pd.Series(missing_status, index=annotated.index))
    return annotated


def classify_external(row):
    crispr = row["crispr_same_gene_status"]
    gtex = row["gtex_same_gene_status"]
    if crispr == "positive" and gtex in {
        "same_gene_pip_ge_0.5",
        "same_gene_pip_ge_0.1",
    }:
        return "CRISPR_positive_and_GTEx_same_gene"
    if crispr == "positive":
        return "CRISPR_positive"
    if crispr == "powered_negative" and gtex in {
        "same_gene_pip_ge_0.5",
        "same_gene_pip_ge_0.1",
    }:
        return "CRISPR_powered_negative_GTEx_support_conflict"
    if crispr == "powered_negative":
        return "CRISPR_powered_negative"
    if gtex == "same_gene_pip_ge_0.5":
        return "GTEx_same_gene_PIP_ge_0.5"
    if gtex == "same_gene_pip_ge_0.1":
        return "GTEx_same_gene_PIP_ge_0.1"
    if gtex == "same_gene_low_pip":
        return "GTEx_same_gene_low_PIP"
    if row["crispr_spatial_overlap"] or row["gtex_variant_match"]:
        return "external_assay_coverage_other_gene_only"
    return "no_external_assay_coverage"


def build_variant_summary(annotated):
    records = []
    for variant_id, frame in annotated.groupby("variant_id", sort=False):
        first = frame.iloc[0]
        records.append(
            {
                "variant_id": variant_id,
                "variant_chr": first["variant_chr"],
                "variant_start": first["variant_start"],
                "foodie_id": first["foodie_id"],
                "max_PIP": first["max_PIP"],
                "top_trait": first["top_trait"],
                "normalized_TF": first["normalized_TF"],
                "TF_change": first["TF_change"],
                "n_rE2G_genes": frame["TargetGene"].nunique(),
                "crispr_spatial_overlap": first["crispr_spatial_overlap"],
                "crispr_tested_genes": first["crispr_tested_genes"],
                "crispr_same_gene_pairs": frame["crispr_same_gene_tested"].sum(),
                "crispr_positive_genes": semicolon(
                    frame.loc[
                        frame["crispr_same_gene_status"] == "positive", "TargetGene"
                    ]
                ),
                "crispr_powered_negative_genes": semicolon(
                    frame.loc[
                        frame["crispr_same_gene_status"] == "powered_negative",
                        "TargetGene",
                    ]
                ),
                "gtex_variant_match": first["gtex_variant_match"],
                "gtex_variant_max_pip": first["gtex_variant_max_pip"],
                "gtex_variant_genes": first["gtex_variant_genes"],
                "gtex_same_gene_pairs": frame["gtex_same_gene_match"].sum(),
                "gtex_same_gene_pip_ge_0.1_genes": semicolon(
                    frame.loc[
                        frame["gtex_same_gene_max_pip"] >= 0.1, "TargetGene"
                    ]
                ),
                "best_external_evidence": semicolon(frame["external_evidence_class"]),
            }
        )
    return pd.DataFrame(records)


def fmt(value, digits=3):
    if pd.isna(value):
        return "NA"
    return f"{float(value):.{digits}g}"


def interpretation(row):
    status = row["external_evidence_class"]
    if status == "CRISPR_positive_and_GTEx_same_gene":
        return "Concordant CRISPR and GTEx support"
    if status == "CRISPR_positive":
        return "Direct K562 CRISPR support"
    if status == "CRISPR_powered_negative_GTEx_support_conflict":
        return "GTEx support but powered K562 CRISPR conflict"
    if status == "CRISPR_powered_negative":
        return "Powered K562 CRISPR result argues against this gene link"
    if status.startswith("GTEx_same_gene"):
        return "GTEx fine-mapping supports the variant-gene pair"
    if status == "external_assay_coverage_other_gene_only":
        return "Assay coverage exists, but not for this predicted gene"
    return "Not covered by these external assays"


def write_report(
    path,
    annotated,
    variants,
    highlighted,
    priority_variant_ids,
    crispr,
    crispr_details,
    gtex_details,
    gtex_file_tissue_count,
    args,
):
    unique_pairs = annotated[["variant_id", "TargetGene"]].drop_duplicates()
    same_crispr = annotated["crispr_same_gene_tested"].sum()
    positive = (annotated["crispr_same_gene_status"] == "positive").sum()
    powered_negative = (
        annotated["crispr_same_gene_status"] == "powered_negative"
    ).sum()
    gtex_same = annotated["gtex_same_gene_match"].sum()
    gtex_moderate = (annotated["gtex_same_gene_max_pip"] >= args.gtex_moderate_pip).sum()
    gtex_strong = (annotated["gtex_same_gene_max_pip"] >= args.gtex_strong_pip).sum()
    gtex_whole_blood = annotated["gtex_same_gene_whole_blood_pip"].notna().sum()
    priority = annotated[annotated["variant_id"].isin(priority_variant_ids)]

    lines = [
        "# K562 FOODIE CRISPR and GTEx integration",
        "",
        "## Outcome",
        "",
        (
            f"The analysis evaluated **{len(variants):,} variants** and "
            f"**{len(unique_pairs):,} ENCODE-rE2G variant-gene pairs** from the "
            "PIP ≥ 0.1 motif-altering set."
        ),
        "",
        (
            f"- K562 CRISPR: {crispr_details['variant_id'].nunique() if not crispr_details.empty else 0} "
            f"variants had a footprint overlapping a tested element; {same_crispr} predicted "
            f"variant-gene pairs had the same gene tested, including {positive} positives and "
            f"{powered_negative} powered negatives."
        ),
        (
            f"- GTEx: {gtex_details['variant_id'].nunique() if not gtex_details.empty else 0} "
            f"variants had an allele-matched SuSiE credible-set record; {gtex_same} predicted "
            f"variant-gene pairs matched a GTEx gene, including {gtex_moderate} with PIP ≥ "
            f"{args.gtex_moderate_pip:g}, {gtex_strong} with PIP ≥ {args.gtex_strong_pip:g}, "
            f"and {gtex_whole_blood} with same-gene Whole Blood evidence."
        ),
        (
            f"- Priority subset: {len(priority_variant_ids)} PIP ≥ 0.5, K562 ChIP-supported "
            f"variants generated {len(priority):,} rE2G pairs; "
            f"{(priority['crispr_same_gene_status'] == 'positive').sum()} have direct CRISPR "
            f"support and {(priority['gtex_same_gene_max_pip'] >= args.gtex_moderate_pip).sum()} "
            "have same-gene GTEx PIP ≥ 0.1."
        ),
        "",
        "## Current experimental shortlist",
        "",
        "| Variant | Candidate motif | Gene | Candidate score | K562 CRISPR | GTEx max PIP | GTEx tissues | Interpretation |",
        "|---|---|---:|---:|---|---:|---|---|",
    ]
    for row in highlighted.itertuples(index=False):
        lines.append(
            "| {variant} | {tf} ({change}) | {gene} | {score} | {crispr} | "
            "{gtex} | {tissues} | {interpretation} |".format(
                variant=row.variant_id,
                tf=row.priority_normalized_TF,
                change=row.priority_TF_change,
                gene=row.TargetGene,
                score=fmt(row.priority_variant_gene_score),
                crispr=row.crispr_same_gene_status.replace("_", " "),
                gtex=fmt(row.gtex_same_gene_max_pip),
                tissues=(
                    str(row.gtex_same_gene_tissues).replace("_", " ")
                    if pd.notna(row.gtex_same_gene_tissues)
                    else "NA"
                ),
                interpretation=interpretation(row._asdict()),
            )
        )

    lines.extend(
        [
            "",
            "## Definitions",
            "",
            "- A CRISPR positive requires a valid connection with `Regulated = TRUE`, which the benchmark defines as adjusted P < 0.05 and a negative expression effect.",
            (
                "- A powered CRISPR negative requires a valid, non-regulated pair and "
                f"PowerAtEffectSize20 ≥ {args.crispr_power_threshold:g}. A low-power negative "
                "is kept separate."
            ),
            "- CRISPR overlap is between the FOODIE footprint interval and the experimentally perturbed element; gene concordance additionally requires the measured gene to equal the rE2G target gene.",
            "- GTEx matching requires the same hg38 zero-based start and the same unordered REF/ALT allele pair. Gene support additionally requires the GTEx gene to equal the rE2G target gene.",
            "- The GTEx table provides SuSiE PIP but no effect direction, so this analysis validates fine-mapped variant-gene membership, not the direction of expression change.",
            "- Missing assay overlap is untested/unsupported. It is not evidence that a regulatory link is false.",
            "",
            "## Input checks and caveats",
            "",
            (
                f"- CRISPR benchmark: {len(crispr):,} K562 element-gene pairs, "
                f"{as_bool(crispr['Regulated']).sum():,} regulated positives and "
                f"{(~as_bool(crispr['Regulated'])).sum():,} negatives."
            ),
            (
                f"- GTEx input filename says `30tissues`, but the file contains "
                f"{gtex_file_tissue_count} distinct tissue labels. This analysis uses the observed "
                "file contents rather than assuming the count from the filename."
            ),
            "- The K562 benchmark is training data assembled across CRISPR studies. A positive is strong direct support; a negative can still depend on assay design, element targeting, power, and cell state.",
            "- The CRISPR perturbation tests an element, not the individual nucleotide. It validates the footprint-to-gene connection but does not by itself prove the specific allele or motif mechanism.",
            "",
            "## Output files",
            "",
            "- `variant_motif_gene_CRISPR_GTEx_evidence.csv.gz`: all annotated rE2G pairs.",
            "- `variant_CRISPR_GTEx_summary.csv`: one row per variant.",
            "- `priority_PIP0.5_variant_gene_CRISPR_GTEx.csv`: all genes linked to priority variants.",
            "- `experimental_shortlist_CRISPR_GTEx.csv`: current highlighted experimental pairs.",
            "- `CRISPR_footprint_overlap_details.csv`: footprint-to-perturbed-element overlaps.",
            "- `GTEx_allele_matched_details.csv.gz`: exact allele-matched GTEx records.",
        ]
    )
    path.write_text("\n".join(lines) + "\n")


def main():
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    pairs = load_pairs(args.variant_gene_contributions, args.motif_changes)
    variants = unique_variants(pairs)
    crispr_details, crispr = overlap_crispr(variants, args.crispr)
    annotated = summarize_crispr(
        pairs, variants, crispr_details, args.crispr_power_threshold
    )

    gtex_details = load_gtex_matches(variants, args.gtex)
    annotated = summarize_gtex(
        annotated,
        variants,
        gtex_details,
        args.gtex_moderate_pip,
        args.gtex_strong_pip,
    )
    annotated["external_evidence_class"] = annotated.apply(
        classify_external, axis=1
    )

    priority = pd.read_csv(args.priority_motifs)
    priority_variant_ids = set(priority["rsID"].dropna())
    priority_metadata = priority[
        [
            "rsID",
            "normalized_TF",
            "TF_change",
            "effect_magnitude",
            "priority_score",
            "K562_ChIP_support",
            "H14CORE_confirmation",
        ]
    ].drop_duplicates("rsID")
    priority_metadata = priority_metadata.rename(
        columns={
            "rsID": "variant_id",
            "normalized_TF": "priority_normalized_TF",
            "TF_change": "priority_TF_change",
            "effect_magnitude": "priority_motif_effect",
            "priority_score": "priority_variant_score",
            "K562_ChIP_support": "priority_K562_ChIP_support",
            "H14CORE_confirmation": "priority_H14CORE_confirmation",
        }
    )
    priority_pairs = annotated[annotated["variant_id"].isin(priority_variant_ids)].copy()
    priority_pairs = priority_pairs.merge(
        priority_metadata, on="variant_id", how="left", validate="many_to_one"
    )
    priority_pairs["priority_variant_gene_score"] = (
        priority_pairs["max_PIP"]
        * priority_pairs["priority_motif_effect"]
        * priority_pairs["ENCODE_rE2G_Extended_Score"]
    )
    evidence_order = {
        "CRISPR_positive_and_GTEx_same_gene": 0,
        "CRISPR_positive": 1,
        "GTEx_same_gene_PIP_ge_0.5": 2,
        "GTEx_same_gene_PIP_ge_0.1": 3,
        "GTEx_same_gene_low_PIP": 4,
        "external_assay_coverage_other_gene_only": 5,
        "no_external_assay_coverage": 6,
        "CRISPR_powered_negative_GTEx_support_conflict": 7,
        "CRISPR_powered_negative": 8,
    }
    annotated["external_evidence_order"] = annotated[
        "external_evidence_class"
    ].map(evidence_order).fillna(9)
    priority_pairs["external_evidence_order"] = priority_pairs[
        "external_evidence_class"
    ].map(evidence_order).fillna(9)
    priority_pairs = priority_pairs.sort_values(
        ["external_evidence_order", "variant_gene_contribution"],
        ascending=[True, False],
    )

    highlighted_keys = pd.DataFrame(HIGHLIGHTED_PAIRS, columns=["variant_id", "TargetGene"])
    highlighted = highlighted_keys.merge(
        annotated, on=["variant_id", "TargetGene"], how="left", validate="one_to_one"
    )
    highlighted = highlighted.merge(
        priority_metadata, on="variant_id", how="left", validate="many_to_one"
    )
    highlighted["priority_variant_gene_score"] = (
        highlighted["max_PIP"]
        * highlighted["priority_motif_effect"]
        * highlighted["ENCODE_rE2G_Extended_Score"]
    )
    missing = highlighted["variant_gene_contribution"].isna()
    if missing.any():
        absent = highlighted.loc[missing, ["variant_id", "TargetGene"]].to_dict("records")
        raise ValueError(f"Highlighted pairs absent from contribution table: {absent}")

    variant_summary = build_variant_summary(annotated)
    annotated = annotated.sort_values(
        ["external_evidence_order", "variant_gene_contribution"],
        ascending=[True, False],
    )

    annotated.to_csv(
        args.out_dir / "variant_motif_gene_CRISPR_GTEx_evidence.csv.gz",
        index=False,
        compression="gzip",
    )
    variant_summary.to_csv(
        args.out_dir / "variant_CRISPR_GTEx_summary.csv", index=False
    )
    priority_pairs.to_csv(
        args.out_dir / "priority_PIP0.5_variant_gene_CRISPR_GTEx.csv", index=False
    )
    highlighted.to_csv(
        args.out_dir / "experimental_shortlist_CRISPR_GTEx.csv", index=False
    )
    crispr_details.sort_values(
        ["variant_id", "chromStart", "measuredGeneSymbol"]
    ).to_csv(args.out_dir / "CRISPR_footprint_overlap_details.csv", index=False)
    gtex_details.sort_values(
        ["variant_id", "gtex_gene", "gtex_pip"], ascending=[True, True, False]
    ).to_csv(
        args.out_dir / "GTEx_allele_matched_details.csv.gz",
        index=False,
        compression="gzip",
    )

    with gzip.open(args.gtex, "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        tissue_index = header.index("tissue")
        all_tissues = {line.rstrip("\n").split("\t")[tissue_index] for line in handle}

    summary = {
        "input_variant_gene_pairs": len(annotated),
        "input_variants": len(variants),
        "priority_variants": len(priority_variant_ids),
        "crispr_total_pairs": len(crispr),
        "crispr_regulated_positives": int(as_bool(crispr["Regulated"]).sum()),
        "crispr_negative_pairs": int((~as_bool(crispr["Regulated"])).sum()),
        "crispr_footprint_overlap_variants": int(
            crispr_details["variant_id"].nunique() if not crispr_details.empty else 0
        ),
        "crispr_same_gene_tested_pairs": int(annotated["crispr_same_gene_tested"].sum()),
        "crispr_positive_pairs": int(
            (annotated["crispr_same_gene_status"] == "positive").sum()
        ),
        "crispr_powered_negative_pairs": int(
            (annotated["crispr_same_gene_status"] == "powered_negative").sum()
        ),
        "gtex_file_tissue_count": len(all_tissues),
        "gtex_file_tissues": sorted(all_tissues),
        "gtex_allele_matched_variants": int(
            gtex_details["variant_id"].nunique() if not gtex_details.empty else 0
        ),
        "gtex_same_gene_pairs": int(annotated["gtex_same_gene_match"].sum()),
        "gtex_same_gene_pairs_pip_ge_0.1": int(
            (annotated["gtex_same_gene_max_pip"] >= args.gtex_moderate_pip).sum()
        ),
        "gtex_same_gene_pairs_pip_ge_0.5": int(
            (annotated["gtex_same_gene_max_pip"] >= args.gtex_strong_pip).sum()
        ),
        "gtex_same_gene_whole_blood_pairs": int(
            annotated["gtex_same_gene_whole_blood_pip"].notna().sum()
        ),
        "thresholds": {
            "crispr_power_at_effect_size_20": args.crispr_power_threshold,
            "gtex_moderate_pip": args.gtex_moderate_pip,
            "gtex_strong_pip": args.gtex_strong_pip,
        },
        "inputs": {
            "variant_gene_contributions": str(args.variant_gene_contributions),
            "motif_changes": str(args.motif_changes),
            "priority_motifs": str(args.priority_motifs),
            "crispr": str(args.crispr),
            "gtex": str(args.gtex),
        },
    }
    (args.out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    write_report(
        args.out_dir / "report.md",
        annotated,
        variants,
        highlighted,
        priority_variant_ids,
        crispr,
        crispr_details,
        gtex_details,
        len(all_tissues),
        args,
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
