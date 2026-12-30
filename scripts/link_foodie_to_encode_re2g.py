#!/usr/bin/env python3
"""Link FOODIE footprints and their variants to ENCODE-rE2G target genes.

The script reports both footprint-level overlap and stricter direct variant-level
overlap with ENCODE-rE2G regulatory elements. It retains every thresholded link
and also writes a convenience table containing the highest-scoring gene per
variant.
"""

import argparse
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path

import pandas as pd


RE2G_ACCESSION = "ENCFF269DKY"
RE2G_ANNOTATION = "ENCSR621BIJ"


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--footprint-bed", required=True, type=Path)
    parser.add_argument("--variant-footprint-bed", required=True, type=Path)
    parser.add_argument("--variant-summary", type=Path)
    parser.add_argument(
        "--priority-variants",
        type=Path,
        help="Optional priority variant/motif CSV to annotate with rE2G targets",
    )
    parser.add_argument("--re2g-links", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument(
        "--prefix",
        default="K562_new_FOODIE",
        help="Output filename prefix (default: K562_new_FOODIE)",
    )
    return parser.parse_args()


def md5sum(path):
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_re2g_links(path):
    columns = pd.read_csv(path, sep="\t", nrows=0).columns.tolist()
    required = [
        "#chr",
        "start",
        "end",
        "name",
        "class",
        "TargetGene",
        "TargetGeneEnsemblID",
        "TargetGeneTSS",
        "isSelfPromoter",
        "CellType",
        "distanceToTSS.Feature",
        "Score",
    ]
    missing = [column for column in required if column not in columns]
    if missing:
        raise ValueError(f"Missing required rE2G columns: {missing}")

    optional = [
        "activity_enh.Feature",
        "3DContact.Feature",
        "ABCScore.Feature",
        "normalizedDNase_enh.Feature",
        "normalizedH3K27ac_enh.Feature",
        "normalizedEP300_enh.Feature",
    ]
    usecols = required + [column for column in optional if column in columns]
    links = pd.read_csv(path, sep="\t", usecols=usecols)
    links = links.rename(
        columns={
            "#chr": "re2g_chr",
            "start": "re2g_start",
            "end": "re2g_end",
            "name": "re2g_element",
            "class": "re2g_class",
            "distanceToTSS.Feature": "distance_to_tss",
            "Score": "ENCODE_rE2G_Extended_Score",
            "ABCScore.Feature": "ABC_Score_Feature",
        }
    )
    links = links.drop_duplicates(
        [
            "re2g_chr",
            "re2g_start",
            "re2g_end",
            "TargetGeneEnsemblID",
            "TargetGeneTSS",
        ]
    ).reset_index(drop=True)
    return links


def load_footprints(path):
    frame = pd.read_csv(
        path,
        sep="\t",
        header=None,
        usecols=[0, 1, 2, 3],
        names=["footprint_chr", "footprint_start", "footprint_end", "foodie_id"],
    )
    if frame["foodie_id"].duplicated().any():
        raise ValueError("Footprint BED contains duplicate foodie_id values")
    return frame


def load_variants(path):
    return pd.read_csv(
        path,
        sep="\t",
        header=None,
        usecols=[0, 1, 2, 3, 4],
        names=["variant_chr", "variant_start", "variant_end", "variant_id", "foodie_id"],
    ).drop_duplicates()


def add_element_ids(links):
    element_columns = [
        "re2g_chr",
        "re2g_start",
        "re2g_end",
        "re2g_element",
        "re2g_class",
    ]
    elements = links[element_columns].drop_duplicates().reset_index(drop=True)
    elements["re2g_element_id"] = [f"re2g_{index}" for index in elements.index]
    links = links.merge(elements, on=element_columns, how="left", validate="many_to_one")
    return links, elements


def bedtools_overlap(a_path, a_columns, elements, temporary_directory):
    element_bed = temporary_directory / "re2g_elements.bed"
    overlap_path = temporary_directory / f"{Path(a_path).stem}.re2g_overlap.tsv"
    elements[
        ["re2g_chr", "re2g_start", "re2g_end", "re2g_element_id"]
    ].to_csv(element_bed, sep="\t", header=False, index=False)

    command = [
        "bedtools",
        "intersect",
        "-a",
        str(a_path),
        "-b",
        str(element_bed),
        "-wa",
        "-wb",
    ]
    with overlap_path.open("w") as output_handle:
        subprocess.run(command, check=True, stdout=output_handle)

    output_columns = a_columns + [
        "overlap_re2g_chr",
        "overlap_re2g_start",
        "overlap_re2g_end",
        "re2g_element_id",
    ]
    if overlap_path.stat().st_size == 0:
        return pd.DataFrame(columns=output_columns)
    return pd.read_csv(overlap_path, sep="\t", header=None, names=output_columns)


def add_variant_annotations(frame, summary_path):
    if not summary_path:
        return frame
    annotations = pd.read_csv(summary_path)
    if "SNP" not in annotations.columns:
        raise ValueError("Variant summary must contain an SNP column")
    annotation_columns = [
        "SNP",
        "top_trait",
        "max_PIP",
        "traits",
        "trait_PIPs",
        "top_traits",
        "A1",
        "A2",
        "freq",
    ]
    annotation_columns = [
        column for column in annotation_columns if column in annotations.columns
    ]
    annotations = annotations[annotation_columns].drop_duplicates("SNP")
    return frame.merge(
        annotations,
        left_on="variant_id",
        right_on="SNP",
        how="left",
        validate="many_to_one",
    ).drop(columns=["SNP"], errors="ignore")


def select_top_gene(frame):
    if frame.empty:
        return frame.copy()
    ranked = frame.assign(abs_distance=frame["distance_to_tss"].abs()).sort_values(
        [
            "variant_id",
            "ENCODE_rE2G_Extended_Score",
            "abs_distance",
            "TargetGene",
        ],
        ascending=[True, False, True, True],
    )
    return ranked.drop_duplicates("variant_id").drop(columns="abs_distance")


def write_report(path, summary):
    priority_text = ""
    if "priority_variants" in summary:
        priority_text = (
            f"- Priority motif-altering variants: {summary['priority_variants']:,}\n"
            "- Priority variants with a direct rE2G link: "
            f"{summary['priority_variants_with_direct_link']:,}\n"
        )
    text = f"""# K562 new FOODIE to ENCODE-rE2G Extended links

## Provenance

- ENCODE annotation: `{summary['re2g_annotation']}`
- ENCODE file: `{summary['re2g_accession']}`
- Assembly: GRCh38
- Local MD5: `{summary['re2g_md5']}`
- Model output: thresholded K562 ENCODE-rE2G Extended links

## Results

- New FOODIE footprints: {summary['total_footprints']:,}
- Footprints overlapping an rE2G element: {summary['footprints_overlapping_re2g']:,}
- Footprint-to-gene links: {summary['footprint_gene_links']:,}
- Fine-mapped variants in the footprints: {summary['total_variants']:,}
- Variants directly overlapping an rE2G element: {summary['variants_directly_overlapping_re2g']:,}
- Direct variant-to-gene links: {summary['direct_variant_gene_links']:,}
- Variants linked through footprint overlap: {summary['variants_linked_via_footprint']:,}
- Variants linked only through footprint overlap, not direct overlap: {summary['variants_footprint_only']:,}
- Directly linked target genes: {summary['direct_target_genes']:,}
{priority_text}

The all-links tables retain every thresholded rE2G prediction. The top-gene table
is a convenience view ranked first by ENCODE-rE2G Extended `Score`, then by
absolute distance to the target TSS. Direct variant overlap is the preferred
variant-to-gene evidence; footprint-only propagation is reported separately.
"""
    path.write_text(text)


def main():
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    footprints = load_footprints(args.footprint_bed)
    variants = load_variants(args.variant_footprint_bed)
    links = load_re2g_links(args.re2g_links)
    links, elements = add_element_ids(links)

    with tempfile.TemporaryDirectory(prefix="foodie_re2g_") as temp_name:
        temporary_directory = Path(temp_name)
        footprint_overlaps = bedtools_overlap(
            args.footprint_bed,
            ["footprint_chr", "footprint_start", "footprint_end", "foodie_id"],
            elements,
            temporary_directory,
        )
        variant_overlaps = bedtools_overlap(
            args.variant_footprint_bed,
            ["variant_chr", "variant_start", "variant_end", "variant_id", "foodie_id"],
            elements,
            temporary_directory,
        )

    link_columns = links.columns.tolist()
    footprint_gene = footprint_overlaps.merge(
        links[link_columns], on="re2g_element_id", how="inner", validate="many_to_many"
    ).drop(columns=["overlap_re2g_chr", "overlap_re2g_start", "overlap_re2g_end"])
    direct_variant_gene = variant_overlaps.merge(
        links[link_columns], on="re2g_element_id", how="inner", validate="many_to_many"
    ).drop(columns=["overlap_re2g_chr", "overlap_re2g_start", "overlap_re2g_end"])

    via_footprint_gene = variants.merge(
        footprint_gene.drop(
            columns=["footprint_chr", "footprint_start", "footprint_end"],
            errors="ignore",
        ),
        on="foodie_id",
        how="inner",
        validate="many_to_many",
    )
    direct_variant_gene = add_variant_annotations(
        direct_variant_gene, args.variant_summary
    )
    via_footprint_gene = add_variant_annotations(
        via_footprint_gene, args.variant_summary
    )
    top_variant_gene = select_top_gene(direct_variant_gene)

    footprint_output = (
        args.out_dir
        / f"{args.prefix}_footprint_to_ENCODE_rE2G_Extended_all.csv.gz"
    )
    direct_output = (
        args.out_dir
        / f"{args.prefix}_variant_to_ENCODE_rE2G_Extended_direct_all.csv.gz"
    )
    via_footprint_output = (
        args.out_dir
        / f"{args.prefix}_variant_to_ENCODE_rE2G_Extended_via_footprint_all.csv.gz"
    )
    top_output = (
        args.out_dir
        / f"{args.prefix}_variant_to_ENCODE_rE2G_Extended_direct_top.csv"
    )
    unlinked_output = (
        args.out_dir / f"{args.prefix}_variants_without_direct_ENCODE_rE2G_link.csv"
    )

    footprint_gene.to_csv(footprint_output, index=False)
    direct_variant_gene.to_csv(direct_output, index=False)
    via_footprint_gene.to_csv(via_footprint_output, index=False)
    top_variant_gene.to_csv(top_output, index=False)

    linked_ids = set(direct_variant_gene["variant_id"])
    unlinked = variants[~variants["variant_id"].isin(linked_ids)].copy()
    unlinked = add_variant_annotations(unlinked, args.variant_summary)
    unlinked.to_csv(unlinked_output, index=False)

    direct_ids = set(direct_variant_gene["variant_id"])
    via_footprint_ids = set(via_footprint_gene["variant_id"])
    priority_summary = {}
    priority_outputs = {}
    if args.priority_variants:
        priority = pd.read_csv(args.priority_variants)
        if "rsID" not in priority.columns:
            raise ValueError("Priority variant file must contain an rsID column")
        priority_link_columns = [
            "variant_id",
            "foodie_id",
            "re2g_element",
            "re2g_class",
            "TargetGene",
            "TargetGeneEnsemblID",
            "TargetGeneTSS",
            "isSelfPromoter",
            "distance_to_tss",
            "ABC_Score_Feature",
            "ENCODE_rE2G_Extended_Score",
        ]
        priority_link_columns = [
            column for column in priority_link_columns if column in direct_variant_gene.columns
        ]
        merge_keys_left = ["rsID"]
        merge_keys_right = ["variant_id"]
        if "foodie_id" in priority.columns:
            merge_keys_left.append("foodie_id")
            merge_keys_right.append("foodie_id")
        priority_all = priority.merge(
            direct_variant_gene[priority_link_columns],
            left_on=merge_keys_left,
            right_on=merge_keys_right,
            how="left",
            validate="one_to_many",
        )
        priority_top = priority.merge(
            top_variant_gene[priority_link_columns],
            left_on=merge_keys_left,
            right_on=merge_keys_right,
            how="left",
            validate="one_to_one",
        )
        priority_all_output = (
            args.out_dir
            / f"{args.prefix}_priority_variants_ENCODE_rE2G_Extended_all_targets.csv"
        )
        priority_top_output = (
            args.out_dir
            / f"{args.prefix}_priority_variants_ENCODE_rE2G_Extended_top_target.csv"
        )
        priority_all.to_csv(priority_all_output, index=False)
        priority_top.to_csv(priority_top_output, index=False)
        priority_ids = set(priority["rsID"])
        linked_priority_ids = priority_ids.intersection(direct_ids)
        priority_summary = {
            "priority_variants": len(priority_ids),
            "priority_variants_with_direct_link": len(linked_priority_ids),
        }
        priority_outputs = {
            "priority_all_targets": str(priority_all_output),
            "priority_top_target": str(priority_top_output),
        }

    summary = {
        "re2g_annotation": RE2G_ANNOTATION,
        "re2g_accession": RE2G_ACCESSION,
        "re2g_md5": md5sum(args.re2g_links),
        "re2g_thresholded_links": int(len(links)),
        "re2g_unique_elements": int(len(elements)),
        "re2g_score_min": float(links["ENCODE_rE2G_Extended_Score"].min()),
        "re2g_score_max": float(links["ENCODE_rE2G_Extended_Score"].max()),
        "total_footprints": int(len(footprints)),
        "footprints_overlapping_re2g": int(footprint_gene["foodie_id"].nunique()),
        "footprint_gene_links": int(len(footprint_gene)),
        "footprint_target_genes": int(footprint_gene["TargetGene"].nunique()),
        "total_variants": int(variants["variant_id"].nunique()),
        "variants_directly_overlapping_re2g": int(len(direct_ids)),
        "direct_variant_gene_links": int(len(direct_variant_gene)),
        "direct_target_genes": int(direct_variant_gene["TargetGene"].nunique()),
        "variants_linked_via_footprint": int(len(via_footprint_ids)),
        "variants_footprint_only": int(len(via_footprint_ids - direct_ids)),
        "variants_without_direct_link": int(unlinked["variant_id"].nunique()),
        **priority_summary,
        "outputs": {
            "footprint_all": str(footprint_output),
            "variant_direct_all": str(direct_output),
            "variant_via_footprint_all": str(via_footprint_output),
            "variant_direct_top": str(top_output),
            "variants_without_direct_link": str(unlinked_output),
            **priority_outputs,
        },
    }
    summary_path = args.out_dir / f"{args.prefix}_ENCODE_rE2G_Extended_summary.json"
    report_path = args.out_dir / f"{args.prefix}_ENCODE_rE2G_Extended_report.md"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    write_report(report_path, summary)

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
