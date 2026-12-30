#!/usr/bin/env python3
"""Summarize fine-mapped variants and motif changes in new K562 footprints."""

import argparse
import json
import re
import subprocess
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


CHANGE_COLORS = {
    "Create": "#2ca02c",
    "Increase": "#7fbf7b",
    "Decrease": "#ef8a62",
    "Disrupt": "#b2182b",
}


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--overlap-dir", required=True, type=Path)
    parser.add_argument("--variant-bed", required=True, type=Path)
    parser.add_argument("--jaspar", required=True, type=Path)
    parser.add_argument("--h14core", required=True, type=Path)
    parser.add_argument("--ref-fasta", required=True, type=Path)
    parser.add_argument("--chip-bed", required=True, type=Path)
    parser.add_argument("--expression", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    return parser.parse_args()


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def normalize_tf_name(tf_name):
    name = str(tf_name).upper()
    match = re.fullmatch(r"ZN(\d+)", name)
    if match:
        return f"ZNF{match.group(1)}"
    return name


def tf_components(tf_name):
    return [normalize_tf_name(value) for value in str(tf_name).split("::")]


def read_overlap_tables(overlap_dir):
    footprint_label = overlap_dir.name
    suffix = f"_{footprint_label}.csv"
    frames = []
    for path in sorted(overlap_dir.glob("*.csv")):
        trait = path.name.removesuffix(suffix)
        frame = pd.read_csv(path)
        if "SNP" not in frame.columns and frame.columns[0].startswith("Unnamed"):
            frame = frame.rename(columns={frame.columns[0]: "SNP"})
        frame["trait"] = trait
        frames.append(frame)
    if not frames:
        raise FileNotFoundError(f"No per-trait CSV files in {overlap_dir}")
    return pd.concat(frames, ignore_index=True)


def read_fasta_headers(path):
    records = {}
    with path.open() as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            sequence_name = line[1:].strip()
            rsid, locus, footprint = sequence_name.split("|")
            chrom, position, ref, alt = locus.split(":")
            records[rsid] = {
                "harmonized_chromosome": chrom,
                "harmonized_position": int(position),
                "reference_allele": ref,
                "alternate_allele": alt,
                "footprint_region": footprint,
            }
    return pd.DataFrame.from_dict(records, orient="index").rename_axis("SNP")


def make_variant_summary(overlap, allele_records):
    overlap = overlap.copy()
    overlap["PIP"] = pd.to_numeric(overlap["PIP"], errors="coerce")
    ranked = overlap.sort_values("PIP", ascending=False)
    base_columns = [
        "SNP",
        "Chromosome",
        "Start",
        "End",
        "A1",
        "A2",
        "freq",
        "footprint_region",
        "trait",
        "PIP",
        "PEP",
        "PEP_cs",
        "CS_id",
    ]
    summary = ranked[base_columns].drop_duplicates("SNP").set_index("SNP")
    summary = summary.rename(
        columns={
            "trait": "top_trait",
            "PIP": "max_PIP",
            "PEP": "PEP_at_max_PIP",
            "PEP_cs": "PEP_cs_at_max_PIP",
            "CS_id": "CS_id_at_max_PIP",
        }
    )

    traits = overlap.groupby("SNP")["trait"].agg(
        lambda values: ";".join(sorted(set(values)))
    )
    trait_pips = overlap.sort_values(["SNP", "PIP"], ascending=[True, False]).groupby(
        "SNP"
    ).apply(
        lambda frame: ";".join(
            f"{row.trait}:{row.PIP:.6g}" for row in frame.itertuples()
        ),
        include_groups=False,
    )
    summary["traits"] = traits
    summary["trait_PIPs"] = trait_pips
    max_pip_by_snp = overlap.groupby("SNP")["PIP"].max()
    top_trait_rows = overlap[
        np.isclose(overlap["PIP"], overlap["SNP"].map(max_pip_by_snp))
    ]
    summary["top_traits"] = top_trait_rows.groupby("SNP")["trait"].agg(
        lambda values: ";".join(sorted(set(values)))
    )
    summary = summary.join(allele_records, how="left", rsuffix="_fasta")

    def orientation(row):
        ref = str(row["reference_allele"])
        a1 = str(row["A1"]).upper()
        a2 = str(row["A2"]).upper()
        if ref in {a1, a2}:
            return "forward"
        if ref in {reverse_complement(a1), reverse_complement(a2)}:
            return "reverse-complemented"
        return "unresolved"

    summary["allele_orientation"] = summary.apply(orientation, axis=1)
    return summary.reset_index()


def load_chip_overlaps(variant_bed, chip_bed):
    with chip_bed.open() as handle:
        has_header = handle.readline().startswith("Chromosome\t")
    arguments = [
        "bedtools",
        "intersect",
        "-a",
        str(variant_bed),
        "-b",
        "stdin" if has_header else str(chip_bed),
        "-wa",
        "-wb",
    ]
    if has_header:
        source = subprocess.Popen(
            ["tail", "-n", "+2", str(chip_bed)],
            stdout=subprocess.PIPE,
            text=True,
        )
        completed = subprocess.run(
            arguments,
            stdin=source.stdout,
            capture_output=True,
            check=True,
            text=True,
        )
        source.stdout.close()
        if source.wait() != 0:
            raise RuntimeError(f"Could not stream headerless ChIP records from {chip_bed}")
    else:
        completed = subprocess.run(
            arguments,
            capture_output=True,
            check=True,
            text=True,
        )
    mapping = {}
    for line in completed.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) < 9:
            continue
        mapping.setdefault(fields[3], set()).add(normalize_tf_name(fields[8]))
    return mapping


def load_expression(path):
    expression = pd.read_csv(path, sep="\t", usecols=["gene_name", "tpm"])
    expression["gene_name"] = expression["gene_name"].str.upper()
    return expression.groupby("gene_name")["tpm"].sum().to_dict()


def prepare_motif_calls(path, database, variants, chip_mapping, expression):
    calls = pd.read_csv(path)
    calls["motif_database"] = database
    calls["normalized_TF"] = calls["TF"].map(normalize_tf_name)
    ref_p = calls["p-value_ref"].fillna(1.0).clip(lower=1e-300)
    alt_p = calls["p-value_alt"].fillna(1.0).clip(lower=1e-300)
    calls["alt_minus_ref_log10_strength"] = np.log10(ref_p / alt_p)
    calls["effect_magnitude"] = calls["alt_minus_ref_log10_strength"].abs()
    calls["motif_id"] = calls["motif_id_ref"].fillna(calls["motif_id_alt"])
    calls["motif_id"] = calls["motif_id"].str[:-1]

    chip_components = []
    expression_values = []
    for row in calls.itertuples():
        components = tf_components(row.TF)
        locus_tfs = chip_mapping.get(row.rsID, set())
        supported = sorted(set(components).intersection(locus_tfs))
        chip_components.append(";".join(supported))
        component_expression = [expression.get(component, 0.0) for component in components]
        expression_values.append(min(component_expression) if component_expression else 0.0)
    calls["K562_ChIP_supported_components"] = chip_components
    calls["K562_ChIP_support"] = calls["K562_ChIP_supported_components"].ne("")
    calls["K562_TF_expression_TPM"] = expression_values
    calls = calls.merge(variants, left_on="rsID", right_on="SNP", how="left")
    return calls


def add_h14_confirmation(jaspar, h14core):
    changed_h14 = h14core[h14core["TF_change"] != "Unchange"]
    h14_pairs = set(zip(changed_h14["rsID"], changed_h14["normalized_TF"]))

    def confirmed(row):
        return any((row.rsID, component) in h14_pairs for component in tf_components(row.TF))

    jaspar = jaspar.copy()
    jaspar["H14CORE_confirmation"] = jaspar.apply(confirmed, axis=1)
    return jaspar


def make_trait_summary(overlap):
    records = []
    for trait, frame in overlap.groupby("trait"):
        records.append(
            {
                "trait": trait,
                "trait_variant_rows": len(frame),
                "unique_variants": frame["SNP"].nunique(),
                "PIP_ge_0.5": frame.loc[frame["PIP"] >= 0.5, "SNP"].nunique(),
                "PIP_ge_0.7": frame.loc[frame["PIP"] >= 0.7, "SNP"].nunique(),
                "PIP_ge_0.9": frame.loc[frame["PIP"] >= 0.9, "SNP"].nunique(),
            }
        )
    return pd.DataFrame(records).sort_values("unique_variants", ascending=False)


def make_priority_table(jaspar):
    candidates = jaspar[
        (jaspar["TF_change"] != "Unchange")
        & jaspar["K562_ChIP_support"]
        & (jaspar["K562_TF_expression_TPM"] >= 1.0)
    ].copy()
    candidates["priority_score"] = candidates["max_PIP"] * candidates[
        "effect_magnitude"
    ].clip(upper=10)
    candidates = candidates.sort_values(
        ["max_PIP", "H14CORE_confirmation", "effect_magnitude"],
        ascending=[False, False, False],
    )
    return candidates.drop_duplicates("rsID").reset_index(drop=True)


def make_plot(trait_summary, priority, output_png, output_pdf):
    plt.rcParams.update(
        {"font.size": 10, "axes.spines.top": False, "axes.spines.right": False}
    )
    figure, axes = plt.subplots(1, 2, figsize=(15, 7.5), gridspec_kw={"width_ratios": [1, 1.6]})

    trait_plot = trait_summary.sort_values("unique_variants")
    y = np.arange(len(trait_plot))
    axes[0].barh(y, trait_plot["unique_variants"], color="#6baed6", label="PIP > 0.1")
    axes[0].barh(y, trait_plot["PIP_ge_0.7"], color="#08519c", label="PIP ≥ 0.7")
    axes[0].set_yticks(y, trait_plot["trait"])
    axes[0].set_xlabel("Fine-mapped variants in new footprints")
    axes[0].set_title("Overlap by blood trait")
    axes[0].legend(frameon=False, loc="lower right")
    axes[0].grid(axis="x", alpha=0.25)

    top = priority.head(20).iloc[::-1].copy()
    labels = [
        f"{row.rsID} — {row.TF}  (PIP {row.max_PIP:.2f})"
        for row in top.itertuples()
    ]
    values = top["alt_minus_ref_log10_strength"].to_numpy()
    colors = [CHANGE_COLORS.get(value, "#777777") for value in top["TF_change"]]
    axes[1].barh(np.arange(len(top)), values, color=colors)
    axes[1].axvline(0, color="#444444", linewidth=0.8)
    axes[1].set_yticks(np.arange(len(top)), labels)
    axes[1].set_xlabel("ALT − REF motif strength, log10 scale")
    axes[1].set_title("Priority JASPAR candidates with matched K562 ChIP support")
    axes[1].grid(axis="x", alpha=0.25)

    figure.suptitle("Fine-mapped blood-trait variants in new K562 FOODIE footprints", fontsize=16)
    figure.tight_layout()
    figure.savefig(output_png, dpi=300, bbox_inches="tight")
    figure.savefig(output_pdf, bbox_inches="tight")
    plt.close(figure)


def format_markdown_table(frame):
    columns = [
        "rsID",
        "top_traits",
        "max_PIP",
        "reference_allele",
        "alternate_allele",
        "TF",
        "TF_change",
        "alt_minus_ref_log10_strength",
        "H14CORE_confirmation",
    ]
    display = frame[columns].head(15).copy()
    display["max_PIP"] = display["max_PIP"].map(lambda value: f"{value:.3f}")
    display["alt_minus_ref_log10_strength"] = display[
        "alt_minus_ref_log10_strength"
    ].map(lambda value: f"{value:.2f}")
    display = display.rename(
        columns={
            "rsID": "Variant",
            "top_traits": "Trait(s)",
            "max_PIP": "PIP",
            "reference_allele": "REF",
            "alternate_allele": "ALT",
            "TF_change": "Change",
            "alt_minus_ref_log10_strength": "ALT−REF",
            "H14CORE_confirmation": "H14 confirms",
        }
    )
    return display.to_markdown(index=False)


def main():
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    overlap = read_overlap_tables(args.overlap_dir)
    allele_records = read_fasta_headers(args.ref_fasta)
    variants = make_variant_summary(overlap, allele_records)
    chip_mapping = load_chip_overlaps(args.variant_bed, args.chip_bed)
    expression = load_expression(args.expression)

    jaspar = prepare_motif_calls(
        args.jaspar, "JASPAR2026", variants, chip_mapping, expression
    )
    h14core = prepare_motif_calls(
        args.h14core, "H14CORE", variants, chip_mapping, expression
    )
    jaspar = add_h14_confirmation(jaspar, h14core)
    h14core["H14CORE_confirmation"] = True
    all_calls = pd.concat([jaspar, h14core], ignore_index=True, sort=False)
    altered = all_calls[all_calls["TF_change"] != "Unchange"].copy()

    trait_summary = make_trait_summary(overlap)
    priority = make_priority_table(jaspar)
    high_priority = priority[priority["max_PIP"] >= 0.5].copy()

    variants.to_csv(args.out_dir / "fine_mapped_variants_in_new_k562_foodie.csv", index=False)
    trait_summary.to_csv(args.out_dir / "overlap_summary_by_trait.csv", index=False)
    altered.to_csv(args.out_dir / "motif_changes_all.csv", index=False)
    priority.to_csv(args.out_dir / "priority_variant_motif_candidates.csv", index=False)
    high_priority.to_csv(
        args.out_dir / "priority_variant_motif_candidates_PIP0.5.csv", index=False
    )

    plot_png = args.out_dir / "K562_new_FOODIE_finemap_motif_summary.png"
    plot_pdf = args.out_dir / "K562_new_FOODIE_finemap_motif_summary.pdf"
    make_plot(trait_summary, priority, plot_png, plot_pdf)

    summary = {
        "footprints": 61112,
        "credible_set_unique_variants_with_hg38_coordinates": 69895,
        "overlapping_unique_variants": int(variants["SNP"].nunique()),
        "overlapping_trait_variant_rows": int(len(overlap)),
        "variants_with_max_PIP_ge_0.5": int((variants["max_PIP"] >= 0.5).sum()),
        "variants_with_max_PIP_ge_0.7": int((variants["max_PIP"] >= 0.7).sum()),
        "variants_with_max_PIP_ge_0.9": int((variants["max_PIP"] >= 0.9).sum()),
        "JASPAR2026_altered_variant_TF_pairs": int(
            (jaspar["TF_change"] != "Unchange").sum()
        ),
        "JASPAR2026_variants_with_altered_motif": int(
            jaspar.loc[jaspar["TF_change"] != "Unchange", "rsID"].nunique()
        ),
        "H14CORE_altered_variant_TF_pairs": int(
            (h14core["TF_change"] != "Unchange").sum()
        ),
        "H14CORE_variants_with_altered_motif": int(
            h14core.loc[h14core["TF_change"] != "Unchange", "rsID"].nunique()
        ),
        "JASPAR2026_changed_pairs_with_matched_K562_ChIP": int(
            ((jaspar["TF_change"] != "Unchange") & jaspar["K562_ChIP_support"]).sum()
        ),
        "priority_variants_with_PIP_ge_0.5": int(len(high_priority)),
    }
    (args.out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    report = f"""# Fine-mapped variants in new K562 FOODIE footprints

## Summary

- {summary['overlapping_unique_variants']:,} unique fine-mapped variants overlap the 61,112 new K562 FOODIE footprints.
- {summary['variants_with_max_PIP_ge_0.5']:,}, {summary['variants_with_max_PIP_ge_0.7']:,}, and {summary['variants_with_max_PIP_ge_0.9']:,} variants have maximum PIP ≥0.5, ≥0.7, and ≥0.9, respectively.
- JASPAR 2026 identifies {summary['JASPAR2026_altered_variant_TF_pairs']:,} altered variant–TF pairs across {summary['JASPAR2026_variants_with_altered_motif']:,} variants.
- H14CORE identifies {summary['H14CORE_altered_variant_TF_pairs']:,} altered variant–motif pairs across {summary['H14CORE_variants_with_altered_motif']:,} variants.
- {summary['JASPAR2026_changed_pairs_with_matched_K562_ChIP']:,} altered JASPAR pairs have TF-matched K562 ChIP-seq support at the variant locus.

## Priority candidates

Candidates below have a changed JASPAR motif, TF-matched K562 ChIP-seq overlap, and K562 TF expression ≥1 TPM. One strongest supported motif is retained per variant.

{format_markdown_table(priority)}

Positive ALT−REF values indicate stronger predicted binding for the alternate allele; negative values indicate weaker binding. Create/disrupt calls cross the FIMO p<1e-4 detection threshold.

## Method

Variants came from the 15 erythroid credible-set files (PIP >0.1, hg38). Reference and alternate alleles were harmonized against hg38, including reverse-complement detection. Motifs were scanned over each exact footprint plus 30 bp flanks; only motif instances spanning the variant were retained. JASPAR 2026 vertebrate non-redundant motifs are primary, H14CORE is a cross-library check, and direct support requires an overlapping K562 ChIP peak for the same TF or a component of a dimer motif.

## Interpretation limits

PWM changes predict sequence affinity, not measured allele-specific binding. The clustered K562 ChIP track aggregates experiments and is used as locus/TF support, not as an allelic assay. Related TFs often share similar motifs, so motif-family ambiguity remains even when the sequence effect is strong.
"""
    (args.out_dir / "report.md").write_text(report)
    print(json.dumps(summary, indent=2))
    print(f"Wrote report and tables to {args.out_dir}")


if __name__ == "__main__":
    main()
