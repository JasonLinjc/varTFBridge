#!/usr/bin/env python3
"""Run KEGG over-representation analysis for new K562 FOODIE results."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variant-summary", required=True, type=Path)
    parser.add_argument("--priority-variants", required=True, type=Path)
    parser.add_argument("--motif-changes", required=True, type=Path)
    parser.add_argument("--abc-max", required=True, type=Path)
    parser.add_argument("--abc-predictions", required=True, type=Path)
    parser.add_argument("--kegg", required=True, type=Path)
    parser.add_argument("--kegg-medicus", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    return parser.parse_args()


def read_gmt(path):
    gene_sets = {}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            gene_sets[fields[0]] = {gene.upper() for gene in fields[2:] if gene}
    return gene_sets


def load_abc_background(path):
    genes = set()
    for chunk in pd.read_csv(
        path,
        sep="\t",
        usecols=["TargetGene", "TargetGeneIsExpressed"],
        chunksize=500_000,
    ):
        expressed = chunk["TargetGeneIsExpressed"].astype(str).str.lower().eq("true")
        genes.update(chunk.loc[expressed, "TargetGene"].dropna().str.upper())
    return genes


def split_tf_components(values):
    genes = set()
    for value in values.dropna().astype(str):
        genes.update(component for component in value.split(";") if component)
    return genes


def run_ora(foreground, background, gene_sets, analysis_set, database):
    database_universe = set().union(*gene_sets.values())
    universe = {gene.upper() for gene in background}.intersection(database_universe)
    query = {gene.upper() for gene in foreground}.intersection(universe)
    records = []
    for pathway, pathway_genes in gene_sets.items():
        pathway_in_universe = pathway_genes.intersection(universe)
        if len(pathway_in_universe) < 5:
            continue
        overlap = query.intersection(pathway_in_universe)
        if not overlap:
            continue
        p_value = hypergeom.sf(
            len(overlap) - 1,
            len(universe),
            len(pathway_in_universe),
            len(query),
        )
        enrichment = (len(overlap) / len(query)) / (
            len(pathway_in_universe) / len(universe)
        )
        records.append(
            {
                "analysis_set": analysis_set,
                "database": database,
                "pathway": pathway,
                "query_genes_in_database": len(query),
                "background_genes_in_database": len(universe),
                "pathway_genes_in_background": len(pathway_in_universe),
                "overlap_count": len(overlap),
                "overlap_genes": ";".join(sorted(overlap)),
                "enrichment_ratio": enrichment,
                "p_value": p_value,
            }
        )
    result = pd.DataFrame(records)
    if result.empty:
        return result
    result["FDR"] = multipletests(result["p_value"], method="fdr_bh")[1]
    return result.sort_values(["FDR", "p_value", "pathway"]).reset_index(drop=True)


def clean_pathway_name(name):
    for prefix in ("KEGG_MEDICUS_", "KEGG_"):
        if name.startswith(prefix):
            name = name[len(prefix) :]
    return name.replace("_", " ").title()


def plot_results(results, output_png, output_pdf):
    canonical = results[
        (results["database"] == "KEGG_2021_Human")
        & (results["analysis_set"].isin(["ABC targets: PIP >= 0.5", "ABC targets: all altered"]))
    ].copy()
    panels = []
    for analysis_set in ["ABC targets: PIP >= 0.5", "ABC targets: all altered"]:
        subset = canonical[canonical["analysis_set"] == analysis_set]
        significant = subset[subset["FDR"] < 0.1]
        selected = significant.head(12) if not significant.empty else subset.head(12)
        panels.append((analysis_set, selected.iloc[::-1]))

    figure, axes = plt.subplots(1, 2, figsize=(15, 7), constrained_layout=True)
    for axis, (analysis_set, frame) in zip(axes, panels):
        if frame.empty:
            axis.text(0.5, 0.5, "No overlapping KEGG pathways", ha="center", va="center")
            axis.set_axis_off()
            continue
        values = -np.log10(frame["FDR"].clip(lower=1e-300))
        colors = np.where(frame["FDR"] < 0.05, "#b2182b", "#6baed6")
        axis.barh(np.arange(len(frame)), values, color=colors)
        axis.set_yticks(
            np.arange(len(frame)),
            [clean_pathway_name(value) for value in frame["pathway"]],
        )
        axis.axvline(-np.log10(0.05), color="#555555", linestyle="--", linewidth=1)
        axis.set_xlabel("−log10(FDR)")
        axis.set_title(analysis_set)
        axis.grid(axis="x", alpha=0.25)
    figure.suptitle("KEGG enrichment of genes linked to motif-altering K562 variants", fontsize=16)
    figure.savefig(output_png, dpi=300, bbox_inches="tight")
    figure.savefig(output_pdf, bbox_inches="tight")
    plt.close(figure)


def markdown_results(results, analysis_set, database, limit=10):
    subset = results[
        (results["analysis_set"] == analysis_set) & (results["database"] == database)
    ].head(limit)
    if subset.empty:
        return "No pathways overlapped the tested genes."
    display = subset[
        ["pathway", "overlap_count", "overlap_genes", "enrichment_ratio", "p_value", "FDR"]
    ].copy()
    display["pathway"] = display["pathway"].map(clean_pathway_name)
    display["enrichment_ratio"] = display["enrichment_ratio"].map(lambda value: f"{value:.2f}")
    display["p_value"] = display["p_value"].map(lambda value: f"{value:.2g}")
    display["FDR"] = display["FDR"].map(lambda value: f"{value:.2g}")
    display = display.rename(
        columns={
            "pathway": "Pathway",
            "overlap_count": "N genes",
            "overlap_genes": "Genes",
            "enrichment_ratio": "Fold enrichment",
            "p_value": "P",
        }
    )
    return display.to_markdown(index=False)


def markdown_priority_links(priority_links):
    columns = [
        "rsID",
        "top_traits",
        "max_PIP",
        "TF",
        "TF_change",
        "TargetGene",
        "ABC.Score",
        "class",
    ]
    display = priority_links[columns].copy()
    display["max_PIP"] = display["max_PIP"].map(lambda value: f"{value:.3f}")
    display["ABC.Score"] = display["ABC.Score"].map(lambda value: f"{value:.3g}")
    display = display.rename(
        columns={
            "rsID": "Variant",
            "top_traits": "Trait(s)",
            "max_PIP": "PIP",
            "TF_change": "Motif change",
            "TargetGene": "ABC target",
            "ABC.Score": "ABC score",
            "class": "Element class",
        }
    )
    return display.to_markdown(index=False)


def main():
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    variants = pd.read_csv(args.variant_summary)
    priority = pd.read_csv(args.priority_variants)
    motifs = pd.read_csv(args.motif_changes)
    abc = pd.read_csv(args.abc_max)
    abc["TargetGene"] = abc["TargetGene"].str.upper()
    abc_background = load_abc_background(args.abc_predictions)

    variant_pip = variants.set_index("SNP")["max_PIP"]
    abc["max_PIP"] = abc["rsID"].map(variant_pip)
    priority_ids = set(priority["rsID"])

    jaspar_supported = motifs[
        (motifs["motif_database"] == "JASPAR2026")
        & motifs["K562_ChIP_support"].astype(str).str.lower().eq("true")
        & (motifs["K562_TF_expression_TPM"] >= 1.0)
    ]
    affected_tfs = split_tf_components(jaspar_supported["K562_ChIP_supported_components"])
    kegg_2021 = read_gmt(args.kegg)
    kegg_medicus = read_gmt(args.kegg_medicus)
    kegg_universe = set().union(*kegg_2021.values(), *kegg_medicus.values())

    foregrounds = {
        "ABC targets: all altered": (
            set(abc["TargetGene"].dropna()),
            abc_background,
        ),
        "ABC targets: PIP >= 0.5": (
            set(abc.loc[abc["max_PIP"] >= 0.5, "TargetGene"].dropna()),
            abc_background,
        ),
        "ABC targets: priority 13 variants": (
            set(abc.loc[abc["rsID"].isin(priority_ids), "TargetGene"].dropna()),
            abc_background,
        ),
        "Altered TFs with K562 ChIP support": (
            affected_tfs,
            kegg_universe,
        ),
    }

    results = []
    gene_set_rows = []
    for analysis_set, (foreground, background) in foregrounds.items():
        for gene in sorted(foreground):
            gene_set_rows.append({"analysis_set": analysis_set, "gene": gene})
        results.append(
            run_ora(foreground, background, kegg_2021, analysis_set, "KEGG_2021_Human")
        )
        results.append(
            run_ora(
                foreground,
                background,
                kegg_medicus,
                analysis_set,
                "KEGG_MEDICUS_2025.1",
            )
        )
    results = pd.concat([frame for frame in results if not frame.empty], ignore_index=True)
    results = results.sort_values(["analysis_set", "database", "FDR", "p_value"])
    results.to_csv(args.out_dir / "KEGG_enrichment_all.csv", index=False)
    pd.DataFrame(gene_set_rows).to_csv(args.out_dir / "foreground_gene_sets.csv", index=False)
    priority_links = priority.merge(
        abc[["rsID", "TargetGene", "ABC.Score", "class", "distance"]],
        on="rsID",
        how="left",
    ).sort_values("max_PIP", ascending=False)
    priority_links.to_csv(
        args.out_dir / "priority_variants_with_ABC_targets.csv", index=False
    )

    plot_png = args.out_dir / "K562_new_FOODIE_KEGG_enrichment.png"
    plot_pdf = args.out_dir / "K562_new_FOODIE_KEGG_enrichment.pdf"
    plot_results(results, plot_png, plot_pdf)

    summary = {
        "ABC_background_expressed_genes": len(abc_background),
        "ABC_target_genes_all_altered": len(foregrounds["ABC targets: all altered"][0]),
        "ABC_target_genes_PIP_ge_0.5": len(foregrounds["ABC targets: PIP >= 0.5"][0]),
        "ABC_target_genes_priority_13": len(
            foregrounds["ABC targets: priority 13 variants"][0]
        ),
        "altered_TFs_with_K562_ChIP_support": len(affected_tfs),
    }
    for analysis_set in foregrounds:
        for database in ("KEGG_2021_Human", "KEGG_MEDICUS_2025.1"):
            key = f"significant_FDR_0.05::{analysis_set}::{database}"
            subset = results[
                (results["analysis_set"] == analysis_set)
                & (results["database"] == database)
            ]
            summary[key] = int((subset["FDR"] < 0.05).sum())
    medicus_priority = results[
        (results["analysis_set"] == "ABC targets: priority 13 variants")
        & (results["database"] == "KEGG_MEDICUS_2025.1")
        & (results["FDR"] < 0.05)
    ]
    summary["MEDICUS_priority_significant_single_gene_modules"] = int(
        (medicus_priority["overlap_count"] == 1).sum()
    )
    (args.out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    report = f"""# KEGG pathways affected by fine-mapped variants in new K562 FOODIE footprints

## Main conclusion

No canonical KEGG pathway reaches FDR <0.05 in any ABC-linked target-gene analysis. The leading, non-significant themes are transcriptional misregulation in cancer, chronic myeloid leukemia/cell cycle, MAPK signaling, and TNF/NF-κB-related signaling. These should be treated as hypotheses rather than confirmed pathway enrichments.

## Primary analysis: ABC-linked targets with PIP ≥ 0.5

This set contains {summary['ABC_target_genes_PIP_ge_0.5']} unique top ABC-FP target genes. The background is {summary['ABC_background_expressed_genes']:,} expressed genes testable in the K562 ABC-FP map.

{markdown_results(results, 'ABC targets: PIP >= 0.5', 'KEGG_2021_Human')}

## Stringent 13-variant motif + ChIP set

The 13 high-priority variants map to {summary['ABC_target_genes_priority_13']} unique top ABC-FP target genes.

{markdown_priority_links(priority_links)}

The canonical KEGG signal is concentrated in chronic myeloid leukemia and cell-cycle annotations through E2F1, RUNX1, and MCM2, but the best FDR is approximately 0.20.

{markdown_results(results, 'ABC targets: priority 13 variants', 'KEGG_2021_Human')}

## All motif-altering variants

The broader set contains {summary['ABC_target_genes_all_altered']} unique top ABC-FP target genes.

{markdown_results(results, 'ABC targets: all altered', 'KEGG_2021_Human')}

## TF-centric exploratory analysis

There are {summary['altered_TFs_with_K562_ChIP_support']} expressed TF genes whose altered motifs have TF-matched K562 ChIP support. This analysis uses the KEGG gene universe as background and is exploratory.

{markdown_results(results, 'Altered TFs with K562 ChIP support', 'KEGG_2021_Human')}

## Statistical method

Pathways were tested with a one-sided hypergeometric over-representation test and Benjamini–Hochberg correction within each gene-set/database analysis. Canonical results use the local KEGG 2021 Human collection; KEGG MEDICUS 2025.1 results are included in the complete table. An enriched pathway indicates over-representation among linked genes, not proof that every pathway member or pathway activity is altered.

KEGG MEDICUS returns {summary['MEDICUS_priority_significant_single_gene_modules']} FDR-significant modules for the strict set, but every one is supported by only a single query gene (mostly E2F1). These highly overlapping small modules are not considered robust pathway-level findings here.
"""
    (args.out_dir / "report.md").write_text(report)
    print(json.dumps(summary, indent=2))
    print(f"Wrote KEGG results to {args.out_dir}")


if __name__ == "__main__":
    main()
