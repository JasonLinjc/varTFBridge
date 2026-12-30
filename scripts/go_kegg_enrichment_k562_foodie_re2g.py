#!/usr/bin/env python3
"""Run GO and KEGG ORA for K562 FOODIE variants linked by ENCODE-rE2G."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests


PRIORITY_SET = "rE2G all targets: priority 13"


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variant-links", required=True, type=Path)
    parser.add_argument("--top-links", required=True, type=Path)
    parser.add_argument("--motif-changes", required=True, type=Path)
    parser.add_argument("--priority-variants", required=True, type=Path)
    parser.add_argument("--re2g-background", required=True, type=Path)
    parser.add_argument("--go-bp", required=True, type=Path)
    parser.add_argument("--go-mf", required=True, type=Path)
    parser.add_argument("--go-cc", required=True, type=Path)
    parser.add_argument("--kegg", required=True, type=Path)
    parser.add_argument("--kegg-medicus", type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--min-set-size", type=int, default=10)
    parser.add_argument("--max-set-size", type=int, default=500)
    parser.add_argument(
        "--pip-threshold",
        type=float,
        default=0.5,
        help="Minimum max_PIP for the primary motif-altering variant set.",
    )
    return parser.parse_args()


def read_gmt(path):
    gene_sets = {}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            gene_sets[fields[0]] = {
                gene.upper() for gene in fields[2:] if gene.strip()
            }
    return gene_sets


def load_re2g_background(path):
    genes = pd.read_csv(path, sep="\t", usecols=["TargetGene"])["TargetGene"]
    return set(genes.dropna().str.upper())


def run_ora(
    foreground,
    background,
    gene_sets,
    analysis_set,
    database,
    min_set_size,
    max_set_size,
):
    database_universe = set().union(*gene_sets.values())
    universe = {gene.upper() for gene in background}.intersection(database_universe)
    query = {gene.upper() for gene in foreground}.intersection(universe)
    records = []
    for pathway, pathway_genes in gene_sets.items():
        pathway_in_universe = pathway_genes.intersection(universe)
        pathway_size = len(pathway_in_universe)
        if pathway_size < min_set_size or pathway_size > max_set_size:
            continue
        overlap = query.intersection(pathway_in_universe)
        overlap_count = len(overlap)
        p_value = hypergeom.sf(
            overlap_count - 1,
            len(universe),
            pathway_size,
            len(query),
        )
        query_fraction = overlap_count / len(query) if query else 0.0
        background_fraction = pathway_size / len(universe) if universe else np.nan
        enrichment = (
            query_fraction / background_fraction if background_fraction else np.nan
        )
        records.append(
            {
                "analysis_set": analysis_set,
                "database": database,
                "pathway": pathway,
                "query_genes_in_database": len(query),
                "background_genes_in_database": len(universe),
                "pathway_genes_in_background": pathway_size,
                "overlap_count": overlap_count,
                "overlap_genes": ";".join(sorted(overlap)),
                "enrichment_ratio": enrichment,
                "p_value": p_value,
            }
        )
    result = pd.DataFrame(records)
    if result.empty:
        return result, 0
    result["FDR"] = multipletests(result["p_value"], method="fdr_bh")[1]
    tested = len(result)
    result = result[result["overlap_count"] > 0]
    return (
        result.sort_values(["FDR", "p_value", "pathway"]).reset_index(drop=True),
        tested,
    )


def clean_term(name):
    prefixes = (
        "GOBP_",
        "GOMF_",
        "GOCC_",
        "GO_",
        "KEGG_MEDICUS_",
        "KEGG_",
    )
    for prefix in prefixes:
        if name.startswith(prefix):
            name = name[len(prefix) :]
            break
    return name.replace("_", " ").title()


def select_plot_terms(results, analysis_set, database, limit=10):
    subset = results[
        (results["analysis_set"] == analysis_set)
        & (results["database"] == database)
    ]
    significant = subset[subset["FDR"] < 0.05]
    selected = significant.head(limit) if not significant.empty else subset.head(limit)
    return selected.iloc[::-1]


def plot_four_databases(results, analysis_set, title, output_png, output_pdf):
    databases = ["GO_BP_2025", "GO_MF_2025", "GO_CC_2025", "KEGG_2021_Human"]
    panel_titles = [
        "GO Biological Process",
        "GO Molecular Function",
        "GO Cellular Component",
        "KEGG",
    ]
    figure, axes = plt.subplots(2, 2, figsize=(18, 14), constrained_layout=True)
    for axis, database, panel_title in zip(axes.flat, databases, panel_titles):
        frame = select_plot_terms(results, analysis_set, database)
        if frame.empty:
            axis.text(0.5, 0.5, "No overlapping terms", ha="center", va="center")
            axis.set_axis_off()
            continue
        values = frame["enrichment_ratio"]
        colors = np.where(frame["FDR"] < 0.05, "#b2182b", "#6baed6")
        axis.barh(np.arange(len(frame)), values, color=colors)
        labels = [clean_term(term) for term in frame["pathway"]]
        labels = [label if len(label) <= 58 else label[:55] + "..." for label in labels]
        axis.set_yticks(np.arange(len(frame)), labels)
        axis.axvline(1.0, color="#555555", linestyle="--", linewidth=1)
        axis.set_xlabel("Fold enrichment")
        significant_count = int((frame["FDR"] < 0.05).sum())
        axis.set_title(f"{panel_title} ({significant_count} shown with FDR < 0.05)")
        axis.grid(axis="x", alpha=0.25)
    figure.suptitle(title, fontsize=17)
    figure.legend(
        handles=[
            Patch(facecolor="#b2182b", label="BH FDR < 0.05"),
            Patch(facecolor="#6baed6", label="BH FDR ≥ 0.05"),
        ],
        loc="lower center",
        ncol=2,
        frameon=False,
    )
    figure.savefig(output_png, dpi=300, bbox_inches="tight")
    figure.savefig(output_pdf, bbox_inches="tight")
    plt.close(figure)


def markdown_table(results, analysis_set, database, limit=10):
    subset = results[
        (results["analysis_set"] == analysis_set)
        & (results["database"] == database)
    ].head(limit)
    if subset.empty:
        return "No terms contain genes from this foreground set."
    display = subset[
        [
            "pathway",
            "overlap_count",
            "supporting_variant_count",
            "overlap_genes",
            "supporting_variants",
            "enrichment_ratio",
            "p_value",
            "FDR",
        ]
    ].copy()
    display["pathway"] = display["pathway"].map(clean_term)
    display["enrichment_ratio"] = display["enrichment_ratio"].map(
        lambda value: f"{value:.2f}"
    )
    display["p_value"] = display["p_value"].map(lambda value: f"{value:.3g}")
    display["FDR"] = display["FDR"].map(lambda value: f"{value:.3g}")
    display = display.rename(
        columns={
            "pathway": "Term",
            "overlap_count": "N genes",
            "supporting_variant_count": "N variants",
            "overlap_genes": "Genes",
            "supporting_variants": "Variants",
            "enrichment_ratio": "Fold enrichment",
            "p_value": "P",
        }
    )
    return display.to_markdown(index=False)


def significant_count(results, analysis_set, database, cutoff=0.05):
    subset = results[
        (results["analysis_set"] == analysis_set)
        & (results["database"] == database)
    ]
    return int((subset["FDR"] < cutoff).sum())


def main():
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    pip_label = f"{args.pip_threshold:g}"
    primary_set = f"rE2G all targets: JASPAR altered, PIP >= {pip_label}"
    top_target_set = f"rE2G top target: JASPAR altered, PIP >= {pip_label}"

    links = pd.read_csv(args.variant_links)
    top_links = pd.read_csv(args.top_links)
    motifs = pd.read_csv(args.motif_changes)
    priority = pd.read_csv(args.priority_variants)
    background = load_re2g_background(args.re2g_background)

    for frame in (links, top_links):
        frame["TargetGene"] = frame["TargetGene"].str.upper()
    jaspar_altered_ids = set(
        motifs.loc[
            (motifs["motif_database"] == "JASPAR2026")
            & (motifs["TF_change"] != "Unchange"),
            "rsID",
        ]
    )
    priority_ids = set(priority["rsID"])
    altered_links = links[links["variant_id"].isin(jaspar_altered_ids)]
    altered_top = top_links[top_links["variant_id"].isin(jaspar_altered_ids)]
    altered_pip = altered_links[
        altered_links["max_PIP"] >= args.pip_threshold
    ]
    altered_top_pip = altered_top[
        altered_top["max_PIP"] >= args.pip_threshold
    ]
    priority_links = links[links["variant_id"].isin(priority_ids)]
    priority_top = top_links[top_links["variant_id"].isin(priority_ids)]

    foregrounds = {
        "rE2G all targets: all fine-mapped variants": set(links["TargetGene"]),
        "rE2G all targets: JASPAR altered": set(altered_links["TargetGene"]),
        primary_set: set(altered_pip["TargetGene"]),
        PRIORITY_SET: set(priority_links["TargetGene"]),
        top_target_set: set(altered_top_pip["TargetGene"]),
        "rE2G top target: priority 13": set(priority_top["TargetGene"]),
    }
    analysis_links = {
        "rE2G all targets: all fine-mapped variants": links,
        "rE2G all targets: JASPAR altered": altered_links,
        primary_set: altered_pip,
        PRIORITY_SET: priority_links,
        top_target_set: altered_top_pip,
        "rE2G top target: priority 13": priority_top,
    }

    databases = {
        "GO_BP_2025": read_gmt(args.go_bp),
        "GO_MF_2025": read_gmt(args.go_mf),
        "GO_CC_2025": read_gmt(args.go_cc),
        "KEGG_2021_Human": read_gmt(args.kegg),
    }
    if args.kegg_medicus:
        databases["KEGG_MEDICUS_2025.1"] = read_gmt(args.kegg_medicus)

    all_results = []
    tested_counts = {}
    foreground_rows = []
    for analysis_set, foreground in foregrounds.items():
        for gene in sorted(foreground):
            foreground_rows.append({"analysis_set": analysis_set, "gene": gene})
        for database, gene_sets in databases.items():
            result, tested = run_ora(
                foreground,
                background,
                gene_sets,
                analysis_set,
                database,
                args.min_set_size,
                args.max_set_size,
            )
            tested_counts[f"{analysis_set}::{database}"] = tested
            if not result.empty:
                all_results.append(result)

    results = pd.concat(all_results, ignore_index=True)
    gene_variant_maps = {}
    for analysis_set, frame in analysis_links.items():
        gene_variant_maps[analysis_set] = (
            frame.groupby("TargetGene")["variant_id"].apply(lambda values: set(values))
        ).to_dict()

    def variant_support(row):
        mapping = gene_variant_maps[row["analysis_set"]]
        variants = set()
        for gene in str(row["overlap_genes"]).split(";"):
            variants.update(mapping.get(gene, set()))
        return pd.Series(
            {
                "supporting_variant_count": len(variants),
                "supporting_variants": ";".join(sorted(variants)),
            }
        )

    results = pd.concat([results, results.apply(variant_support, axis=1)], axis=1)
    results = results.sort_values(
        ["analysis_set", "database", "FDR", "p_value", "pathway"]
    ).reset_index(drop=True)
    results.to_csv(args.out_dir / "GO_KEGG_enrichment_all.csv", index=False)
    pd.DataFrame(foreground_rows).to_csv(
        args.out_dir / "foreground_gene_sets.csv", index=False
    )
    for database in databases:
        results[results["database"] == database].to_csv(
            args.out_dir / f"{database}_enrichment.csv", index=False
        )

    priority_links.to_csv(
        args.out_dir / "priority_13_variants_rE2G_all_targets.csv", index=False
    )
    priority_top.to_csv(
        args.out_dir / "priority_13_variants_rE2G_top_targets.csv", index=False
    )

    primary_png = args.out_dir / f"GO_KEGG_rE2G_PIP{pip_label}.png"
    primary_pdf = args.out_dir / f"GO_KEGG_rE2G_PIP{pip_label}.pdf"
    priority_png = args.out_dir / "GO_KEGG_rE2G_priority13.png"
    priority_pdf = args.out_dir / "GO_KEGG_rE2G_priority13.pdf"
    plot_four_databases(
        results,
        primary_set,
        f"K562 FOODIE motif-altering variants (PIP ≥ {pip_label}): rE2G targets",
        primary_png,
        primary_pdf,
    )
    plot_four_databases(
        results,
        PRIORITY_SET,
        "K562 FOODIE priority 13 motif+ChIP variants: rE2G targets",
        priority_png,
        priority_pdf,
    )

    database_names = list(databases)
    summary = {
        "ENCODE_rE2G_background_genes": len(background),
        "primary_PIP_threshold": args.pip_threshold,
        "JASPAR_altered_variants": len(jaspar_altered_ids),
        "JASPAR_altered_variants_with_rE2G_link": int(
            altered_links["variant_id"].nunique()
        ),
        "JASPAR_altered_PIP_threshold_variants_with_rE2G_link": int(
            altered_pip["variant_id"].nunique()
        ),
        "priority_variants_with_rE2G_link": int(
            priority_links["variant_id"].nunique()
        ),
        "foreground_gene_counts": {
            name: len(genes) for name, genes in foregrounds.items()
        },
        "gene_set_size_filter": {
            "minimum": args.min_set_size,
            "maximum": args.max_set_size,
        },
        "tested_gene_set_counts": tested_counts,
        "significant_term_counts_FDR_0.05": {
            analysis_set: {
                database: significant_count(results, analysis_set, database)
                for database in database_names
            }
            for analysis_set in foregrounds
        },
    }
    (args.out_dir / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    significant_results = results[results["FDR"] < 0.05].copy()
    significant_results.to_csv(
        args.out_dir / "significant_terms_FDR_0.05_with_variant_drivers.csv",
        index=False,
    )

    primary_olfactory = results[
        (results["analysis_set"] == primary_set)
        & (results["database"] == "KEGG_2021_Human")
        & (results["pathway"] == "Olfactory transduction")
    ]
    primary_go_significant = sum(
        significant_count(results, primary_set, database)
        for database in ("GO_BP_2025", "GO_MF_2025", "GO_CC_2025")
    )
    primary_kegg_significant = significant_count(
        results, primary_set, "KEGG_2021_Human"
    )
    priority_go_significant = sum(
        significant_count(results, PRIORITY_SET, database)
        for database in ("GO_BP_2025", "GO_MF_2025", "GO_CC_2025")
    )
    priority_kegg_significant = significant_count(
        results, PRIORITY_SET, "KEGG_2021_Human"
    )
    top_target_significant = sum(
        significant_count(results, top_target_set, database)
        for database in (
            "GO_BP_2025",
            "GO_MF_2025",
            "GO_CC_2025",
            "KEGG_2021_Human",
        )
    )

    olfactory_text = "Olfactory transduction does not overlap this foreground."
    if not primary_olfactory.empty:
        row = primary_olfactory.iloc[0]
        olfactory_text = (
            "Olfactory transduction has "
            f"FDR {row['FDR']:.3g} and is supported by "
            f"{row['supporting_variant_count']} variants in the primary set."
        )

    report = f"""# GO and KEGG enrichment using K562 ENCODE-rE2G Extended links

## Analysis design

Fine-mapped variants in the new K562 FOODIE footprints were linked to genes with
the thresholded K562 ENCODE-rE2G Extended map (`ENCFF269DKY`, GRCh38). The
primary foreground contains {len(foregrounds[primary_set]):,} unique rE2G genes
linked to {summary['JASPAR_altered_PIP_threshold_variants_with_rE2G_link']:,}
JASPAR motif-altering variants with PIP ≥ {pip_label}. The stringent foreground contains
{len(foregrounds[PRIORITY_SET]):,} genes linked to all 13 motif+ChIP priority
variants.

The background is the {len(background):,} unique genes represented in the
complete thresholded K562 rE2G Extended map. Gene sets with fewer than
{args.min_set_size} or more than {args.max_set_size} background genes were
excluded. Enrichment used one-sided hypergeometric tests followed by
Benjamini–Hochberg correction over every tested term within each foreground and
database; zero-overlap terms were included in the multiple-testing correction.

## Main conclusion

At PIP ≥ {pip_label}, {primary_go_significant} GO terms and
{primary_kegg_significant} canonical KEGG pathways reach FDR < 0.05 in the
primary analysis. The unchanged 13-variant priority analysis has
{priority_go_significant} significant GO terms and {priority_kegg_significant}
significant canonical KEGG pathways. {olfactory_text} The primary top-one-rE2G-
target sensitivity analysis has {top_target_significant} significant GO or
canonical KEGG terms.

## Primary set: motif-altering variants with PIP ≥ {pip_label}

### GO Biological Process

{markdown_table(results, primary_set, 'GO_BP_2025')}

### GO Molecular Function

{markdown_table(results, primary_set, 'GO_MF_2025')}

### GO Cellular Component

{markdown_table(results, primary_set, 'GO_CC_2025')}

### KEGG 2021 Human

{markdown_table(results, primary_set, 'KEGG_2021_Human')}

## Priority 13 motif+ChIP variants

### GO Biological Process

{markdown_table(results, PRIORITY_SET, 'GO_BP_2025')}

### GO Molecular Function

{markdown_table(results, PRIORITY_SET, 'GO_MF_2025')}

### GO Cellular Component

{markdown_table(results, PRIORITY_SET, 'GO_CC_2025')}

### KEGG 2021 Human

{markdown_table(results, PRIORITY_SET, 'KEGG_2021_Human')}

## Interpretation

GO terms are highly overlapping and should be interpreted as biological themes,
not independent discoveries. ENCODE-rE2G links are predictions; enrichment does
not establish that a pathway is experimentally perturbed. The top-target
sensitivity analyses are included in the complete results table.
"""
    (args.out_dir / "report.md").write_text(report)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
