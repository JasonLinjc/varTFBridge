#!/usr/bin/env python3
"""Rank K562 FOODIE target genes and run pre-ranked pathway enrichment."""

import argparse
import json
from pathlib import Path

import gseapy as gp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch


PRIMARY_MODEL = "locus_collapsed_full_rE2G_background"
MAX_MODEL = "max_variant_full_rE2G_background"
TARGET_MODEL = "locus_collapsed_linked_targets_only"


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variant-links", required=True, type=Path)
    parser.add_argument("--motif-changes", required=True, type=Path)
    parser.add_argument("--re2g-background", required=True, type=Path)
    parser.add_argument("--go-bp", required=True, type=Path)
    parser.add_argument("--go-mf", required=True, type=Path)
    parser.add_argument("--go-cc", required=True, type=Path)
    parser.add_argument("--kegg", required=True, type=Path)
    parser.add_argument("--kegg-medicus", type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--pip-threshold", type=float, default=0.1)
    parser.add_argument("--motif-p-floor", type=float, default=1e-12)
    parser.add_argument("--locus-window-bp", type=int, default=1_000_000)
    parser.add_argument("--min-set-size", type=int, default=10)
    parser.add_argument("--max-set-size", type=int, default=500)
    parser.add_argument("--permutations", type=int, default=2_000)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--seed", type=int, default=20260828)
    return parser.parse_args()


def read_gmt(path):
    gene_sets = {}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 3:
                gene_sets[fields[0]] = {
                    gene.upper() for gene in fields[2:] if gene.strip()
                }
    return gene_sets


def load_background(path):
    genes = pd.read_csv(path, sep="\t", usecols=["TargetGene"])["TargetGene"]
    return sorted(set(genes.dropna().str.upper()))


def calculate_variant_motif_effects(motifs, p_floor):
    frame = motifs[
        (motifs["motif_database"] == "JASPAR2026")
        & (motifs["TF_change"] != "Unchange")
    ].copy()
    ref_p = pd.to_numeric(frame["p-value_ref"], errors="coerce").fillna(1.0)
    alt_p = pd.to_numeric(frame["p-value_alt"], errors="coerce").fillna(1.0)
    frame["ref_p_capped"] = ref_p.clip(lower=p_floor, upper=1.0)
    frame["alt_p_capped"] = alt_p.clip(lower=p_floor, upper=1.0)
    frame["motif_effect_capped"] = np.abs(
        np.log10(frame["ref_p_capped"] / frame["alt_p_capped"])
    )
    top = frame.sort_values(
        ["motif_effect_capped", "rsID", "normalized_TF"],
        ascending=[False, True, True],
    ).drop_duplicates("rsID")
    columns = [
        "rsID",
        "normalized_TF",
        "TF_change",
        "motif_id",
        "p-value_ref",
        "p-value_alt",
        "ref_p_capped",
        "alt_p_capped",
        "motif_effect_capped",
        "K562_ChIP_support",
        "K562_TF_expression_TPM",
    ]
    return top[columns].rename(columns={"rsID": "variant_id"})


def assign_loci(variants, window_bp):
    ordered = variants[
        ["variant_id", "variant_chr", "variant_start"]
    ].drop_duplicates().sort_values(["variant_chr", "variant_start", "variant_id"])
    assignments = []
    locus_number = 0
    last_chromosome = None
    last_position = None
    for row in ordered.itertuples(index=False):
        starts_new = (
            row.variant_chr != last_chromosome
            or last_position is None
            or row.variant_start - last_position > window_bp
        )
        if starts_new:
            locus_number += 1
        assignments.append(
            {
                "variant_id": row.variant_id,
                "locus_id": f"{row.variant_chr}:locus_{locus_number:04d}",
            }
        )
        last_chromosome = row.variant_chr
        last_position = row.variant_start
    return pd.DataFrame(assignments)


def build_scores(links, motif_effects, pip_threshold, locus_window_bp):
    selected = links[
        (links["variant_id"].isin(motif_effects["variant_id"]))
        & (links["max_PIP"] >= pip_threshold)
    ].copy()
    selected["TargetGene"] = selected["TargetGene"].str.upper()
    selected = selected.merge(motif_effects, on="variant_id", how="inner")
    selected = selected.merge(
        assign_loci(selected, locus_window_bp), on="variant_id", how="left"
    )
    selected["variant_gene_contribution"] = (
        selected["max_PIP"]
        * selected["motif_effect_capped"]
        * selected["ENCODE_rE2G_Extended_Score"]
    )

    gene_locus = (
        selected.sort_values(
            ["variant_gene_contribution", "variant_id"],
            ascending=[False, True],
        )
        .drop_duplicates(["TargetGene", "locus_id"])
        .copy()
    )
    locus_scores = gene_locus.groupby("TargetGene").agg(
        locus_collapsed_score=("variant_gene_contribution", "sum"),
        contributing_loci=("locus_id", "nunique"),
        selected_variants=("variant_id", "nunique"),
    )
    max_scores = selected.groupby("TargetGene").agg(
        max_variant_score=("variant_gene_contribution", "max"),
        raw_contribution_sum=("variant_gene_contribution", "sum"),
        raw_link_rows=("variant_id", "size"),
    )
    top = (
        selected.sort_values(
            ["variant_gene_contribution", "variant_id"],
            ascending=[False, True],
        )
        .drop_duplicates("TargetGene")
        .set_index("TargetGene")
    )
    top_columns = [
        "variant_id",
        "locus_id",
        "max_PIP",
        "motif_effect_capped",
        "ENCODE_rE2G_Extended_Score",
        "variant_gene_contribution",
        "normalized_TF",
        "TF_change",
    ]
    top = top[top_columns].add_prefix("top_")
    gene_scores = locus_scores.join(max_scores).join(top)
    gene_scores = gene_scores.sort_values(
        ["locus_collapsed_score"], ascending=[False]
    ).reset_index()
    gene_scores["rank"] = np.arange(1, len(gene_scores) + 1)
    return selected, gene_locus, gene_scores


def make_rank(scores, background=None):
    score = scores.set_index("TargetGene")["score"].astype(float)
    if background is not None:
        rank = pd.Series(0.0, index=pd.Index(background, name="TargetGene"))
        rank.loc[score.index] = score
    else:
        rank = score.copy()

    positive = rank[rank > 0].sort_index()
    minimum = positive.min() if not positive.empty else 1.0
    epsilon = minimum * 1e-12
    rank.loc[positive.index] = positive + epsilon * np.arange(
        1, len(positive) + 1
    )
    zero = rank[rank == 0].sort_index()
    rank.loc[zero.index] = -epsilon * np.arange(1, len(zero) + 1)
    return rank.sort_values(ascending=False)


def run_gsea(rank, databases, model, args):
    records = []
    rank_genes = set(rank.index)
    for database, gene_sets in databases.items():
        filtered = {
            term: genes.intersection(rank_genes)
            for term, genes in gene_sets.items()
        }
        filtered = {
            term: genes
            for term, genes in filtered.items()
            if args.min_set_size <= len(genes) <= args.max_set_size
        }
        result = gp.prerank(
            rnk=rank,
            gene_sets=filtered,
            min_size=args.min_set_size,
            max_size=args.max_set_size,
            permutation_num=args.permutations,
            weight=1.0,
            ascending=False,
            threads=args.threads,
            seed=args.seed,
            no_plot=True,
            verbose=False,
        ).res2d.copy()
        result = result.rename(
            columns={
                "Term": "pathway",
                "NOM p-val": "nominal_p_value",
                "FDR q-val": "FDR",
                "FWER p-val": "FWER_p_value",
                "Tag %": "tag_fraction",
                "Gene %": "rank_fraction",
                "Lead_genes": "leading_edge_genes",
            }
        )
        result.insert(0, "model", model)
        result.insert(1, "database", database)
        result["pathway_size_in_rank"] = result["tag_fraction"].str.split(
            "/"
        ).str[1].astype(int)
        records.append(result.drop(columns=["Name"]))
    return pd.concat(records, ignore_index=True)


def clean_term(name):
    for prefix in (
        "GOBP_",
        "GOMF_",
        "GOCC_",
        "GO_",
        "KEGG_MEDICUS_",
        "KEGG_",
    ):
        if name.startswith(prefix):
            name = name[len(prefix) :]
            break
    return name.replace("_", " ").title()


def plot_top_genes(gene_scores, output_png, output_pdf, limit=25):
    frame = gene_scores.head(limit).iloc[::-1]
    figure, axis = plt.subplots(figsize=(10, 9), constrained_layout=True)
    axis.barh(frame["TargetGene"], frame["locus_collapsed_score"], color="#4472c4")
    axis.set_xlabel("Locus-collapsed gene score")
    axis.set_ylabel("Target gene")
    axis.set_title("Top K562 FOODIE target genes: PIP × motif effect × rE2G score")
    axis.grid(axis="x", alpha=0.25)
    figure.savefig(output_png, dpi=300, bbox_inches="tight")
    figure.savefig(output_pdf, bbox_inches="tight")
    plt.close(figure)


def plot_pathways(gsea, output_png, output_pdf, limit=10):
    databases = [
        "GO_BP_2025",
        "GO_MF_2025",
        "GO_CC_2025",
        "KEGG_2021_Human",
        "KEGG_MEDICUS_2025.1",
    ]
    panel_titles = ["GO BP", "GO MF", "GO CC", "KEGG", "KEGG MEDICUS"]
    figure, axes = plt.subplots(3, 2, figsize=(18, 19), constrained_layout=True)
    primary = gsea[(gsea["model"] == PRIMARY_MODEL) & (gsea["NES"] > 0)]
    for axis, database, title in zip(axes.flat, databases, panel_titles):
        frame = primary[primary["database"] == database].nsmallest(limit, "FDR")
        frame = frame.sort_values(["FDR", "NES"], ascending=[False, True])
        if frame.empty:
            axis.text(0.5, 0.5, "No positively enriched terms", ha="center")
            axis.set_axis_off()
            continue
        colors = np.where(
            frame["robust_multi_gene_multi_locus"],
            "#b2182b",
            np.where(frame["FDR"] < 0.05, "#ef8a62", "#6baed6"),
        )
        labels = [clean_term(term) for term in frame["pathway"]]
        labels = [label if len(label) <= 42 else label[:39] + "..." for label in labels]
        labels = [
            f"{label} [LE {genes}g/{loci}l]"
            for label, genes, loci in zip(
                labels,
                frame["leading_edge_gene_count"],
                frame["leading_edge_locus_count"],
            )
        ]
        axis.barh(np.arange(len(frame)), frame["NES"], color=colors)
        axis.set_yticks(np.arange(len(frame)), labels)
        axis.axvline(0, color="#555555", linewidth=1)
        axis.set_xlabel("Normalized enrichment score (NES)")
        axis.set_title(f"{title}: positive enrichment")
        axis.grid(axis="x", alpha=0.25)
    axes.flat[-1].set_axis_off()
    figure.suptitle(
        "Ranked pathway enrichment of locus-collapsed K562 FOODIE gene scores",
        fontsize=17,
    )
    axes.flat[-1].legend(
        handles=[
            Patch(facecolor="#b2182b", label="FDR < 0.05, robust multi-locus"),
            Patch(facecolor="#ef8a62", label="FDR < 0.05, limited support"),
            Patch(facecolor="#6baed6", label="GSEA FDR ≥ 0.05"),
        ],
        loc="center",
        ncol=1,
        frameon=False,
    )
    figure.savefig(output_png, dpi=300, bbox_inches="tight")
    figure.savefig(output_pdf, bbox_inches="tight")
    plt.close(figure)


def markdown_table(frame, limit=15):
    if frame.empty:
        return "No positively enriched term reaches FDR < 0.05."
    display = frame.head(limit)[
        [
            "database",
            "pathway",
            "NES",
            "nominal_p_value",
            "FDR",
            "leading_edge_gene_count",
            "leading_edge_locus_count",
            "leading_edge_dominant_locus_fraction",
            "robust_multi_gene_multi_locus",
            "leading_edge_genes",
        ]
    ].copy()
    display["pathway"] = display["pathway"].map(clean_term)
    for column in ("NES", "nominal_p_value", "FDR"):
        display[column] = pd.to_numeric(display[column]).map(lambda x: f"{x:.3g}")
    display = display.rename(
        columns={
            "database": "Database",
            "pathway": "Pathway",
            "nominal_p_value": "Nominal P",
            "leading_edge_gene_count": "LE genes",
            "leading_edge_locus_count": "LE loci",
            "leading_edge_dominant_locus_fraction": "Dominant-locus fraction",
            "robust_multi_gene_multi_locus": "Robust",
            "leading_edge_genes": "Leading-edge genes",
        }
    )
    return display.to_markdown(index=False)


def main():
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    links = pd.read_csv(args.variant_links)
    motifs = pd.read_csv(args.motif_changes)
    background = load_background(args.re2g_background)
    motif_effects = calculate_variant_motif_effects(motifs, args.motif_p_floor)
    contributions, gene_locus, gene_scores = build_scores(
        links,
        motif_effects,
        args.pip_threshold,
        args.locus_window_bp,
    )

    motif_effects.to_csv(args.out_dir / "variant_motif_effects_capped.csv", index=False)
    contributions.to_csv(
        args.out_dir / "variant_gene_score_contributions.csv.gz",
        index=False,
        compression="gzip",
    )
    gene_locus.to_csv(args.out_dir / "gene_locus_max_contributions.csv", index=False)
    gene_scores.to_csv(args.out_dir / "ranked_gene_scores.csv", index=False)

    databases = {
        "GO_BP_2025": read_gmt(args.go_bp),
        "GO_MF_2025": read_gmt(args.go_mf),
        "GO_CC_2025": read_gmt(args.go_cc),
        "KEGG_2021_Human": read_gmt(args.kegg),
    }
    if args.kegg_medicus:
        databases["KEGG_MEDICUS_2025.1"] = read_gmt(args.kegg_medicus)

    locus_score = gene_scores[["TargetGene", "locus_collapsed_score"]].rename(
        columns={"locus_collapsed_score": "score"}
    )
    max_score = gene_scores[["TargetGene", "max_variant_score"]].rename(
        columns={"max_variant_score": "score"}
    )
    gsea = pd.concat(
        [
            run_gsea(
                make_rank(locus_score, background), databases, PRIMARY_MODEL, args
            ),
            run_gsea(make_rank(max_score, background), databases, MAX_MODEL, args),
            run_gsea(make_rank(locus_score), databases, TARGET_MODEL, args),
        ],
        ignore_index=True,
    )
    numeric_columns = ["ES", "NES", "nominal_p_value", "FDR", "FWER_p_value"]
    for column in numeric_columns:
        gsea[column] = pd.to_numeric(gsea[column], errors="coerce")
    top_locus = gene_scores.set_index("TargetGene")["top_locus_id"].to_dict()

    def leading_edge_support(row):
        genes = [
            gene
            for gene in str(row["leading_edge_genes"]).split(";")
            if gene and gene != "nan"
        ]
        loci = {top_locus.get(gene) for gene in genes if top_locus.get(gene)}
        locus_values = [top_locus.get(gene) for gene in genes if top_locus.get(gene)]
        dominant_fraction = 0.0
        if locus_values:
            dominant_fraction = pd.Series(locus_values).value_counts().max() / len(
                set(genes)
            )
        return pd.Series(
            {
                "leading_edge_gene_count": len(set(genes)),
                "leading_edge_locus_count": len(loci),
                "leading_edge_dominant_locus_fraction": dominant_fraction,
            }
        )

    gsea = pd.concat([gsea, gsea.apply(leading_edge_support, axis=1)], axis=1)
    gsea["robust_multi_gene_multi_locus"] = (
        (gsea["NES"] > 0)
        & (gsea["FDR"] < 0.05)
        & (gsea["leading_edge_gene_count"] >= 3)
        & (gsea["leading_edge_locus_count"] >= 3)
        & (gsea["leading_edge_dominant_locus_fraction"] <= 0.5)
    )
    gsea = gsea.sort_values(
        ["model", "database", "FDR", "nominal_p_value", "pathway"]
    ).reset_index(drop=True)
    gsea.to_csv(args.out_dir / "ranked_GSEA_all.csv", index=False)
    positive_significant = gsea[(gsea["NES"] > 0) & (gsea["FDR"] < 0.05)].copy()
    positive_significant.to_csv(
        args.out_dir / "ranked_GSEA_positive_FDR_0.05.csv", index=False
    )
    robust_positive = gsea[gsea["robust_multi_gene_multi_locus"]].copy()
    robust_positive.to_csv(
        args.out_dir / "ranked_GSEA_robust_positive_FDR_0.05.csv", index=False
    )

    plot_top_genes(
        gene_scores,
        args.out_dir / "top_ranked_genes.png",
        args.out_dir / "top_ranked_genes.pdf",
    )
    plot_pathways(
        gsea,
        args.out_dir / "ranked_GSEA_pathways.png",
        args.out_dir / "ranked_GSEA_pathways.pdf",
    )

    primary_positive = positive_significant[
        positive_significant["model"] == PRIMARY_MODEL
    ]
    model_counts = {
        model: int(
            (
                (gsea["model"] == model)
                & (gsea["NES"] > 0)
                & (gsea["FDR"] < 0.05)
            ).sum()
        )
        for model in (PRIMARY_MODEL, MAX_MODEL, TARGET_MODEL)
    }
    robust_model_counts = {
        model: int(
            (
                (gsea["model"] == model)
                & gsea["robust_multi_gene_multi_locus"]
            ).sum()
        )
        for model in (PRIMARY_MODEL, MAX_MODEL, TARGET_MODEL)
    }
    summary = {
        "formula": "PIP * capped motif effect * ENCODE-rE2G Extended score",
        "gene_aggregation": (
            "maximum variant contribution per gene per 1-Mb locus, summed across loci"
        ),
        "PIP_threshold": args.pip_threshold,
        "motif_p_floor": args.motif_p_floor,
        "locus_window_bp": args.locus_window_bp,
        "GSEA_permutations": args.permutations,
        "rE2G_background_genes": len(background),
        "scored_variants": int(contributions["variant_id"].nunique()),
        "scored_loci": int(contributions["locus_id"].nunique()),
        "scored_genes": len(gene_scores),
        "positive_significant_pathway_counts": model_counts,
        "robust_positive_multi_gene_multi_locus_counts": robust_model_counts,
    }
    (args.out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    top_gene_table = gene_scores.head(20)[
        [
            "rank",
            "TargetGene",
            "locus_collapsed_score",
            "contributing_loci",
            "top_variant_id",
            "top_max_PIP",
            "top_motif_effect_capped",
            "top_ENCODE_rE2G_Extended_Score",
        ]
    ].copy()
    top_gene_table["locus_collapsed_score"] = top_gene_table[
        "locus_collapsed_score"
    ].map(lambda x: f"{x:.3f}")
    report = f"""# Ranked K562 FOODIE gene and pathway analysis

## Scoring method

Each variant-gene contribution is `max PIP × strongest JASPAR motif-effect
magnitude × ENCODE-rE2G Extended score`. Motif effects use the absolute REF/ALT
change in `-log10(p)` and cap p-values at `{args.motif_p_floor:g}` to prevent
numerical zeros from producing artificial effects of 300. Variants with PIP <
{args.pip_threshold:g} are excluded.

Variants are grouped into {args.locus_window_bp:,}-bp loci. For each gene and
locus, only the largest variant contribution is retained; retained locus scores
are summed to rank the gene. This prevents nearby variants from being counted
repeatedly. Pre-ranked GSEA uses {args.permutations:,} gene-label permutations
against the complete {len(background):,}-gene thresholded K562 rE2G background.

The analysis scores {contributions['variant_id'].nunique():,} variants,
{contributions['locus_id'].nunique():,} loci, and {len(gene_scores):,} genes.

## Positive pathway enrichment

The primary locus-collapsed analysis has {len(primary_positive):,} positively
enriched pathways at GSEA FDR < 0.05 before driver checks, but
{robust_model_counts[PRIMARY_MODEL]:,} remain after requiring at least three
leading-edge genes from at least three loci, with no locus supplying more than
half of the leading-edge genes. The max-one-variant-per-gene
sensitivity has {robust_model_counts[MAX_MODEL]:,} robust pathways, and the
linked-target-only sensitivity has {robust_model_counts[TARGET_MODEL]:,}.

{markdown_table(primary_positive.sort_values(['FDR', 'nominal_p_value']))}

## Top-ranked genes

{top_gene_table.to_markdown(index=False)}

## Interpretation

Positive NES indicates that pathway genes concentrate near the top of the
impact ranking. Negative NES indicates depletion and is not interpreted as an
affected pathway. GSEA FDR is estimated separately within each gene-set
database. A nominal GSEA hit supported by fewer than three leading-edge genes
or loci, or dominated by one locus, is flagged as limited support rather than a
robust pathway. Scores
prioritize regulatory evidence; they do not prove expression or phenotypic
effects in K562.
"""
    (args.out_dir / "report.md").write_text(report)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
