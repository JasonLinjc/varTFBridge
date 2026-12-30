#!/usr/bin/env python3
"""Audit matched fine-mapping results and build an experimental priority panel.

The script keeps the uniform-prior SuSiE/FINEMAP comparison separate from the
legacy K562 GCTB/FOODIE evidence.  Biochemical GCTB PIPs are incorporated when
the corrected three-method collector output is present.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


PIP_THRESHOLD = 0.1
HIGH_PIP_THRESHOLD = 0.5


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=Path("results/fine_mapping_consensus/inputs"),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results/fine_mapping_consensus"),
    )
    parser.add_argument(
        "--report",
        type=Path,
        default=Path("reports/fine_mapping_consensus_qc_and_experimental_priority.md"),
    )
    parser.add_argument(
        "--footprints",
        type=Path,
        default=Path(
            "results/K562_new_FOODIE_finemap/footprints/"
            "K562_new_FOODIE_footprints.hg38.bed"
        ),
    )
    return parser.parse_args()


def best_available_input(input_dir: Path, panel: str, stem: str) -> Path:
    collected = input_dir / f"{panel}_three_method_download" / f"{stem}.tsv"
    corrected = input_dir / f"{panel}_three_method_{stem}.tsv"
    baseline = input_dir / f"{panel}_{stem}.tsv"
    if collected.is_file():
        return collected
    return corrected if corrected.is_file() else baseline


def load_footprints(path: Path) -> dict[str, pd.DataFrame]:
    footprints = pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=["chromosome", "start", "end", "footprint_region"],
        usecols=[0, 1, 2, 3],
    )
    return {
        chromosome: frame.sort_values("start").reset_index(drop=True)
        for chromosome, frame in footprints.groupby("chromosome", sort=False)
    }


def annotate_footprint_overlap(
    variants: pd.DataFrame, footprint_index: dict[str, pd.DataFrame]
) -> pd.DataFrame:
    result = variants.copy()
    regions: list[str] = []
    for row in result.itertuples(index=False):
        chromosome = str(row.chromosome)
        if not chromosome.startswith("chr"):
            chromosome = f"chr{chromosome}"
        intervals = footprint_index.get(chromosome)
        region = ""
        if intervals is not None:
            point = int(row.position) - 1
            starts = intervals["start"].to_numpy()
            index = int(np.searchsorted(starts, point, side="right") - 1)
            if index >= 0 and point < int(intervals.iloc[index]["end"]):
                region = str(intervals.iloc[index]["footprint_region"])
        regions.append(region)
    result["k562_foodie_footprint"] = regions
    result["k562_foodie_overlap"] = result["k562_foodie_footprint"].ne("")
    return result


def susie_finemap_tier(frame: pd.DataFrame) -> pd.Series:
    both_high = (frame["susie_pip"] >= HIGH_PIP_THRESHOLD) & (
        frame["finemap_pip"] >= HIGH_PIP_THRESHOLD
    )
    both_supported = (frame["susie_pip"] >= PIP_THRESHOLD) & (
        frame["finemap_pip"] >= PIP_THRESHOLD
    )
    any_supported = frame[["susie_pip", "finemap_pip"]].max(axis=1) >= PIP_THRESHOLD
    return pd.Series(
        np.select(
            [both_high, both_supported, any_supported],
            [
                "high_both_ge_0.5",
                "supported_both_ge_0.1",
                "single_method_ge_0.1",
            ],
            default="below_0.1",
        ),
        index=frame.index,
    )


def cross_method_tier(frame: pd.DataFrame) -> pd.Series:
    available = frame[["gctb_pip", "susie_pip", "finemap_pip"]].notna().sum(axis=1)
    supported = (
        frame[["gctb_pip", "susie_pip", "finemap_pip"]]
        .ge(PIP_THRESHOLD)
        .sum(axis=1)
    )
    return pd.Series(
        np.select(
            [
                (available == 3) & (supported == 3),
                supported >= 2,
                supported == 1,
            ],
            [
                "three_method_ge_0.1",
                "two_method_ge_0.1",
                "single_method_ge_0.1",
            ],
            default="below_0.1",
        ),
        index=frame.index,
    )


def read_candidate_variants(path: Path, panel: str) -> pd.DataFrame:
    chunks = []
    for frame in pd.read_csv(path, sep="\t", chunksize=100_000):
        keep = (
            frame[["gctb_pip", "susie_pip", "finemap_pip"]]
            .max(axis=1, skipna=True)
            .ge(PIP_THRESHOLD)
        )
        if keep.any():
            chunks.append(frame.loc[keep].copy())
    variants = pd.concat(chunks, ignore_index=True)
    variants.insert(0, "panel", panel)
    if panel == "blood":
        variants["gctb_provenance"] = np.where(
            variants["gctb_pip"].notna(),
            "historical_15_trait_GCTB_hg19_LD_coordinates_lifted_to_hg38",
            "not_available_for_this_blood_trait",
        )
    else:
        variants["gctb_provenance"] = np.where(
            variants["gctb_pip"].notna(),
            "biochemical_28_trait_GCTB_hg38_coordinate_view",
            "not_available",
        )
    variants["effect_allele"] = variants["allele1"]
    variants["other_allele"] = variants["allele2"]
    variants["absolute_beta"] = variants["beta"].abs()
    variants["susie_finemap_tier"] = susie_finemap_tier(variants)
    variants["cross_method_tier"] = cross_method_tier(variants)
    variants["methods_available_recomputed"] = (
        variants[["gctb_pip", "susie_pip", "finemap_pip"]].notna().sum(axis=1)
    )
    variants["methods_pip_ge_0.1_recomputed"] = (
        variants[["gctb_pip", "susie_pip", "finemap_pip"]]
        .ge(PIP_THRESHOLD)
        .sum(axis=1)
    )
    variants["min_available_pip"] = variants[
        ["gctb_pip", "susie_pip", "finemap_pip"]
    ].min(axis=1, skipna=True)
    variants["mean_available_pip"] = variants[
        ["gctb_pip", "susie_pip", "finemap_pip"]
    ].mean(axis=1, skipna=True)
    variants["susie_finemap_pip_difference"] = (
        variants["susie_pip"] - variants["finemap_pip"]
    ).abs()
    return variants


def add_locus_qc(loci: pd.DataFrame, panel: str) -> pd.DataFrame:
    result = loci.copy()
    result.insert(0, "panel", panel)
    result["susie_finemap_same_top"] = (
        result["susie_top_variant"] == result["finemap_top_variant"]
    )
    result["susie_finemap_top_pip_difference"] = (
        result["susie_top_pip"] - result["finemap_top_pip"]
    ).abs()

    flags = []
    grades = []
    for row in result.itertuples(index=False):
        row_flags = []
        if not row.susie_finemap_same_top:
            row_flags.append("top_variant_disagreement")
        if pd.notna(row.spearman_susie_finemap) and row.spearman_susie_finemap < 0.5:
            row_flags.append("spearman_below_0.5")
        if row.susie_top_pip < 0.5:
            row_flags.append("susie_top_pip_below_0.5")
        if row.finemap_top_pip < 0.5:
            row_flags.append("finemap_top_pip_below_0.5")
        gctb_available = bool(row.gctb_top_variant) if pd.notna(row.gctb_top_variant) else False
        if panel == "biochemical" and not gctb_available:
            row_flags.append("gctb_not_integrated")
        flags.append(";".join(row_flags) if row_flags else "none")
        if (
            row.susie_finemap_same_top
            and pd.notna(row.spearman_susie_finemap)
            and row.spearman_susie_finemap >= 0.5
        ):
            grades.append("concordant")
        elif row.susie_finemap_same_top or (
            pd.notna(row.spearman_susie_finemap)
            and row.spearman_susie_finemap >= 0.5
        ):
            grades.append("mixed")
        else:
            grades.append("discordant")
    result["qc_grade"] = grades
    result["qc_flags"] = flags
    return result


def load_oracle_evidence() -> pd.DataFrame:
    path = Path(
        "results/K562_new_FOODIE_finemap/sequence_oracle_consensus/"
        "K562_sequence_oracle_consensus_all.csv"
    )
    columns = [
        "variant_id",
        "two_oracle_consensus",
        "consensus_class",
        "consensus_direction",
        "consensus_model_count",
        "consensus_min_q",
        "reference_activity_supported",
        "alphagenome_multilayer_high_count",
        "alphagenome_multilayer_direction",
        "alphagenome_accessibility_vote_q",
        "alphagenome_h3k27ac_vote_q",
        "alphag_epigenomic_max_abs_quantile",
        "alphag_motif_tf",
        "alphag_motif_tf_quantile",
        "motif_TF",
        "motif_change",
        "motif_effect_magnitude",
        "reference_K562_ChIP_support",
        "rE2G_top_target_gene",
        "rE2G_score",
        "primary_gene_hypothesis",
        "gene_hypothesis",
        "consensus_rank_score",
    ]
    return pd.read_csv(path, usecols=columns).drop_duplicates("variant_id")


def load_existing_priority() -> tuple[pd.DataFrame, pd.DataFrame]:
    directory = Path(
        "results/K562_new_FOODIE_finemap/integrated_experimental_prioritization"
    )
    priority = pd.read_csv(
        directory / "K562_variant_experimental_priority.tsv", sep="\t"
    )
    mechanism = pd.read_csv(
        directory / "K562_variant_gene_trait_mechanistic_hypotheses.tsv", sep="\t"
    )
    return priority, mechanism


def summarize_panel(
    panel: str,
    loci: pd.DataFrame,
    status: pd.DataFrame,
    candidates: pd.DataFrame,
    gctb_status: pd.DataFrame | None,
) -> dict[str, object]:
    rho = loci["spearman_susie_finemap"].dropna()
    strict = candidates["susie_finemap_tier"].isin(
        ["high_both_ge_0.5", "supported_both_ge_0.1"]
    )
    gctb_loci = loci["gctb_top_variant"].fillna("").ne("")
    summary = {
        "panel": panel,
        "traits": int(status["trait"].nunique()),
        "loci_planned": int(len(status)),
        "loci_complete": int(status["complete"].sum()),
        "loci_collected": int(len(loci)),
        "susie_finemap_same_top_loci": int(loci["susie_finemap_same_top"].sum()),
        "susie_finemap_same_top_fraction": float(
            loci["susie_finemap_same_top"].mean()
        ),
        "median_spearman_susie_finemap": float(rho.median()),
        "spearman_q1": float(rho.quantile(0.25)),
        "spearman_q3": float(rho.quantile(0.75)),
        "median_susie_top_pip": float(loci["susie_top_pip"].median()),
        "median_finemap_top_pip": float(loci["finemap_top_pip"].median()),
        "variants_any_method_pip_ge_0.1": int(len(candidates)),
        "variants_susie_finemap_both_ge_0.1": int(strict.sum()),
        "variants_susie_finemap_both_ge_0.5": int(
            (candidates["susie_finemap_tier"] == "high_both_ge_0.5").sum()
        ),
        "strict_consensus_rows_in_k562_foodie": int(
            (strict & candidates["k562_foodie_overlap"]).sum()
        ),
        "all_available_methods_same_top_loci": int(
            loci["all_available_methods_same_top"].sum()
        ),
        "all_available_methods_same_top_fraction": float(
            loci["all_available_methods_same_top"].mean()
        ),
        "gctb_loci_compared": int(gctb_loci.sum()),
        "three_method_same_top_loci": int(
            (gctb_loci & loci["all_available_methods_same_top"].astype(bool)).sum()
        ),
        "three_method_same_top_fraction": float(
            loci.loc[gctb_loci, "all_available_methods_same_top"].mean()
        ),
        "median_spearman_gctb_susie": float(
            loci["spearman_gctb_susie"].median()
        ),
        "median_spearman_gctb_finemap": float(
            loci["spearman_gctb_finemap"].median()
        ),
        "variants_three_method_pip_ge_0.1": int(
            (candidates["cross_method_tier"] == "three_method_ge_0.1").sum()
        ),
        "gctb_variant_pips_integrated": bool(candidates["gctb_pip"].notna().any()),
        "gctb_traits_complete": np.nan,
        "gctb_traits_total": np.nan,
    }
    if gctb_status is not None:
        summary["gctb_traits_complete"] = int(gctb_status["complete"].sum())
        summary["gctb_traits_total"] = int(len(gctb_status))
    return summary


def build_experimental_panel(
    consensus: pd.DataFrame, priority: pd.DataFrame, mechanism: pd.DataFrame
) -> pd.DataFrame:
    base = priority.merge(mechanism, on="variant_id", how="left", validate="one_to_one")
    benchmark_best = (
        consensus.assign(
            benchmark_rank=consensus[["susie_pip", "finemap_pip"]].min(axis=1)
        )
        .sort_values("benchmark_rank", ascending=False)
        .drop_duplicates("rsid")
    )
    benchmark_columns = [
        "rsid",
        "panel",
        "trait",
        "effect_allele",
        "beta",
        "gctb_pip",
        "susie_pip",
        "finemap_pip",
        "susie_finemap_tier",
        "cross_method_tier",
        "k562_foodie_overlap",
        "k562_foodie_footprint",
        "two_oracle_consensus",
        "consensus_class",
        "consensus_direction",
        "consensus_min_q",
        "motif_TF",
        "motif_change",
        "reference_K562_ChIP_support",
        "rE2G_top_target_gene",
        "rE2G_score",
    ]
    base = base.merge(
        benchmark_best[benchmark_columns],
        left_on="variant_id",
        right_on="rsid",
        how="left",
        validate="one_to_one",
    ).drop(columns="rsid")

    base["panel_source"] = "original_13_k562"
    base["experimental_phase"] = "phase_2_full_13"
    base.loc[
        base["variant_id"].isin(
            [
                "rs79548834",
                "rs144204502",
                "rs140674337",
                "rs4332427",
                "rs187500777",
            ]
        ),
        "experimental_phase",
    ] = "phase_1_core"
    base["luciferase_priority"] = np.where(
        base["experimental_phase"].eq("phase_1_core"), "high", "medium"
    )

    existing = set(base["variant_id"])
    extensions = consensus[
        consensus["k562_foodie_overlap"]
        & consensus["susie_finemap_tier"].isin(
            ["high_both_ge_0.5", "supported_both_ge_0.1"]
        )
        & ~consensus["rsid"].isin(existing)
    ].copy()
    extensions["benchmark_rank"] = extensions[["susie_pip", "finemap_pip"]].min(
        axis=1
    )
    extensions = (
        extensions.sort_values(
            ["panel", "benchmark_rank"], ascending=[False, False]
        )
        .drop_duplicates("rsid")
        .reset_index(drop=True)
    )

    extension_records = []
    next_order = int(base["priority_order"].max()) + 1
    for offset, row in enumerate(extensions.itertuples(index=False)):
        is_blood = row.panel == "blood"
        if row.rsid == "rs10898910":
            rationale = (
                "Strong SuSiE/FINEMAP agreement, K562 FOODIE overlap, "
                "two-model predicted loss, and rE2G support for P2RY2."
            )
        elif row.rsid == "rs10749636":
            rationale = (
                "Near-certain SuSiE/FINEMAP signal in a K562 FOODIE footprint "
                "with a strong TRIM58 rE2G link; sequence-model support is currently single-model."
            )
        else:
            rationale = (
                "Cross-method fine-mapping support and K562 FOODIE overlap, but "
                "cell-type relevance and sequence-model evidence remain insufficient."
            )
        extension_records.append(
            {
                "priority_order": next_order + offset,
                "role": (
                    "benchmark_extension" if is_blood else "biochemical_reserve"
                ),
                "variant_id": row.rsid,
                "primary_gene_hypothesis": (
                    row.rE2G_top_target_gene
                    if pd.notna(row.rE2G_top_target_gene)
                    else "unresolved"
                ),
                "max_PIP": max(row.susie_pip, row.finemap_pip),
                "motif_hypothesis": (
                    f"{row.motif_TF} {row.motif_change}"
                    if pd.notna(row.motif_TF)
                    else "TF motif unresolved"
                ),
                "K562_matched_ChIP": (
                    row.reference_K562_ChIP_support
                    if pd.notna(row.reference_K562_ChIP_support)
                    else False
                ),
                "H14CORE": False,
                "best_local_rE2G": (
                    f"{row.rE2G_top_target_gene}={row.rE2G_score:.6f}"
                    if pd.notna(row.rE2G_score)
                    else "Not available"
                ),
                "CRISPR": "Not yet assessed for this benchmark extension",
                "GTEx_or_coloc": "Not yet reassessed for this benchmark extension",
                "AlphaGenome_summary": (
                    f"{row.two_oracle_consensus}; class={row.consensus_class}; "
                    f"direction={row.consensus_direction}"
                ),
                "OpenTargets_summary": "Not yet reassessed",
                "literature_status": "Exact-variant literature review not yet completed",
                "recommendation": rationale,
                "gene_hypothesis": (
                    row.rE2G_top_target_gene
                    if pd.notna(row.rE2G_top_target_gene)
                    else "unresolved"
                ),
                "top_trait": row.trait,
                "trait_full_name": row.trait.replace("_", " ").title(),
                "effect_allele_A1": row.effect_allele,
                "A1Effect": row.beta,
                "predicted_gene_or_regulatory_direction": row.consensus_direction,
                "assumed_gene_to_trait_bridge": "Not yet established",
                "direction_assessment": "Requires allele-level validation",
                "mechanistic_confidence": (
                    "moderate" if is_blood else "low; biochemical reserve"
                ),
                "panel": row.panel,
                "trait": row.trait,
                "effect_allele": row.effect_allele,
                "beta": row.beta,
                "gctb_pip": row.gctb_pip,
                "susie_pip": row.susie_pip,
                "finemap_pip": row.finemap_pip,
                "susie_finemap_tier": row.susie_finemap_tier,
                "cross_method_tier": row.cross_method_tier,
                "k562_foodie_overlap": row.k562_foodie_overlap,
                "k562_foodie_footprint": row.k562_foodie_footprint,
                "two_oracle_consensus": row.two_oracle_consensus,
                "consensus_class": row.consensus_class,
                "consensus_direction": row.consensus_direction,
                "consensus_min_q": row.consensus_min_q,
                "motif_TF": row.motif_TF,
                "motif_change": row.motif_change,
                "reference_K562_ChIP_support": row.reference_K562_ChIP_support,
                "rE2G_top_target_gene": row.rE2G_top_target_gene,
                "rE2G_score": row.rE2G_score,
                "panel_source": (
                    "new_blood_benchmark" if is_blood else "new_biochemical_benchmark"
                ),
                "experimental_phase": (
                    "phase_1_extension" if is_blood else "reserve_after_k562_rescoring"
                ),
                "luciferase_priority": "medium_high" if is_blood else "reserve",
            }
        )

    if extension_records:
        extension_frame = pd.DataFrame(extension_records)
        for column in base.columns:
            if column not in extension_frame:
                extension_frame[column] = np.nan
        for column in extension_frame.columns:
            if column not in base:
                base[column] = np.nan
        base = pd.concat([base, extension_frame[base.columns]], ignore_index=True)

    return base.sort_values("priority_order").reset_index(drop=True)


def format_fraction(value: float) -> str:
    return f"{100 * value:.1f}%"


def to_markdown_table(frame: pd.DataFrame) -> str:
    """Render a compact pipe table without pandas' optional tabulate dependency."""

    def clean(value: object) -> str:
        if pd.isna(value):
            return ""
        return str(value).replace("|", "\\|").replace("\n", " ")

    header = "| " + " | ".join(map(clean, frame.columns)) + " |"
    separator = "| " + " | ".join("---" for _ in frame.columns) + " |"
    rows = [
        "| " + " | ".join(clean(value) for value in row) + " |"
        for row in frame.itertuples(index=False, name=None)
    ]
    return "\n".join([header, separator, *rows])


def make_report(
    summary: pd.DataFrame,
    locus_qc: pd.DataFrame,
    consensus: pd.DataFrame,
    experimental: pd.DataFrame,
    report_path: Path,
) -> None:
    blood = summary.set_index("panel").loc["blood"]
    biochemical = summary.set_index("panel").loc["biochemical"]
    original = experimental[experimental["panel_source"] == "original_13_k562"].copy()
    original["absolute_effect"] = original["A1Effect"].abs()
    largest_original = original.sort_values("absolute_effect", ascending=False).head(5)
    extension = experimental[experimental["panel_source"] != "original_13_k562"]

    qc_display = summary[
        [
            "panel",
            "traits",
            "loci_complete",
            "loci_planned",
            "susie_finemap_same_top_fraction",
            "median_spearman_susie_finemap",
            "variants_susie_finemap_both_ge_0.1",
            "variants_susie_finemap_both_ge_0.5",
            "strict_consensus_rows_in_k562_foodie",
            "gctb_variant_pips_integrated",
        ]
    ].copy()
    qc_display["susie_finemap_same_top_fraction"] = qc_display[
        "susie_finemap_same_top_fraction"
    ].map(format_fraction)
    qc_display["median_spearman_susie_finemap"] = qc_display[
        "median_spearman_susie_finemap"
    ].map(lambda value: f"{value:.3f}")
    qc_display.columns = [
        "Panel",
        "Traits",
        "Complete loci",
        "Planned loci",
        "Same lead",
        "Median rho",
        "Both PIP>=0.1",
        "Both PIP>=0.5",
        "K562 FP rows",
        "GCTB PIPs joined",
    ]

    priority_display = experimental[
        [
            "priority_order",
            "experimental_phase",
            "variant_id",
            "primary_gene_hypothesis",
            "top_trait",
            "effect_allele_A1",
            "A1Effect",
            "max_PIP",
            "motif_hypothesis",
            "luciferase_priority",
        ]
    ].copy()
    priority_display["A1Effect"] = priority_display["A1Effect"].map(
        lambda value: "" if pd.isna(value) else f"{value:.6g}"
    )
    priority_display["max_PIP"] = priority_display["max_PIP"].map(
        lambda value: "" if pd.isna(value) else f"{value:.3f}"
    )
    priority_display.columns = [
        "Order",
        "Phase",
        "Variant",
        "Gene",
        "Trait",
        "Effect allele",
        "Beta",
        "PIP",
        "TF hypothesis",
        "Luciferase",
    ]

    largest_display = largest_original[
        ["variant_id", "top_trait", "effect_allele_A1", "A1Effect", "max_PIP"]
    ].copy()
    largest_display["A1Effect"] = largest_display["A1Effect"].map(
        lambda value: f"{value:.6g}"
    )
    largest_display["max_PIP"] = largest_display["max_PIP"].map(
        lambda value: f"{value:.3f}"
    )
    largest_display.columns = ["Variant", "Trait", "Effect allele", "Beta", "PIP"]

    discordant = locus_qc[locus_qc["qc_grade"] == "discordant"]
    report = f"""# Fine-mapping QC, consensus variants, and experimental priority

Date: 2026-09-06

## Outcome

- The 29-trait blood benchmark is complete for **{int(blood.loci_complete)}/{int(blood.loci_planned)} loci**. SuSiE and FINEMAP select the same lead variant in **{format_fraction(float(blood.susie_finemap_same_top_fraction))}** of loci; median within-locus Spearman correlation is **{blood.median_spearman_susie_finemap:.3f}**.
- Existing blood GCTB GWFM results were joined for **15/29 traits and {int(blood.gctb_loci_compared)}/87 benchmark loci** with complete rsID coverage. All three methods select the same lead in **{int(blood.three_method_same_top_loci)}/{int(blood.gctb_loci_compared)} ({format_fraction(float(blood.three_method_same_top_fraction))})** covered loci; median GCTB-SuSiE and GCTB-FINEMAP PIP correlations are **{blood.median_spearman_gctb_susie:.3f}** and **{blood.median_spearman_gctb_finemap:.3f}**.
- The 28-trait biochemical benchmark contains **{int(biochemical.loci_complete)}/{int(biochemical.loci_planned)} complete selected loci** across {int(biochemical.traits)} traits. SuSiE and FINEMAP select the same lead in **{format_fraction(float(biochemical.susie_finemap_same_top_fraction))}** of loci; median Spearman correlation is **{biochemical.median_spearman_susie_finemap:.3f}**.
- All 28 biochemical traits completed genome-wide GCTB. The matched locus benchmark has 79 loci because rheumatoid factor had no eligible significant locus and female oestradiol had one rather than three. Across these loci, all three methods select the same lead in **{int(biochemical.all_available_methods_same_top_loci)}/79 ({format_fraction(float(biochemical.all_available_methods_same_top_fraction))})**; median GCTB-SuSiE and GCTB-FINEMAP correlations are **{biochemical.median_spearman_gctb_susie:.3f}** and **{biochemical.median_spearman_gctb_finemap:.3f}**.
- GCTB produced full `.snpRes` and genome-wide credible-set output for all 28 traits. Its local credible-set file had zero rows for female oestradiol and rheumatoid factor; this is recorded as a trait-level QC exception, not a failed GCTB run.
- Across the two panels, **{int(summary['variants_susie_finemap_both_ge_0.1'].sum())} variant-trait rows** have PIP >= 0.1 in both SuSiE and FINEMAP, including **{int(summary['variants_susie_finemap_both_ge_0.5'].sum())}** with both PIPs >= 0.5.
- The blood and biochemical tables contain **{int(blood['variants_three_method_pip_ge_0.1'])}** and **{int(biochemical['variants_three_method_pip_ge_0.1'])}** variant-trait rows, respectively, with PIP >= 0.1 in GCTB, SuSiE, and FINEMAP.
- **{len(discordant)} loci** are marked discordant because the lead variants differ and the PIP rankings have Spearman correlation below 0.5. These should not be presented as method-robust fine-mapping results.
- The original 13 K562 candidates remain the main functional-validation panel. The new uniform-prior benchmark contributes **{len(extension)} K562-footprint extensions**; blood-trait extensions can enter phase 1, whereas biochemical candidates remain reserves until K562-specific sequence and target-gene evidence is strengthened.

## Step 1 — fine-mapping QC

{to_markdown_table(qc_display)}

Important qualification: blood `beta` was reconstructed as `Z/sqrt(N)` with fixed N=408,112 to preserve the fine-mapping Z-score. It is a standardized working effect, not the original clinical unit. Biochemical betas retain their source scales, which differ by trait. Raw absolute betas must therefore not be ranked across the two panels as if they shared one unit.

The corrected biochemical collector joins GCTB PIPs after fixing its whitespace-delimited `.snpRes` parser. Blood uses the existing repository collection in `data/GWFM_erythroids/snpRes_hg38`: these are historical GCTB results generated with the official hg19 GCTB LD resources and then lifted to hg38 coordinates. They are a valuable independent comparator, but they are not a strictly matched rerun using the same hg38 UKB 25K LD panel as SuSiE/FINEMAP. The remaining 14 blood traits therefore remain SuSiE/FINEMAP-only.

## Step 2 — consensus variant table

`results/fine_mapping_consensus/consensus_variants.tsv` contains every variant-trait row with PIP >= 0.1 in at least one available method. The primary reproducible label is `susie_finemap_tier`:

- `high_both_ge_0.5`: both SuSiE and FINEMAP PIP >= 0.5.
- `supported_both_ge_0.1`: both PIP >= 0.1.
- `single_method_ge_0.1`: only one of the two methods reaches 0.1.

K562 FOODIE overlap, sequence-oracle consensus, motif/TF evidence, rE2G target links, and membership in the original 13-candidate panel are carried as separate evidence columns. This avoids treating an AI score or a footprint overlap as another statistical fine-mapping posterior.

The uniform-prior benchmark selected only the strongest one to three loci per trait; it was not designed to refit every locus represented by the original 13 K562 candidates. Consequently, the legacy GCTB PIPs attached to the 13 candidates are retained as a separate evidence source rather than silently replaced by missing benchmark values.

## Step 3 — experimental panel

{to_markdown_table(priority_display)}

The first luciferase batch should contain the five core candidates plus the two strong new blood benchmark extensions. The remaining original candidates can be cloned in the same 13-variant panel but interpreted as tiered secondary tests. `rs187500777-HK1` is the positive functional control, not a novel locus.

For the framework-validation claim, luciferase should be paired with orthogonal follow-up for successful constructs: TF occupancy for motif-defined variants, H3K27ac/accessibility, and endogenous target-gene expression after allele editing. A reporter result alone establishes allele-dependent regulatory activity in the plasmid context; it does not by itself prove the endogenous TF-to-gene mechanism.

## Largest effects among the original 13

{to_markdown_table(largest_display)}

The original 13 carry GCTB `A1Effect`, an estimated posterior effect, not the marginal GWAS beta. Their trait scales have not been harmonized. The numerically largest absolute value is `rs144204502` (RBCDW A1Effect -0.111), but neither a cross-trait effect ranking nor a magnitude ratio to Marini `rs112233623` is justified. The earlier one-third comparison is withdrawn. Retrieve original GWAS beta/SE, alleles and transformation metadata before comparing trait effects. `rs79548834` remains a mechanistically relevant candidate on its K562 TF-to-element-to-gene evidence, independently of this effect-size issue.

Historical blood GCTB results derive from a separate REGENIE source, whereas this blood benchmark uses EUR_CELL_2020. The HC/HP mapping is unresolved in repository metadata. Treat the archived joins as provisional cross-dataset comparisons, including the hematocrit/hemoglobin rows. The official GCTB eigen reference has N=10,000 and is distinct from the 25K PLINK panel used for SuSiE/FINEMAP. These comparisons do not isolate differences between methods under identical inputs.

## Assay controls

- Positive locus control: both alleles of `rs187500777-HK1`, reproducing the known AP-1/c-Jun reporter direction.
- Construct controls: empty vector, minimal-promoter-only vector, and a sequence-matched motif-scramble for each TF-defined hero locus.
- Technical design: both orientations when enhancer directionality is uncertain, at least three independent transfections, and multiple biological replicates across days.
- Go/no-go: only advance a variant to endogenous editing if the allelic reporter effect is reproducible and agrees with at least one orthogonal sequence-model or chromatin prediction.

## Files

- Locus-level audit: `results/fine_mapping_consensus/fine_mapping_qc_loci.tsv`
- Panel-level audit: `results/fine_mapping_consensus/fine_mapping_qc_summary.tsv`
- Consensus variants: `results/fine_mapping_consensus/consensus_variants.tsv`
- Experimental panel: `results/fine_mapping_consensus/experimental_panel.tsv`
- Biochemical GCTB status: `results/fine_mapping_consensus/biochemical_gctb_status.tsv`
- Blood GCTB trait coverage: `results/fine_mapping_consensus/blood_gctb_trait_coverage.tsv`
"""
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(report)


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    footprint_index = load_footprints(args.footprints)
    oracle = load_oracle_evidence()
    priority, mechanism = load_existing_priority()

    all_loci = []
    all_candidates = []
    summaries = []
    gctb_status_path = args.input_dir / "biochemical_gctb_status.tsv"
    gctb_status = (
        pd.read_csv(gctb_status_path, sep="\t")
        if gctb_status_path.is_file()
        else None
    )
    blood_gctb_coverage_path = (
        args.input_dir / "blood_three_method_download" / "gctb_trait_coverage.tsv"
    )
    blood_gctb_coverage = (
        pd.read_csv(blood_gctb_coverage_path, sep="\t")
        if blood_gctb_coverage_path.is_file()
        else None
    )

    for panel in ("blood", "biochemical"):
        locus_path = best_available_input(
            args.input_dir, panel, "locus_method_comparison"
        )
        variant_path = best_available_input(
            args.input_dir, panel, "variant_pip_comparison"
        )
        status_path = best_available_input(args.input_dir, panel, "status")
        loci = add_locus_qc(pd.read_csv(locus_path, sep="\t"), panel)
        status = pd.read_csv(status_path, sep="\t")
        candidates = read_candidate_variants(variant_path, panel)
        candidates = annotate_footprint_overlap(candidates, footprint_index)
        all_loci.append(loci)
        all_candidates.append(candidates)
        summaries.append(
            summarize_panel(
                panel,
                loci,
                status,
                candidates,
                gctb_status if panel == "biochemical" else None,
            )
        )

    locus_qc = pd.concat(all_loci, ignore_index=True)
    consensus = pd.concat(all_candidates, ignore_index=True)
    consensus = consensus.merge(
        oracle, left_on="rsid", right_on="variant_id", how="left", validate="many_to_one"
    )
    consensus["original_13_candidate"] = consensus["rsid"].isin(priority["variant_id"])
    consensus["original_priority_order"] = consensus["rsid"].map(
        priority.set_index("variant_id")["priority_order"]
    )
    tier_order = {
        "high_both_ge_0.5": 0,
        "supported_both_ge_0.1": 1,
        "single_method_ge_0.1": 2,
        "below_0.1": 3,
    }
    consensus["_tier_order"] = consensus["susie_finemap_tier"].map(tier_order)
    consensus = consensus.sort_values(
        [
            "_tier_order",
            "k562_foodie_overlap",
            "min_available_pip",
            "mean_available_pip",
            "absolute_beta",
        ],
        ascending=[True, False, False, False, False],
    ).drop(columns="_tier_order")

    summary = pd.DataFrame(summaries)
    experimental = build_experimental_panel(consensus, priority, mechanism)

    summary.to_csv(
        args.output_dir / "fine_mapping_qc_summary.tsv", sep="\t", index=False
    )
    locus_qc.to_csv(
        args.output_dir / "fine_mapping_qc_loci.tsv", sep="\t", index=False
    )
    consensus.to_csv(
        args.output_dir / "consensus_variants.tsv", sep="\t", index=False
    )
    experimental.to_csv(
        args.output_dir / "experimental_panel.tsv", sep="\t", index=False
    )
    if gctb_status is not None:
        gctb_status.to_csv(
            args.output_dir / "biochemical_gctb_status.tsv", sep="\t", index=False
        )
    if blood_gctb_coverage is not None:
        blood_gctb_coverage.to_csv(
            args.output_dir / "blood_gctb_trait_coverage.tsv", sep="\t", index=False
        )
    make_report(summary, locus_qc, consensus, experimental, args.report)
    print(
        f"Wrote {len(locus_qc)} locus QC rows, {len(consensus)} candidate rows, "
        f"and {len(experimental)} experimental-panel rows"
    )


if __name__ == "__main__":
    main()
