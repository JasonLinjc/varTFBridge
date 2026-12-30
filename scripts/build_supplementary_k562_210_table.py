#!/usr/bin/env python3
"""Build publication-ready Supplementary Tables S1 (210) and S2 (44) for K562 candidates."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


TIER_ORDER = {
    "Tier1A_Adaptive_Localized_3of3": 1,
    "Tier1B_Adaptive_Localized_2of2_SuSiE_NA": 2,
    "Tier2A_Mismatch_Sensitive_Fixed_Rescue": 3,
    "Tier2B_Credible_Qualified": 4,
    "Tier3A_Broad_MultiMember_CS": 5,
    "Tier3B_Discordant_or_Dropout": 6,
}

PRIORITIZED_TIERS = {
    "Tier1A_Adaptive_Localized_3of3",
    "Tier1B_Adaptive_Localized_2of2_SuSiE_NA",
    "Tier2A_Mismatch_Sensitive_Fixed_Rescue",
    "Tier2B_Credible_Qualified",
}

CHORUS_COLS = [
    "is_SNV",
    "scope_state",
    "coding_overlap",
    "UTR_overlap",
    "splice_flags",
    "noncoding_exon_overlap",
    "usable_TFs",
    "matched_chip_TFs",
    "expressed_target_genes",
    "other_target_genes",
    "ai_status",
    "family_directions",
    "DNASE_primary_effect",
    "DNASE_direction",
    "ATAC_primary_effect",
    "ATAC_direction",
    "legnet_primary_effect",
    "legnet_direction",
    "selected_gwas_beta_alt",
    "supported_chain",
    "supported_chain_with_chip",
    "OT_lookup_status",
    "OT_rsid_confirmed",
    "OT_max_label_matched_PIP",
    "OT_max_PIP_trait",
    "OT_max_PIP_QC_flagged",
    "OT_rE2G_genes_L2G_ge05",
    "OT_scope_genes_coloc_h4_ge08",
    "OT_scope_gene_strong_coloc_biosamples",
    "OT_scope_gene_strong_coloc_explicit_erythroid_or_K562",
    "OT_scope_gene_strong_coloc_blood_or_immune",
    "OT_comparison_status",
    "OT_source_state",
    "OT_interpretation",
]

GPN_AG_COLS = [
    "gpn_P_status",
    "gpn_P_llr_calibrated",
    "gpn_M_llr_calibrated",
    "gpn_V_llr_calibrated",
    "GPN_P_nonFP_DNase_union_percentile",
    "AG_ATAC_primary",
    "AG_ATAC_direction",
    "AG_DNASE_primary",
    "AG_DNASE_direction",
    "AG_motif_matched_TFs",
    "AG_accessibility_interpretation",
    "current_key_gaps",
]

S2_CURATED_COLS = [
    "genetic_priority_tier_v2",
    "tier_rule_version",
    "rsid",
    "variant_key",
    "variant_hg38",
    "trait",
    "locus_id",
    "fp_id",
    "fp_start0",
    "fp_end0",
    "in_screen462_any_trait",
    "in_screen462_same_trait",
    "screen462_traits",
    "frozen_tier",
    "scientific_qc",
    "regional_qc",
    "ld_status",
    "rsp_status",
    "rsp_supported",
    "n_reg_methods_avail",
    "n_reg_methods_member",
    "eff_score",
    "eff_cs_size",
    "eff_fp_cs_weight",
    "eff_lead_in_fp",
    "score",
    "member",
    "converged",
    "K",
    "vare",
    "cs_size",
    "f001_score",
    "f001_cs_size",
    "f001_converged",
    "f01_score",
    "f01_cs_size",
    "f01_converged",
    "FINEMAP_pip",
    "FINEMAP_target_cs_sizes",
    "SuSiE_pip",
    "SuSiE_target_cs_sizes",
    "susie_status",
    "gctb_pip_separate",
    "gctb_missing_reason",
    "gctb_trait_qc_flag",
    "gctb_global_rhat_flags",
    "gctb_nonfinite_parameter_sd",
    "selected_gwas_beta_alt",
    "is_SNV",
    "scope_state",
    "noncoding_scope_class",
    "coding_or_canonical_splice_flag",
    "vep_most_severe",
    "vep_transcript_details",
    "phyloP100way",
    "phastCons100way",
    "usable_TFs",
    "matched_chip_TFs",
    "expressed_target_genes",
    "other_target_genes",
    "ai_status",
    "family_directions",
    "DNASE_primary_effect",
    "DNASE_direction",
    "ATAC_primary_effect",
    "ATAC_direction",
    "legnet_primary_effect",
    "legnet_direction",
    "AG_ATAC_primary",
    "AG_ATAC_direction",
    "AG_DNASE_primary",
    "AG_DNASE_direction",
    "AG_motif_matched_TFs",
    "AG_accessibility_interpretation",
    "gpn_P_status",
    "gpn_P_llr_calibrated",
    "gpn_M_llr_calibrated",
    "gpn_V_llr_calibrated",
    "GPN_P_nonFP_DNase_union_percentile",
    "supported_chain",
    "supported_chain_with_chip",
    "OT_lookup_status",
    "OT_rsid_confirmed",
    "OT_max_label_matched_PIP",
    "OT_max_PIP_trait",
    "OT_max_PIP_QC_flagged",
    "OT_cohort_independence",
    "OT_rE2G_genes_L2G_ge05",
    "OT_scope_genes_coloc_h4_ge08",
    "OT_scope_gene_strong_coloc_biosamples",
    "OT_scope_gene_strong_coloc_explicit_erythroid_or_K562",
    "OT_scope_gene_strong_coloc_blood_or_immune",
    "OT_comparison_status",
    "OT_source_state",
    "lit_screen_status",
    "pubmed_hits",
    "pmc_fulltext_hits",
    "lit_top_ids",
    "lit_top_titles",
    "alphagenome_atlas_k562_url",
    "current_key_gaps",
    "qc_tags",
]


def read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open("rt", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        cols = list(reader.fieldnames or [])
        rows = list(reader)
    return cols, rows


def index_by_variant_key(rows: list[dict[str, str]], label: str) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    for row in rows:
        vk = row["variant_key"]
        if vk in out:
            raise ValueError(f"Duplicate variant_key in {label}: {vk}")
        out[vk] = row
    return out


def clean_val(val: str | None) -> str:
    if val is None or val.strip() == "":
        return "NA"
    return val


def safe_float_desc(val: str) -> float:
    try:
        return -float(val)
    except (ValueError, TypeError):
        return 1.0


def build_tables(repo_root: Path) -> tuple[int, int]:
    r210_dir = repo_root / "reports" / "k562_210_rsparsepro_20261125"
    v2_cols, v2_rows = read_tsv(r210_dir / "tiered_genetic_candidates_v2.tsv")
    _, vep_rows = read_tsv(r210_dir / "tier12_vep_conservation_v2.tsv")
    _, lit_rows = read_tsv(r210_dir / "tier12_pubmed_pmc_literature_screen.tsv")
    _, ovl_rows = read_tsv(r210_dir / "screen462_overlap_map.tsv")
    _, ch_rows = read_tsv(
        repo_root / "reports" / "agent_chorus210_20261106" / "latest_main_7f0698e" / "all210_evidence_overlay.tsv"
    )
    _, gp_rows = read_tsv(
        repo_root / "reports" / "foodie210_gpn_alphagenome_20261106" / "release" / "all210_readable.tsv"
    )
    _, ot_pg_rows = read_tsv(
        repo_root / "reports" / "cs210_opentargets_20261105" / "priority_gene_comparison.tsv"
    )
    ot_indep_by_rsid: dict[str, set[str]] = {}
    for pg in ot_pg_rows:
        if pg.get("cohort_independence", "").strip():
            ot_indep_by_rsid.setdefault(pg["rsid"], set()).add(pg["cohort_independence"].strip())

    v2_keys = {r["variant_key"] for r in v2_rows}
    if len(v2_rows) != 210 or len(v2_keys) != 210:
        raise ValueError(f"Expected 210 unique variant_keys in v2 table, got {len(v2_rows)} / {len(v2_keys)}")

    vep_map = index_by_variant_key(vep_rows, "tier12_vep_conservation_v2")
    lit_map = index_by_variant_key(lit_rows, "tier12_pubmed_pmc_literature_screen")
    ovl_map = index_by_variant_key(ovl_rows, "screen462_overlap_map")
    ch_map = index_by_variant_key(ch_rows, "all210_evidence_overlay")
    gp_map = index_by_variant_key(gp_rows, "all210_readable")

    for name, mp in [("screen462_overlap_map", ovl_map), ("all210_evidence_overlay", ch_map), ("all210_readable", gp_map)]:
        if set(mp.keys()) != v2_keys:
            raise ValueError(f"Key mismatch between tiered_genetic_candidates_v2 and {name}")

    added_cols = [
        "coding_or_canonical_splice_flag",
        "variant_hg38",
        "in_screen462_any_trait",
        "in_screen462_same_trait",
        "screen462_traits",
        "phyloP100way",
        "phastCons100way",
        "alphagenome_atlas_k562_url",
        *CHORUS_COLS,
        "OT_cohort_independence",
        *GPN_AG_COLS,
        "lit_screen_status",
        "pubmed_hits",
        "pmc_fulltext_hits",
        "lit_top_ids",
        "lit_top_titles",
    ]
    if len(set(v2_cols) & set(added_cols)) != 0:
        raise ValueError(f"Column collision: {set(v2_cols) & set(added_cols)}")

    s1_cols = [*v2_cols, *added_cols]
    s1_rows: list[dict[str, str]] = []

    for base in v2_rows:
        vk = base["variant_key"]
        if base["trait"] != ch_map[vk]["selected_trait"] or base["trait"] != gp_map[vk]["selected_trait"]:
            raise ValueError(f"Trait mismatch for {vk}")

        row = dict(base)
        vep = vep_map.get(vk)
        lit = lit_map.get(vk)
        ovl = ovl_map[vk]
        ch = ch_map[vk]
        gp = gp_map[vk]

        scope_cls = base["noncoding_scope_class"]
        if scope_cls == "coding_or_canonical_splice":
            row["coding_or_canonical_splice_flag"] = "True"
        elif scope_cls in ("not_assessed", "", "NA"):
            row["coding_or_canonical_splice_flag"] = "NA"
        else:
            row["coding_or_canonical_splice_flag"] = "False"
        row["variant_hg38"] = vep["variant_hg38"] if vep else f"chr{vk}"
        row["in_screen462_any_trait"] = ovl["in_screen462_any_trait"]
        row["in_screen462_same_trait"] = ovl["in_screen462_same_trait"]
        row["screen462_traits"] = clean_val(ovl["screen462_traits"])
        row["phyloP100way"] = clean_val(vep["phyloP100way"]) if vep else "NA"
        row["phastCons100way"] = clean_val(vep["phastCons100way"]) if vep else "NA"
        row["alphagenome_atlas_k562_url"] = clean_val(vep["alphagenome_atlas_k562_url"]) if vep else "NA"

        for col in CHORUS_COLS:
            row[col] = clean_val(ch[col])
        indep_vals = sorted(ot_indep_by_rsid.get(base["rsid"], set()))
        row["OT_cohort_independence"] = "; ".join(indep_vals) if indep_vals else "NA"
        for col in GPN_AG_COLS:
            row[col] = clean_val(gp[col])

        if lit:
            row["lit_screen_status"] = clean_val(lit["query_status"])
            row["pubmed_hits"] = clean_val(lit["pubmed_hits"])
            row["pmc_fulltext_hits"] = clean_val(lit["pmc_fulltext_hits"])
            row["lit_top_ids"] = clean_val(lit["top_ids"])
            row["lit_top_titles"] = clean_val(lit["top_titles"])
        else:
            row["lit_screen_status"] = "not_screened_tier3"
            row["pubmed_hits"] = "NA"
            row["pmc_fulltext_hits"] = "NA"
            row["lit_top_ids"] = "NA"
            row["lit_top_titles"] = "NA"

        s1_rows.append(row)

    out_dir = repo_root / "manuscript" / "foodie_integrative_analysis_20261123" / "supplementary_tables"
    out_dir.mkdir(parents=True, exist_ok=True)

    s1_path = out_dir / "Supplementary_Table_S1_K562_210_candidates.tsv"
    with s1_path.open("wt", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=s1_cols, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(s1_rows)

    missing_s2 = [c for c in S2_CURATED_COLS if c not in s1_cols]
    if missing_s2:
        raise ValueError(f"S2 columns missing from S1: {missing_s2}")

    s2_rows = [r for r in s1_rows if r["genetic_priority_tier_v2"] in PRIORITIZED_TIERS]
    s2_rows.sort(
        key=lambda r: (
            TIER_ORDER[r["genetic_priority_tier_v2"]],
            safe_float_desc(r["eff_score"]),
            r["variant_key"],
        )
    )
    s2_path = out_dir / "Supplementary_Table_S2_K562_44_prioritized.tsv"
    with s2_path.open("wt", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=S2_CURATED_COLS,
            extrasaction="ignore",
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(s2_rows)

    return len(s1_rows), len(s2_rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=Path(__file__).resolve().parent.parent,
    )
    args = parser.parse_args()
    n_s1, n_s2 = build_tables(args.repo_root)
    print(f"Wrote S1 ({n_s1} rows) and S2 ({n_s2} rows)")


if __name__ == "__main__":
    main()
