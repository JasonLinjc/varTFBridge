#!/usr/bin/env python3
"""Build aligned directional evidence table (S3) for main-text case studies."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


S3_COLS = [
    "rsid",
    "variant_key",
    "variant_hg38",
    "ref_allele",
    "alt_allele",
    "effect_allele_reported",
    "trait",
    "locus_id",
    "target_gene_or_feature",
    "gene_strand",
    "transcript_or_tss_id",
    "evidence_category",
    "evidence_subtype",
    "assay_or_model_version",
    "tissue_or_cell_context",
    "quantitative_value",
    "direction_for_effect_allele",
    "uncertainty_or_qc_flag",
    "source_file",
    "interpretation_boundary",
]

CASE_META = {
    "rs144204502": {
        "variant_hg38": "chr17:78187152:C>T",
        "ref": "C",
        "alt": "T",
        "motif_summary": (
            "allele_aware_rescan: E2F6(12.32->8.68 loss), E2F8(13.53->8.22 loss), "
            "TFDP1(10.49->5.77 loss), NFIX(loss), ZIC2(gain); "
            "component_ENCODE_ChIP=E2F6(ENCFF831NDQ);E2F8(ENCFF171WWF);TFDP1(ENCFF044IDV)"
        ),
        "motif_dir": "mixed_E2F_TFDP_NFIX_loss_ZIC2_gain",
        "motif_source": "reports/rs10133795_chain_comparison_20261106/review_zh.md; reports/agent_chorus210_20261106/latest_main_7f0698e/all210_evidence_overlay.tsv",
        "ase_source": "reports/TK1_TNPO1_direction_transcript_20261105/review.md",
    },
    "rs10133795": {
        "variant_hg38": "chr14:23280407:A>T",
        "ref": "A",
        "alt": "T",
        "motif_summary": (
            "original_FOODIE=no_significant_motif; allele_aware_rescan: GATA1(6.46->11.40 gain), "
            "GATA2(6.40->12.98 gain), TAL1::GATA1(1.83->15.10 gain), TRPS1(gain), "
            "HMBOX1(7.82->2.28 loss), ZNF652(loss); "
            "separate_component_ENCODE_ChIP=GATA1(ENCFF657CTC);TAL1(ENCFF852ZRK);GATA2(ENCFF772OKO);HMBOX1(ENCFF718DFX)"
        ),
        "motif_dir": "mixed_GATA_TAL1_TRPS1_gain_HMBOX1_ZNF652_loss",
        "motif_source": "reports/rs10133795_chain_comparison_20261106/review_zh.md; reports/agent_chorus210_20261106/latest_main_7f0698e/all210_evidence_overlay.tsv",
        "ase_source": "reports/rs10133795_chain_comparison_20261106/review_zh.md",
    },
    "rs187500777": {
        "variant_hg38": "chr10:69315762:A>G",
        "ref": "A",
        "alt": "G",
        "motif_summary": (
            "REF(A)-active ALT(G)-loss (JUN, FOS::JUN, MAFK, BACH1; full list in target_gene_or_feature); "
            "26file_frozen_ChIP_subset=none_in_26file_frozen_subset "
            "(broader ENCODE K562 narrowPeaks contain regional JUN/JUNB/JUND/FOS/FOSL1/MAFK/MAFF/MAFG/BACH1/NFE2 peaks)"
        ),
        "motif_dir": "loss",
        "motif_source": "reports/agent_chorus210_20261106/latest_main_7f0698e/all210_evidence_overlay.tsv; reports/homez_hk1_manuscript_20261110/hk1_results_and_caption.md",
        "ase_source": "reports/homez_hk1_manuscript_20261110/hk1_results_and_caption.md",
    },
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("rt", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def add_row(rows: list[dict[str, str]], **kwargs: str) -> None:
    row = {col: kwargs.get(col, "NA") for col in S3_COLS}
    rows.append(row)


def fmt_sign_from_float(val: str) -> str:
    x = float(val)
    if x > 0:
        return "increase"
    if x < 0:
        return "decrease"
    return "no_change"


def fmt_pct_range(lo: str, hi: str) -> str:
    return f"{float(lo) * 100:.1f}% to {float(hi) * 100:.1f}%"


def parse_cage_sign(val: str) -> str:
    v = val.strip()
    if v == "1":
        return "gain (ALT > REF)"
    if v == "-1":
        return "loss (ALT < REF)"
    if v == "0":
        return "no_change"
    return "NA"


def build_s3(repo_root: Path, tsv_path: Path) -> tuple[list[dict[str, str]], list[str]]:
    v2_map = {
        r["rsid"]: r
        for r in read_tsv(repo_root / "reports" / "k562_210_rsparsepro_20261125" / "tiered_genetic_candidates_v2.tsv")
        if r["rsid"] in CASE_META
    }
    reg_map = {
        r["locus"]: r
        for r in read_tsv(repo_root / "reports" / "k562_210_rsparsepro_20261125" / "regions.tsv")
    }
    ch_map = {
        r["rsid"]: r
        for r in read_tsv(repo_root / "reports" / "agent_chorus210_20261106" / "latest_main_7f0698e" / "all210_evidence_overlay.tsv")
        if r["rsid"] in CASE_META
    }
    gp_map = {
        r["rsid"]: r
        for r in read_tsv(repo_root / "reports" / "foodie210_gpn_alphagenome_20261106" / "release" / "all210_readable.tsv")
        if r["rsid"] in CASE_META
    }
    ag_map = {
        r["variant_key"]: r
        for r in read_tsv(repo_root / "reports" / "foodie210_gpn_alphagenome_20261106" / "final" / "fresh_vs_cached_AlphaGenome.tsv")
    }
    ledger_rows = read_tsv(
        repo_root / "reports" / "three_case_promoter_integration_20261109" / "v2" / "promoter_transcript_ledger.tsv"
    )
    comp_genes_rows = read_tsv(
        repo_root / "reports" / "rs10133795_chain_comparison_20261106" / "comparison" / "all_competing_genes.tsv"
    )
    gtex_rows = read_tsv(
        repo_root / "reports" / "TK1_TNPO1_direction_transcript_20261105" / "GTEx_allele_direction.tsv"
    )
    bp_rows = read_tsv(
        repo_root / "reports" / "TK1_TNPO1_direction_transcript_20261105" / "BLUEPRINT_raw_allele_rows.tsv"
    )
    ot_json = json.loads(
        (repo_root / "reports" / "TK1_TNPO1_chain_review_20261105" / "OpenTargets_MCP_QTL_audit.json").read_text(
            encoding="utf-8"
        )
    )
    ot_gene_rows = read_tsv(repo_root / "reports" / "cs210_opentargets_20261105" / "priority_gene_comparison.tsv")
    hk1_ep_rows = read_tsv(
        repo_root / "reports" / "hk1_motif_splice_20261109" / "completed_20261109" / "review" / "endpoint_ranges.tsv"
    )
    hk1_joint_rows = read_tsv(
        repo_root / "reports" / "hk1_motif_splice_20261109" / "completed_20261109" / "review" / "joint_group_counts.tsv"
    )
    ag2_rows = read_tsv(
        repo_root / "reports" / "core5_alphagenome2_sensitivity_20261218" / "summary_core5_ag2_vs_ag1.tsv"
    )

    out_rows: list[dict[str, str]] = []

    for rsid in ["rs144204502", "rs10133795", "rs187500777"]:
        meta = CASE_META[rsid]
        v2 = v2_map[rsid]
        ch = ch_map[rsid]
        gp = gp_map[rsid]
        ag = ag_map[v2["variant_key"]]
        reg = reg_map[v2["locus_id"]]
        vk = v2["variant_key"]
        vhg38 = meta["variant_hg38"]
        ref = meta["ref"]
        alt = meta["alt"]
        tr = v2["trait"]
        loc = v2["locus_id"]

        common = dict(
            rsid=rsid,
            variant_key=vk,
            variant_hg38=vhg38,
            ref_allele=ref,
            alt_allele=alt,
            trait=tr,
            locus_id=loc,
        )

        # 1. GWAS & Fine-mapping
        add_row(
            out_rows,
            **common,
            effect_allele_reported=alt,
            target_gene_or_feature=f"{tr} trait association",
            gene_strand="NA",
            transcript_or_tss_id="NA",
            evidence_category="GWAS_Finemapping",
            evidence_subtype="GWAS_ALT_effect_beta",
            assay_or_model_version=f"UKB REGENIE regional GWAS (hg38; n_snps={reg['n']}; harmonized to UKB Random25K EUR LD)",
            tissue_or_cell_context=f"UKB_EUR_{tr}",
            quantitative_value=f"beta={ch['selected_gwas_beta_alt']}",
            direction_for_effect_allele=fmt_sign_from_float(ch["selected_gwas_beta_alt"]),
            uncertainty_or_qc_flag=v2["scientific_qc"],
            source_file="reports/k562_210_rsparsepro_20261125/regions.tsv; reports/agent_chorus210_20261106/latest_main_7f0698e/all210_evidence_overlay.tsv",
            interpretation_boundary="Effect allele aligned to GRCh38 ALT on + strand; regional GWAS distinct from EUR_CELL_2020 N=408,112 S-LDSC inputs",
        )
        if rsid == "rs187500777":
            rsp_detail = (
                f"RSparsePro_adap={v2['eff_score']} (CS={v2['eff_cs_size']}, rank={v2['target_local_rank']}, "
                f"lead={v2['leads']}); RSparsePro_f001={v2['f001_score']} (CS={v2['f001_cs_size']}, co_lead=True); "
                f"RSparsePro_f01={v2['f01_score']} (CS={v2['f01_cs_size']}, co_lead=True)"
            )
        else:
            rsp_detail = f"RSparsePro_eff={v2['eff_score']} (CS={v2['eff_cs_size']}, rank={v2['target_local_rank']})"
        add_row(
            out_rows,
            **common,
            effect_allele_reported="variant_level_PIP",
            target_gene_or_feature=v2["fp_id"],
            gene_strand="NA",
            transcript_or_tss_id="NA",
            evidence_category="GWAS_Finemapping",
            evidence_subtype="Multi_method_finemapping_tier",
            assay_or_model_version="FINEMAP / SuSiE / RSparsePro (UKB25K EUR LD); GCTB GWFM (UKB10K LD)",
            tissue_or_cell_context=f"K562_footprint_projection_{tr}",
            quantitative_value=(
                f"tier={v2['genetic_priority_tier_v2']}; FINEMAP={v2['FINEMAP_pip']}; "
                f"SuSiE={v2['SuSiE_pip']}; {rsp_detail}; GCTB={v2['gctb_pip_separate']}"
            ),
            direction_for_effect_allele="not_applicable",
            uncertainty_or_qc_flag=f"gctb_trait_qc={v2['gctb_trait_qc_flag']}; {v2['scientific_qc']}",
            source_file="reports/k562_210_rsparsepro_20261125/tiered_genetic_candidates_v2.tsv",
            interpretation_boundary="PIPs kept separate across methods; GCTB uses overlapping UKB summary data, not independent replication",
        )
        if rsid == "rs187500777":
            add_row(
                out_rows,
                rsid=rsid,
                variant_key=vk,
                variant_hg38=vhg38,
                ref_allele=ref,
                alt_allele=alt,
                effect_allele_reported="variant_level_PIP",
                trait="MCV",
                locus_id="MCV_sensitivity_archived",
                target_gene_or_feature=v2["fp_id"],
                gene_strand="NA",
                transcript_or_tss_id="NA",
                evidence_category="GWAS_Finemapping",
                evidence_subtype="Archived_MCV_kmax_sensitivity_failure",
                assay_or_model_version="FINEMAP sensitivity searches (kmax=10, 20, 30)",
                tissue_or_cell_context="UKB_EUR_MCV",
                quantitative_value=(
                    "7/9 completed MCV searches all cap-saturated (posterior_at_cap=1.0: "
                    "3x kmax=10, 3x kmax=20, 1x kmax=30); k30_rep3 alone carried 522 negative-h2 "
                    "and 49,997 missing-SD configs; k30_rep3 target PIP=2.19727e-15"
                ),
                direction_for_effect_allele="not_applicable",
                uncertainty_or_qc_flag="cap_saturated_numerical_anomaly_not_usable_to_exclude",
                source_file="reports/candidate_stability_followup_20261105/status_20261105T062337Z/review_zh.md",
                interpretation_boundary="MCV sensitivity failure preserved separately; extremely low MCV PIP does not exclude the RC signal",
            )

        # 2. Motif & Regional ChIP
        add_row(
            out_rows,
            **common,
            effect_allele_reported=alt,
            target_gene_or_feature=ch["usable_TFs"],
            gene_strand="NA",
            transcript_or_tss_id=v2["fp_id"],
            evidence_category="Motif_TF_Occupancy",
            evidence_subtype="Allele_aware_motif_and_regional_ChIP",
            assay_or_model_version="JASPAR2026 FIMO + ENCODE K562 IDR ChIP-seq",
            tissue_or_cell_context="K562",
            quantitative_value=meta["motif_summary"],
            direction_for_effect_allele=meta["motif_dir"],
            uncertainty_or_qc_flag="TF_identity_competition_retained",
            source_file=meta["motif_source"],
            interpretation_boundary="Regional component ChIP peaks measure locus occupancy, not heterocomplex formation or allele-specific binding; opposing competing motifs preserved",
        )

        # 3. Sequence models: Chorus
        add_row(
            out_rows,
            **common,
            effect_allele_reported=alt,
            target_gene_or_feature=v2["fp_id"],
            gene_strand="NA",
            transcript_or_tss_id="NA",
            evidence_category="Sequence_Model_Chorus",
            evidence_subtype="Chorus_K562_DNASE_ATAC_LegNet",
            assay_or_model_version="Chorus (cherimoya, chrombpnet, legnet, malinois)",
            tissue_or_cell_context="K562",
            quantitative_value=(
                f"DNASE={ch['DNASE_primary_effect']} ({ch['DNASE_direction']}); "
                f"ATAC={ch['ATAC_primary_effect']} ({ch['ATAC_direction']}); "
                f"LegNet={ch['legnet_primary_effect']} ({ch['legnet_direction']}); "
                f"families={ch['family_directions']}"
            ),
            direction_for_effect_allele=ch["DNASE_direction"],
            uncertainty_or_qc_flag=ch["ai_status"],
            source_file="reports/agent_chorus210_20261106/latest_main_7f0698e/all210_evidence_overlay.tsv",
            interpretation_boundary="Computational sequence-model chromatin/reporter accessibility predictions; not experimental binding or expression",
        )

        # 4. Sequence models: AlphaGenome accessibility
        add_row(
            out_rows,
            **common,
            effect_allele_reported=alt,
            target_gene_or_feature=v2["fp_id"],
            gene_strand="NA",
            transcript_or_tss_id="NA",
            evidence_category="Sequence_Model_AlphaGenome",
            evidence_subtype="AlphaGenome_K562_DNASE_ATAC",
            assay_or_model_version=f"direct AlphaGenome PyTorch (ckpt {ag['AG_checkpoint_sha256'][:12]}, 1Mb)",
            tissue_or_cell_context="K562",
            quantitative_value=(
                f"AG_DNASE={ag['AG_DNASE_primary']} ({ag['AG_DNASE_direction']}, range {ag['AG_DNASE_min']}..{ag['AG_DNASE_max']}); "
                f"AG_ATAC={ag['AG_ATAC_primary']} ({ag['AG_ATAC_direction']}, range {ag['AG_ATAC_min']}..{ag['AG_ATAC_max']})"
            ),
            direction_for_effect_allele=ag["AG_DNASE_direction"],
            uncertainty_or_qc_flag=ag["AG_accessibility_interpretation"],
            source_file="reports/foodie210_gpn_alphagenome_20261106/final/fresh_vs_cached_AlphaGenome.tsv",
            interpretation_boundary="Direct local AlphaGenome PyTorch REF vs ALT chromatin accessibility prediction",
        )

        # 5. Sequence models: GPN-MSA
        gpn_p = gp["gpn_P_llr_calibrated"]
        gpn_dir = "NA"
        if gpn_p:
            px = float(gpn_p)
            gpn_dir = "negative_LLR" if px < 0 else ("positive_LLR" if px > 0 else "zero_LLR")
        add_row(
            out_rows,
            **common,
            effect_allele_reported=alt,
            target_gene_or_feature=vhg38,
            gene_strand="NA",
            transcript_or_tss_id="NA",
            evidence_category="Sequence_Model_GPN_MSA",
            evidence_subtype="GPN_MSA_calibrated_LLR",
            assay_or_model_version="GPN-MSA (P/M/V calibrated)",
            tissue_or_cell_context="Cross-species alignment (cell-agnostic)",
            quantitative_value=(
                f"status={gp['gpn_P_status']}; P={gp['gpn_P_llr_calibrated'] or 'NA'}; "
                f"M={gp['gpn_M_llr_calibrated'] or 'NA'}; V={gp['gpn_V_llr_calibrated'] or 'NA'}; "
                f"pct_P={gp['GPN_P_nonFP_DNase_union_percentile'] or 'NA'}"
            ),
            direction_for_effect_allele=gpn_dir,
            uncertainty_or_qc_flag=gp["gpn_P_status"],
            source_file="reports/foodie210_gpn_alphagenome_20261106/release/all210_readable.tsv",
            interpretation_boundary="Relative evolutionary constraint LLR; cell-type agnostic, not an ancestral-state assignment or expression direction",
        )

        # 6. Promoter-level AlphaGenome CAGE & RNA & K562 TPM from promoter_transcript_ledger
        case_ledgers = [l for l in ledger_rows if l["rsid"] == rsid]
        for ld in case_ledgers:
            sign_label = parse_cage_sign(ld["local_CAGE_original_sign"])
            if ld["api_same_CAGE_endpoint_available"] == "True":
                model_ver = "AlphaGenome local PyTorch (+/-128, 0bp shifts) & official API REF/ALT crosscheck"
                api_str = (
                    f"api_ALT_REF={float(ld['api_CAGE_ALT_REF_min']):.3f}..{float(ld['api_CAGE_ALT_REF_max']):.3f} "
                    f"(agrees={ld['api_direction_agrees']})"
                )
            else:
                model_ver = "AlphaGenome local PyTorch (+/-128, 0bp shifts; official API crosscheck not run)"
                api_str = "api_crosscheck=not_run"
            if rsid == "rs187500777":
                qc_note = (
                    f"promoter_ledger_splice_status={ld['splice_under_motif_edit']} "
                    f"(superseded_by_hk1_motif_splice_20261109_522of522_completed); mapping={ld['mapping_states']}"
                )
                boundary = (
                    "Early promoter ledger evaluated TSS CAGE and gene exon-union RNA before dedicated "
                    "hk1_motif_splice_20261109 completed 522/522 motif-edited junction/donor predictions"
                )
            else:
                qc_note = f"splice_under_motif_edit={ld['splice_under_motif_edit']}; mapping={ld['mapping_states']}"
                boundary = ld["conclusion_scope"]
            add_row(
                out_rows,
                **common,
                effect_allele_reported=alt,
                target_gene_or_feature=ld["gene"],
                gene_strand=ld["strand"],
                transcript_or_tss_id=f"{ld['transcript_ids']} ({ld['endpoint_id']}, dist={ld['SNP_relative_to_TSS_transcription_bp']}bp)",
                evidence_category="Sequence_Model_AlphaGenome",
                evidence_subtype="Promoter_CAGE_and_motif_edit_attenuation",
                assay_or_model_version=model_ver,
                tissue_or_cell_context="K562 strand-matched TSS +/-250bp",
                quantitative_value=(
                    f"unedited_sign={ld['local_CAGE_original_sign']}; "
                    f"motif_edit_CAGE_atten={fmt_pct_range(ld['motif_attenuation_min'], ld['motif_attenuation_max'])}; "
                    f"flank_atten={fmt_pct_range(ld['flank_attenuation_min'], ld['flank_attenuation_max'])}; "
                    f"RNA_motif_atten={fmt_pct_range(ld['RNA_motif_attenuation_min'], ld['RNA_motif_attenuation_max'])}; {api_str}"
                ),
                direction_for_effect_allele=f"{sign_label}; attenuated_contrast_on_motif_edit",
                uncertainty_or_qc_flag=qc_note,
                source_file="reports/three_case_promoter_integration_20261109/v2/promoter_transcript_ledger.tsv",
                interpretation_boundary=boundary,
            )
            partial_note = (
                f"partial_sum_{ld['quantified_transcripts']}_of_{ld['intended_transcripts']}_transcripts"
                if ld["TPM_sum_is_partial"] == "True"
                else f"mapped_{ld['quantified_transcripts']}_transcript"
            )
            add_row(
                out_rows,
                **common,
                effect_allele_reported="not_allele_specific",
                target_gene_or_feature=ld["gene"],
                gene_strand=ld["strand"],
                transcript_or_tss_id=ld["transcript_ids"],
                evidence_category="K562_RNA_CAGE_rE2G",
                evidence_subtype="K562_RNAseq_mapped_transcript_TPM",
                assay_or_model_version="ENCODE K562 RNA-seq 2 biological replicates",
                tissue_or_cell_context="K562",
                quantitative_value=f"rep1={float(ld['mapped_TPM_rep1']):.3f}, rep2={float(ld['mapped_TPM_rep2']):.3f} TPM ({partial_note})",
                direction_for_effect_allele="not_applicable",
                uncertainty_or_qc_flag=ld["mapping_states"],
                source_file="reports/three_case_promoter_integration_20261109/v2/promoter_transcript_ledger.tsv",
                interpretation_boundary="Unperturbed baseline abundance only; missing transcript quantifications are not zero",
            )

        # Gene-level rE2G & RNA TPM from all_competing_genes.tsv for rs144204502 and rs10133795
        for cg in comp_genes_rows:
            if cg["rsid"] == rsid and cg["gene"] in {"TK1", "AFMID", "HOMEZ", "RNF212B", "SLC7A8"}:
                add_row(
                    out_rows,
                    **common,
                    effect_allele_reported="not_allele_specific",
                    target_gene_or_feature=cg["gene"],
                    gene_strand="NA",
                    transcript_or_tss_id=f"{cg['gene_id']} (CRE {cg['element']})",
                    evidence_category="K562_RNA_CAGE_rE2G",
                    evidence_subtype="K562_rE2G_score_and_gene_TPM",
                    assay_or_model_version="DNase-only ENCODE-rE2G (ENCFF976OKL) + K562 RNA-seq",
                    tissue_or_cell_context="K562",
                    quantitative_value=(
                        f"rE2G={float(cg['score']):.4f}; expressed_both={cg['expressed_both']}; "
                        f"gene_TPM={float(cg['target_rep1_TPM']):.3f} / {float(cg['target_rep2_TPM']):.3f}"
                    ),
                    direction_for_effect_allele="not_applicable",
                    uncertainty_or_qc_flag="gene_level_expression_and_element_score",
                    source_file="reports/rs10133795_chain_comparison_20261106/comparison/all_competing_genes.tsv",
                    interpretation_boundary="Baseline K562 CRE-gene link & gene expression; competing targets retained",
                )

    # HK1 exon/junction/donor endpoints from endpoint_ranges.tsv + exact 5-endpoint joint consistency row
    hk1_v2 = v2_map["rs187500777"]
    ep_by_key = {(r["endpoint"], r["readout"], r["group"]): r for r in hk1_ep_rows}
    for ep_name, readout in [
        ("alt_first_exon", "RNA_sum"),
        ("alt_first_junction", "junction_count"),
        ("alt_first_donor", "site_usage"),
        ("alt_first_junction", "same_acceptor_share"),
        ("mane_first_exon", "RNA_sum"),
        ("mane_first_junction", "junction_count"),
        ("HK1_gene_exon_union", "RNA_sum"),
    ]:
        ms = ep_by_key[(ep_name, readout, "motif_span")]
        fl = ep_by_key[(ep_name, readout, "flank")]
        add_row(
            out_rows,
            rsid="rs187500777",
            variant_key=hk1_v2["variant_key"],
            variant_hg38="chr10:69315762:A>G",
            ref_allele="A",
            alt_allele="G",
            effect_allele_reported="G",
            trait=hk1_v2["trait"],
            locus_id=hk1_v2["locus_id"],
            target_gene_or_feature="HK1",
            gene_strand="+",
            transcript_or_tss_id=f"{ep_name}:{readout}",
            evidence_category="Sequence_Model_AlphaGenome",
            evidence_subtype="HK1_exon_junction_motif_edit_attenuation",
            assay_or_model_version="AlphaGenome PyTorch (+/-128, 0bp shifts; 522/522 completed)",
            tissue_or_cell_context="K562 RNA-seq/splice tracks",
            quantitative_value=(
                f"baseline_D={float(ms['baseline_min']):.3f}..{float(ms['baseline_max']):.3f}; "
                f"motif_atten={fmt_pct_range(ms['fraction_min'], ms['fraction_max'])}; "
                f"flank_atten={fmt_pct_range(fl['fraction_min'], fl['fraction_max'])}"
            ),
            direction_for_effect_allele="loss (baseline G < A); attenuated_contrast_on_motif_edit",
            uncertainty_or_qc_flag="single_endpoint_motif_edit_range",
            source_file="reports/hk1_motif_splice_20261109/completed_20261109/review/endpoint_ranges.tsv",
            interpretation_boundary="Computational post-edit RNA/junction/donor prediction (522/522 completed); experimental splicing unresolved",
        )

    joint_by_grp = {r["group"]: r for r in hk1_joint_rows}
    m_grp = joint_by_grp["motif_span"]
    f_grp = joint_by_grp["flank"]
    add_row(
        out_rows,
        rsid="rs187500777",
        variant_key=hk1_v2["variant_key"],
        variant_hg38="chr10:69315762:A>G",
        ref_allele="A",
        alt_allele="G",
        effect_allele_reported="G",
        trait=hk1_v2["trait"],
        locus_id=hk1_v2["locus_id"],
        target_gene_or_feature="HK1 alternative-promoter 5-endpoint panel",
        gene_strand="+",
        transcript_or_tss_id="alt_promoter_CAGE; alt_first_exon; alt_first_junction; alt_first_donor; same_acceptor_share",
        evidence_category="Sequence_Model_AlphaGenome",
        evidence_subtype="HK1_joint_5_endpoint_consistency",
        assay_or_model_version="AlphaGenome PyTorch (+/-128, 0bp shifts; 522/522 completed)",
        tissue_or_cell_context="K562 CAGE/RNA-seq/splice tracks",
        quantitative_value=(
            f"motif_span={m_grp['joint_stable']}/{m_grp['edits']} vs "
            f"flank={f_grp['joint_stable']}/{f_grp['edits']} edits reduced |D| across all 5 displayed endpoints, shifts, and tracks"
        ),
        direction_for_effect_allele="attenuated_contrast_on_motif_edit",
        uncertainty_or_qc_flag="joint_5_endpoint_consistency",
        source_file="reports/hk1_motif_splice_20261109/completed_20261109/review/joint_group_counts.tsv; reports/hk1_motif_splice_20261109/completed_20261109/review_zh.md",
        interpretation_boundary="Joint computational attenuation across the 5 alternative-promoter readouts; promoter-independent splicing unresolved",
    )

    # Published HK1 literature anchor
    add_row(
        out_rows,
        rsid="rs187500777",
        variant_key=hk1_v2["variant_key"],
        variant_hg38="chr10:69315762:A>G",
        ref_allele="A",
        alt_allele="G",
        effect_allele_reported="G (-193A>G)",
        trait=hk1_v2["trait"],
        locus_id=hk1_v2["locus_id"],
        target_gene_or_feature="HK1 alternative erythroid promoter",
        gene_strand="+",
        transcript_or_tss_id="ENST00000298649.8",
        evidence_category="Published_Locus_Experiment",
        evidence_subtype="Reporter_EMSA_and_regional_ChIP",
        assay_or_model_version="de Vooght et al., Haematologica 2009",
        tissue_or_cell_context="K562 erythroid reporter / nuclear extract",
        quantitative_value="G (-193A>G) reduced promoter reporter activity, disrupted c-Jun complex in EMSA, regional K562 c-Jun ChIP",
        direction_for_effect_allele="decrease",
        uncertainty_or_qc_flag="published_locus_experiment",
        source_file="reports/homez_hk1_manuscript_20261110/hk1_results_and_caption.md",
        interpretation_boundary="Published K562 reporter, EMSA, and regional ChIP support promoter & c-Jun binding steps",
    )

    # All 13 GTEx v10 eQTL rows for rs144204502
    v144 = v2_map["rs144204502"]
    for gr in gtex_rows:
        if gr["rsid"] == "rs144204502":
            add_row(
                out_rows,
                rsid="rs144204502",
                variant_key=v144["variant_key"],
                variant_hg38="chr17:78187152:C>T",
                ref_allele="C",
                alt_allele="T",
                effect_allele_reported=gr["effect_allele"],
                trait=v144["trait"],
                locus_id=v144["locus_id"],
                target_gene_or_feature=gr["gene"],
                gene_strand="-" if gr["gene"] == "TK1" else "+",
                transcript_or_tss_id="gene_expression",
                evidence_category="Public_QTL_Coloc",
                evidence_subtype="GTEx_v10_eQTL_NES",
                assay_or_model_version="GTEx v10 Portal official response",
                tissue_or_cell_context=gr["tissue"],
                quantitative_value=f"NES={float(gr['beta']):.6f}, P={float(gr['pvalue']):.3e}",
                direction_for_effect_allele=gr["direction_T"],
                uncertainty_or_qc_flag="non_erythroid_tissue_context",
                source_file="reports/TK1_TNPO1_direction_transcript_20261105/GTEx_allele_direction.tsv",
                interpretation_boundary="GTEx ALT=effect allele on GRCh38 + strand; TK1 negative strand does NOT invert beta; non-erythroid tissue directions vary (LCL & esophagus mucosa decrease vs brain & thyroid increase)",
            )

    for br in bp_rows:
        if br["rsid"] == "rs144204502":
            gene_sym = "TK1" if br["gene_id"] == "ENSG00000167900" else "AFMID"
            add_row(
                out_rows,
                rsid="rs144204502",
                variant_key=v144["variant_key"],
                variant_hg38="chr17:78187152:C>T",
                ref_allele="C",
                alt_allele="T",
                effect_allele_reported=br["alt"],
                trait=v144["trait"],
                locus_id=v144["locus_id"],
                target_gene_or_feature=gene_sym,
                gene_strand="-" if gene_sym == "TK1" else "+",
                transcript_or_tss_id=br["gene_id"],
                evidence_category="Public_QTL_Coloc",
                evidence_subtype="BLUEPRINT_monocyte_eQTL",
                assay_or_model_version=f"eQTL Catalogue {br['dataset']}",
                tissue_or_cell_context=br["tissue"],
                quantitative_value=(
                    f"beta={br['beta']}, SE={br['se']}, P={br['pvalue']}, "
                    f"carriers={br['ma_samples']}, AC={br['ac']}/{br['an']}"
                ),
                direction_for_effect_allele=fmt_sign_from_float(br["beta"]),
                uncertainty_or_qc_flag=br["fetch_QC"],
                source_file="reports/TK1_TNPO1_direction_transcript_20261105/BLUEPRINT_raw_allele_rows.tsv",
                interpretation_boundary="Rare-carrier sample (AC=7/382); AFMID nominal P; monocyte myeloid context != K562/erythroid",
            )

    # Lepik whole blood from OpenTargets_MCP_QTL_audit.json
    for item in ot_json.get("results", []):
        cs = item.get("result", {}).get("data", {}).get("credibleSet", {})
        study = cs.get("study", {})
        if study.get("id") == "lepik_2017_ge_blood_ensg00000183077":
            rows_l = cs.get("locus", {}).get("rows", [])
            hit = next((x for x in rows_l if x["variant"]["id"] == "17_78187152_C_T"), None)
            if hit:
                lead_rs = ";".join(cs.get("variant", {}).get("rsIds", [])) or "NA"
                lead_beta = cs.get("beta", "NA")
                add_row(
                    out_rows,
                    rsid="rs144204502",
                    variant_key=v144["variant_key"],
                    variant_hg38="chr17:78187152:C>T",
                    ref_allele="C",
                    alt_allele="T",
                    effect_allele_reported="T",
                    trait=v144["trait"],
                    locus_id=v144["locus_id"],
                    target_gene_or_feature="AFMID",
                    gene_strand="+",
                    transcript_or_tss_id=study["traitFromSource"],
                    evidence_category="Public_QTL_Coloc",
                    evidence_subtype="Lepik_2017_whole_blood_eQTL",
                    assay_or_model_version=f"Open Targets MCP ({study['id']}, n={study['nSamples']})",
                    tissue_or_cell_context=study["biosample"]["biosampleName"],
                    quantitative_value=(
                        f"harmonized_beta={hit['beta']}, SE={hit['standardError']}, "
                        f"PIP={hit['posteriorProbability']:.4f}, lead_variant={lead_rs} (lead_beta={lead_beta})"
                    ),
                    direction_for_effect_allele=fmt_sign_from_float(str(hit["beta"])),
                    uncertainty_or_qc_flag="; ".join(cs.get("qualityControls", [])) + "; raw_region_extract_failed",
                    source_file="reports/TK1_TNPO1_chain_review_20261105/OpenTargets_MCP_QTL_audit.json",
                    interpretation_boundary="Whole-blood harmonized OT beta (CS led by rs190160383); raw sumstats region extraction incomplete",
                )

    # Open Targets coloc/L2G summaries + explicit NA erythroid/K562 ASE gaps for all 3 cases
    for rsid in ["rs144204502", "rs10133795", "rs187500777"]:
        meta = CASE_META[rsid]
        v2 = v2_map[rsid]
        ch = ch_map[rsid]
        ot_rows_case = [
            x
            for x in ot_gene_rows
            if x["rsid"] == rsid and (v2["trait"] in x["matched_project_traits"].split(";"))
        ]
        if ot_rows_case:
            l2g_txt = "; ".join(
                sorted(
                    {
                        f"{x['OT_gene']}={float(x['L2G_score']):.3f}(rank{x['L2G_rank']})"
                        for x in ot_rows_case
                    }
                )
            )
            qc_flagged = ";".join(sorted({x["OT_QC_flagged"] for x in ot_rows_case}))
            indep_txt = ";".join(sorted({x["cohort_independence"] for x in ot_rows_case}))
        else:
            l2g_txt = ch["OT_rE2G_genes_L2G_ge05"] or "none_ge0.5"
            qc_flagged = ch.get("OT_max_PIP_QC_flagged", "NA") or "NA"
            indep_txt = "UKB_overlap_possible"

        if rsid == "rs10133795":
            coloc_str = "NA (no_QTL_coloc_records_returned_in_archived_query)"
            biosamples = "no_QTL_coloc_records_returned"
        else:
            coloc_str = ch["OT_scope_genes_coloc_h4_ge08"] or "NA"
            biosamples = ch["OT_scope_gene_strong_coloc_biosamples"] or "none_H4_ge0.8"

        add_row(
            out_rows,
            rsid=rsid,
            variant_key=v2["variant_key"],
            variant_hg38=meta["variant_hg38"],
            ref_allele=meta["ref"],
            alt_allele=meta["alt"],
            effect_allele_reported="not_directional",
            trait=v2["trait"],
            locus_id=v2["locus_id"],
            target_gene_or_feature=ch["expressed_target_genes"],
            gene_strand="NA",
            transcript_or_tss_id="NA",
            evidence_category="Public_QTL_Coloc",
            evidence_subtype="Open_Targets_L2G_and_coloc_H4",
            assay_or_model_version="Open Targets Platform genetics/coloc query (cached 2026-11-05)",
            tissue_or_cell_context=biosamples,
            quantitative_value=(
                f"L2G={l2g_txt}; coloc_H4_ge0.8_genes={coloc_str}; "
                f"explicit_erythroid_or_K562={ch['OT_scope_gene_strong_coloc_explicit_erythroid_or_K562']}"
            ),
            direction_for_effect_allele="not_applicable",
            uncertainty_or_qc_flag=f"{ch['OT_comparison_status']}; OT_QC_flagged={qc_flagged}; cohort_independence={indep_txt}",
            source_file="reports/cs210_opentargets_20261105/priority_gene_comparison.tsv; reports/agent_chorus210_20261106/latest_main_7f0698e/all210_evidence_overlay.tsv",
            interpretation_boundary=f"{ch['OT_interpretation']}; Open Targets studies overlap UKB and are not independent replication",
        )
        add_row(
            out_rows,
            rsid=rsid,
            variant_key=v2["variant_key"],
            variant_hg38=meta["variant_hg38"],
            ref_allele=meta["ref"],
            alt_allele=meta["alt"],
            effect_allele_reported=meta["alt"],
            trait=v2["trait"],
            locus_id=v2["locus_id"],
            target_gene_or_feature=ch["expressed_target_genes"],
            gene_strand="NA",
            transcript_or_tss_id="NA",
            evidence_category="K562_RNA_CAGE_rE2G",
            evidence_subtype="K562_or_primary_erythroid_allele_specific_expression",
            assay_or_model_version="Endogenous K562 / primary erythroid ASE or CRISPR base/prime edit",
            tissue_or_cell_context="K562 / primary erythroid",
            quantitative_value="NA",
            direction_for_effect_allele="NA",
            uncertainty_or_qc_flag="not_measured_in_project",
            source_file=meta["ase_source"],
            interpretation_boundary="No endogenous erythroid or K562 allele-specific expression measurement exists; new experiments out of manuscript scope",
        )

    # Additive AlphaGenome 2 API version-sensitivity check for S3 cases (not overwriting AG1)
    ag2_wanted = {
        "rs144204502": {
            ("ATAC", "variant_501bp", "NA"),
            ("DNASE", "variant_501bp", "NA"),
            ("CAGE", "TK1_TSS_501bp", "NA"),
            ("CAGE", "AFMID_TSS_501bp", "NA"),
            ("RNA_SEQ", "TK1_TSS_501bp", "NA"),
            ("RNA_SEQ", "AFMID_TSS_501bp", "NA"),
            ("CHIP_TF", "variant_501bp", "E2F6"),
            ("CHIP_TF", "variant_501bp", "E2F8"),
            ("CHIP_TF", "variant_501bp", "TFDP1"),
            ("CHIP_TF", "variant_501bp", "ZIC2"),
        },
        "rs10133795": {
            ("ATAC", "variant_501bp", "NA"),
            ("DNASE", "variant_501bp", "NA"),
            ("CAGE", "HOMEZ_TSS_501bp", "NA"),
            ("CAGE", "RNF212B_TSS_501bp", "NA"),
            ("RNA_SEQ", "HOMEZ_TSS_501bp", "NA"),
            ("RNA_SEQ", "RNF212B_TSS_501bp", "NA"),
            ("CHIP_TF", "variant_501bp", "GATA1"),
            ("CHIP_TF", "variant_501bp", "GATA2"),
            ("CHIP_TF", "variant_501bp", "TAL1"),
        },
        "rs187500777": {
            ("ATAC", "variant_501bp", "NA"),
            ("DNASE", "variant_501bp", "NA"),
            ("CAGE", "HK1_alt_TSS_501bp", "NA"),
            ("CAGE", "HK1_MANE_TSS_501bp", "NA"),
            ("RNA_SEQ", "HK1_alt_TSS_501bp", "NA"),
            ("RNA_SEQ", "HK1_MANE_TSS_501bp", "NA"),
            ("CHIP_TF", "variant_501bp", "JUN"),
            ("CHIP_TF", "variant_501bp", "JUND"),
            ("CHIP_TF", "variant_501bp", "FOS"),
            ("CHIP_TF", "variant_501bp", "MAFK"),
            ("CHIP_TF", "variant_501bp", "BACH1"),
        },
    }
    for ar in ag2_rows:
        rsid = ar["rsid"]
        if rsid not in ag2_wanted:
            continue
        if (ar["assay"], ar["window"], ar["focal_tf_match"]) not in ag2_wanted[rsid]:
            continue
        # Prefer observed tracks over imputed_exploratory when both paired/single-ended exist
        if ar["assay"] == "CHIP_TF" and ar["focal_tf_match"] in {"E2F8", "TAL1"} and "single-ended" in ar["track"]:
            continue
        if ar["assay"] == "CHIP_TF" and ar["focal_tf_match"] in {"FOS", "MAFK", "BACH1"} and "paired-ended" in ar["track"]:
            continue
        meta = CASE_META[rsid]
        v2 = v2_map[rsid]
        target_feat = ar["window"] if ar["focal_tf_match"] == "NA" else f"{ar['focal_tf_match']} ({ar['window']})"
        add_row(
            out_rows,
            rsid=rsid,
            variant_key=v2["variant_key"],
            variant_hg38=meta["variant_hg38"],
            ref_allele=meta["ref"],
            alt_allele=meta["alt"],
            effect_allele_reported=meta["alt"],
            trait=v2["trait"],
            locus_id=v2["locus_id"],
            target_gene_or_feature=target_feat,
            gene_strand=ar["strand"],
            transcript_or_tss_id=f"{ar['assay']}:{ar['track']}",
            evidence_category="Sequence_Model_AlphaGenome",
            evidence_subtype="AlphaGenome_2_API_version_sensitivity",
            assay_or_model_version="AlphaGenome 2 API SDK 2.0.0 ALL_FOLDS (server checkpoint hash not exposed)",
            tissue_or_cell_context="K562 (EFO:0002067)",
            quantitative_value=(
                f"log2_1p_shift0={ar['log2_1p_shift0']} (range {ar['log2_1p_min']}..{ar['log2_1p_max']}; "
                f"pct {float(ar['alt_pct_min']):+.2f}%..{float(ar['alt_pct_max']):+.2f}%); "
                f"vs_AG1={ar['ag1_comparator']} -> {ar['concordance_vs_ag1']}"
            ),
            direction_for_effect_allele=ar["ag2_center_direction"],
            uncertainty_or_qc_flag=f"{ar['imputation_mode']}; {ar['shift_sign_stability']}; {ar['concordance_vs_ag1']}",
            source_file="reports/core5_alphagenome2_sensitivity_20261218/summary_core5_ag2_vs_ag1.tsv",
            interpretation_boundary="Version-sensitivity check only; server checkpoint hash not exposed, reverse complement untested, does not replace frozen AG1",
        )

    tsv_path.parent.mkdir(parents=True, exist_ok=True)
    with tsv_path.open("wt", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=S3_COLS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    return out_rows, [r["rsid"] for r in out_rows]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument(
        "--out-tsv",
        type=Path,
        default=None,
        help="Output TSV path (defaults to versioned submission v2 path so frozen S3 is never overwritten)",
    )
    args = parser.parse_args()
    out_tsv = (
        args.out_tsv
        if args.out_tsv is not None
        else args.repo_root
        / "manuscript"
        / "foodie_integrative_analysis_20261123"
        / "supplementary_tables_submission_20261227"
        / "Supplementary_Table_S3_case_directional_alignment_v2.tsv"
    )
    rows, rsids = build_s3(args.repo_root, out_tsv)
    counts = {k: rsids.count(k) for k in ("rs144204502", "rs10133795", "rs187500777")}
    print(f"Wrote {out_tsv} ({len(rows)} rows): {counts}")


if __name__ == "__main__":
    main()
