#!/usr/bin/env python3
"""Build versioned Supplementary_Table_S4_AG2_unassigned_8variants without modifying frozen S1-S4."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

BASE = Path("manuscript/foodie_integrative_analysis_20261123/supplementary_tables")
DEFAULT_OUT = Path(
    "manuscript/foodie_integrative_analysis_20261123/supplementary_tables_submission_20261227/"
    "Supplementary_Table_S4_AG2_unassigned_8variants_v2.tsv"
)
R = Path("reports/motif_negative_ag2_chiptf_20261221")
AUDIT_EXT = Path("reports/k562_two_external_ld_20261224/results/audited_S2_external.tsv")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-tsv", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()

    s2_map: dict[tuple[str, str], dict[str, str]] = {}
    with (BASE / "Supplementary_Table_S2_K562_44_prioritized.tsv").open("rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            key = (row["rsid"], row["trait"])
            if key in s2_map:
                raise ValueError(f"Duplicate (rsid, trait) in frozen S2: {key}")
            s2_map[key] = row

    audit_map: dict[tuple[str, str], dict[str, str]] = {}
    if AUDIT_EXT.is_file():
        with AUDIT_EXT.open("rt", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                audit_map[(row["rsid"], row["trait"])] = row

    matched = json.loads((R / "matched_512bp_chr14_pair" / "summary.json").read_text(encoding="utf-8"))["matched_bin_stats"]
    pair_v2 = json.loads((R / "chr14_pair_stats_v2.json").read_text(encoding="utf-8"))

    rows_out: list[dict[str, str]] = []
    with (R / "footprint_summary_v2.tsv").open("rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rsid = r["rsid"]
            trait = r["trait"]
            key = (rsid, trait)
            if key not in s2_map:
                raise KeyError(f"Missing {key} in frozen S2")
            s2 = s2_map[key]
            if s2["variant_hg38"] != r["variant_hg38"]:
                raise ValueError(f"variant_hg38 mismatch for {key}: {s2['variant_hg38']} != {r['variant_hg38']}")
            au = audit_map.get(key, {})
            in_chr14_pair = rsid in ("rs59939420", "rs533217053")
            matched_note = "NA"
            if in_chr14_pair:
                s0 = matched["shift_+0"]
                s64 = matched["shift_+64"]
                matched_note = (
                    f"phase0_512bp:r_obs={s0['pearson_observed_329']:.4f},med_snv={s0['median_obs_snv']:+.4f},"
                    f"med_del={s0['median_obs_del']:+.4f};phase+64_512bp:r_obs={s64['pearson_observed_329']:.4f},"
                    f"med_snv={s64['median_obs_snv']:+.4f},med_del={s64['median_obs_del']:+.4f};"
                    f"both_neg_obs={pair_v2['n_both_all_loss_obs']}/{pair_v2['n_observed_tracks']}"
                )
            audit_note = "posthoc_44_audit_20261224_complete"
            if rsid == "rs533217053":
                audit_note = (
                    "Tier2A_retained; FINEMAP PIP>=0.998 across 25K and 337K PolyFun UKB LD but full-region fits "
                    "hit causal-count cap and rs544453779 (r=0.986 in 25K, 0.968 in PolyFun, 1.0 in 489 1KGP EUR) "
                    "is not independently excluded; 2 PolyFun SuSiE full/subset runs timed out at 10h; "
                    "shared footprint with HLSRP rs59939420 does not imply identical genetic signal"
                )
            elif rsid == "rs59939420":
                audit_note = (
                    "Tier1B_retained; SuSiE unavailable (missing, not zero); shared footprint with MCH rs533217053 "
                    "does not imply identical genetic signal"
                )
            elif rsid == "rs12654812":
                audit_note = (
                    "Tier2B_retained; K=10/vare=0 control recovers CS membership without nonzero mismatch"
                )

            rows_out.append(
                {
                    "rsid": rsid,
                    "tier": r["tier"],
                    "trait": trait,
                    "variant_hg38": r["variant_hg38"],
                    "variant_type": r["variant_type"],
                    "FINEMAP_PIP": s2["FINEMAP_pip"],
                    "SuSiE_PIP": s2["SuSiE_pip"],
                    "RSparsePro_adaptive_score": s2["score"],
                    "RSparsePro_effective_score": s2["eff_score"],
                    "fp_id": r["fp_id"],
                    "fp_coords_bed0": r["fp_coords_bed0"],
                    "fp_width_bp": r["fp_width_bp"],
                    "chiptf_interval_bed_shift0": r["chiptf_interval_bed_shift0"],
                    "chiptf_width_bp_shift0": r["chiptf_width_bp_shift0"],
                    "upstream_primary_motif_TF": r["upstream_primary_motif_TF"],
                    "upstream_primary_motif_id": r["upstream_primary_motif_id"],
                    "upstream_primary_motif_p": r["upstream_primary_motif_p"],
                    "expressed_target_genes": s2.get("expressed_target_genes", r["expressed_genes"]),
                    "supported_chain": s2.get("supported_chain", "NA"),
                    "OT_rE2G_genes_L2G_ge05": s2.get("OT_rE2G_genes_L2G_ge05", "NA"),
                    "OT_scope_genes_coloc_h4_ge08": s2.get("OT_scope_genes_coloc_h4_ge08", "NA"),
                    "scientific_QC_status_archived": s2["scientific_qc"],
                    "audit_20261224_target_flags": au.get("audit_target_flags", "NA"),
                    "audit_20261224_note": audit_note,
                    "ag1_interp": r["ag1_interp"],
                    "ag2_obs_dnase_501": r["ag2_obs_dnase_501"],
                    "ag2_obs_atac_501": r["ag2_obs_atac_501"],
                    "n_ENCODE_current_fp_targets": r["n_ENCODE_current_fp_targets"],
                    "ENCODE_panel_n_targets": r["ENCODE_panel_n_targets"],
                    "ENCODE_fp_target_pct_of_panel": r["ENCODE_fp_target_pct_of_panel"],
                    "n_UCSC_K562_fp_targets": r["n_UCSC_K562_fp_targets"],
                    "top6_observed_targets_collapsed": r["top6_observed_targets_collapsed"],
                    "chr14_matched_512bp_phase_control": matched_note,
                }
            )

    out_tsv = args.out_tsv
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows_out[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)
    print(f"Wrote {out_tsv} ({len(rows_out)} rows x {len(rows_out[0])} cols)")


if __name__ == "__main__":
    main()
