#!/usr/bin/env python3
"""Reproducible post hoc genetic priority classification (v2) for the K562 210-candidate RSparsePro audit.

Preserves all 47 columns of ``all210_adaptive_overlay.tsv`` verbatim, joins fixed-branch
RSparsePro outputs, trait-level GCTB QC flags from ``Figure_3_region_QC.tsv``, and cached
Ensembl VEP / UCSC conservation annotations without averaging PIPs across methods.
All tiers remain exploratory post hoc categories with archived regional/GCTB scientific QC
explicitly marked pending.
"""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple


CODING_OR_CANONICAL_SPLICE_TERMS = (
    "missense_variant",
    "synonymous_variant",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "frameshift_variant",
    "inframe_insertion",
    "inframe_deletion",
    "splice_donor_variant",
    "splice_acceptor_variant",
)
UTR_OR_SPLICE_REGION_TERMS = (
    "5_prime_UTR_variant",
    "3_prime_UTR_variant",
    "splice_polypyrimidine_tract_variant",
    "splice_region_variant",
    "splice_donor_region_variant",
    "splice_donor_5th_base_variant",
)
DEFAULT_VEP_DIRS = (
    "/__vartfbridge__/annotations/tier1_annot/vep",
    "/__vartfbridge__/annotations/tier2_vep",
)
DEFAULT_UCSC_CONS = (
    "/__vartfbridge__/annotations/tier1_annot/ucsc_cons.json"
)
DEFAULT_ATLAS_LINKS = (
    "/__vartfbridge__/annotations/tier1_annot/atlas_links.tsv"
)
TIER_RULE_VERSION = "v2_20261217_posthoc_scientific_qc_pending"


def parse_float(value: Any) -> Optional[float]:
    """Return float value or None when missing/non-numeric."""
    if value is None:
        return None
    text = str(value).strip()
    if not text or text in ("NA", "nan", "None"):
        return None
    try:
        return float(text)
    except ValueError:
        return None


def row_key(row: Dict[str, str]) -> Tuple[str, str, str]:
    """Composite candidate key (variant_key, trait, locus_id)."""
    return (row["variant_key"], row["trait"], row["locus_id"])


def load_tsv(path: Path) -> List[Dict[str, str]]:
    """Load a TSV file preserving empty strings rather than coercing NA."""
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def find_vep_json(rsid: str, vep_dirs: Iterable[Path]) -> Optional[Path]:
    """Locate a cached VEP JSON file by rsID or normalized variant identifier."""
    safe = rsid.replace(":", "_")
    for directory in vep_dirs:
        candidate = directory / f"{safe}_vep.json"
        if candidate.exists():
            return candidate
    return None


def summarize_vep_record(
    vep_path: Optional[Path],
) -> Tuple[str, str, str]:
    """Return (most_severe, transcript_details, noncoding_scope_class) from VEP JSON."""
    if vep_path is None or not vep_path.exists():
        return ("NA", "NA", "not_assessed")

    payload = json.loads(vep_path.read_text())
    record = payload[0] if isinstance(payload, list) and payload else {}
    most_severe = record.get("most_severe_consequence", "NA")
    tcs = record.get("transcript_consequences", [])

    # Keep deduplicated transcript entries prioritizing severe coding/splice/UTR/ncRNA effects.
    seen = set()
    details: List[str] = []
    for tc in tcs:
        gene = tc.get("gene_symbol") or tc.get("gene_id") or ""
        tid = tc.get("transcript_id", "")
        terms = tc.get("consequence_terms", [])
        if not tid or not terms:
            continue
        csq = ",".join(terms)
        dedup_key = (gene, tid, csq)
        if dedup_key in seen:
            continue
        seen.add(dedup_key)

        is_priority = (
            any(term in CODING_OR_CANONICAL_SPLICE_TERMS for term in terms)
            or any(term in UTR_OR_SPLICE_REGION_TERMS for term in terms)
            or "non_coding_transcript_exon_variant" in terms
            or most_severe in terms
        )
        if not is_priority:
            continue

        suffix = ""
        if tc.get("amino_acids") and tc.get("protein_start") is not None:
            suffix = f":{tc['amino_acids']}@{tc['protein_start']}"
        label = f"{gene or 'NA'}({tid}:{csq}{suffix})"
        details.append((0 if any(t in CODING_OR_CANONICAL_SPLICE_TERMS for t in terms) else 1, label))

    details.sort(key=lambda item: (item[0], item[1]))
    transcript_summary = "; ".join(item[1] for item in details[:8]) if details else "none_prioritized"

    if any(term in most_severe for term in CODING_OR_CANONICAL_SPLICE_TERMS):
        scope_class = "coding_or_canonical_splice"
    elif any(term in most_severe for term in UTR_OR_SPLICE_REGION_TERMS):
        scope_class = "noncoding_utr_or_splice_region"
    elif "non_coding_transcript_exon_variant" in most_severe:
        scope_class = "noncoding_rna_exon"
    else:
        scope_class = "noncoding_intronic_or_intergenic"

    return (most_severe, transcript_summary, scope_class)


def classify_candidates(
    overlay_rows: List[Dict[str, str]],
    branch_rows: List[Dict[str, str]],
    fig3_qc_rows: List[Dict[str, str]],
    vep_dirs: List[Path],
    ucsc_cons: Dict[str, Any],
    atlas_links: Dict[str, str],
) -> Tuple[List[Dict[str, str]], List[Dict[str, str]]]:
    """Compute v2 symmetric tiers and VEP/conservation audit rows."""
    f001_map = {row_key(r): r for r in branch_rows if r["branch"] == "fixed_0.001"}
    f01_map = {row_key(r): r for r in branch_rows if r["branch"] == "fixed_0.01"}
    trait_qc_map = {r["trait"]: r for r in fig3_qc_rows}

    tiered_rows: List[Dict[str, str]] = []
    annot_rows: List[Dict[str, str]] = []

    for r in overlay_rows:
        k = row_key(r)
        b1 = f001_map.get(k)
        b2 = f01_map.get(k)
        fixed_run = (b1 is not None) and (b2 is not None)

        fm_in_cs = r["FINEMAP_target_cs_sizes"] not in ("", "NA")
        fm_pip = parse_float(r["FINEMAP_pip"])
        su_avail = r["susie_status"] == "converged"
        su_in_cs = su_avail and (r["SuSiE_target_cs_sizes"] not in ("", "NA"))
        su_pip = parse_float(r["SuSiE_pip"]) if su_avail else None
        gctb_pip = parse_float(r["gctb_pip_separate"])

        adap_conv = r["converged"] == "True"
        adap_mem = adap_conv and (r["member"] == "True")
        adap_sc = parse_float(r["score"])
        adap_cs = parse_float(r["cs_size"])
        adap_fpw = parse_float(r["fp_cs_weight"])
        adap_lead_fp = r["lead_in_fp"] == "True"
        adap_vare = parse_float(r["vare"]) or 0.0

        b1_conv = b1 is not None and b1["converged"] == "True"
        b2_conv = b2 is not None and b2["converged"] == "True"
        b1_mem = b1_conv and (b1["member"] == "True")
        b2_mem = b2_conv and (b2["member"] == "True")
        fixed_both_conv_mem = fixed_run and b1_mem and b2_mem

        b1_sc = parse_float(b1["score"]) if b1 else None
        b2_sc = parse_float(b2["score"]) if b2 else None
        b1_cs = parse_float(b1["cs_size"]) if b1 else None
        b2_cs = parse_float(b2["cs_size"]) if b2 else None
        b1_fpw = parse_float(b1["fp_cs_weight"]) if b1 else None
        b2_fpw = parse_float(b2["fp_cs_weight"]) if b2 else None
        b1_lead_fp = b1 is not None and b1["lead_in_fp"] == "True"
        b2_lead_fp = b2 is not None and b2["lead_in_fp"] == "True"

        # Symmetric RSparsePro status evaluation across adaptive and converged fixed runs.
        if adap_mem:
            if not fixed_run or fixed_both_conv_mem:
                rsp_status = "adaptive_confirmed"
            else:
                rsp_status = "adaptive_only_fixed_discordant"
        elif fixed_both_conv_mem:
            rsp_status = "fixed_only_mismatch_rescue"
        else:
            rsp_status = "not_supported"

        rsp_supported = rsp_status in ("adaptive_confirmed", "fixed_only_mismatch_rescue")

        if rsp_status == "adaptive_confirmed":
            eff_sc = adap_sc
            eff_cs = adap_cs
            eff_fpw = adap_fpw
            eff_lead_fp = adap_lead_fp and ((not fixed_run) or (b1_lead_fp and b2_lead_fp))
        elif rsp_status == "fixed_only_mismatch_rescue":
            eff_sc = min(s for s in (b1_sc, b2_sc) if s is not None)
            eff_cs = max(c for c in (b1_cs, b2_cs) if c is not None)
            eff_fpw = min(w for w in (b1_fpw, b2_fpw) if w is not None)
            eff_lead_fp = b1_lead_fp and b2_lead_fp
        else:
            eff_sc = adap_sc
            eff_cs = adap_cs
            eff_fpw = adap_fpw
            eff_lead_fp = False

        n_avail = 3 if su_avail else 2
        n_mem = int(fm_in_cs) + int(su_in_cs) + int(rsp_supported)
        max_avail_score = max(
            x for x in (fm_pip, su_pip if su_avail else None, eff_sc) if x is not None
        )

        # Tier assignment (post hoc exploratory, scientific QC pending).
        localized_tight = (
            rsp_supported
            and eff_lead_fp
            and (
                (eff_fpw is not None and eff_fpw >= 0.5)
                or (eff_cs is not None and eff_cs <= 5 and max_avail_score >= 0.5)
            )
        )

        if n_mem == n_avail and rsp_status == "adaptive_confirmed" and localized_tight:
            tier_v2 = (
                "Tier1A_Adaptive_Localized_3of3"
                if n_avail == 3
                else "Tier1B_Adaptive_Localized_2of2_SuSiE_NA"
            )
        elif n_mem == n_avail and rsp_status == "fixed_only_mismatch_rescue" and localized_tight:
            tier_v2 = "Tier2A_Mismatch_Sensitive_Fixed_Rescue"
        elif n_mem >= 2 and (
            max_avail_score >= 0.1
            or (eff_cs is not None and eff_cs <= 10)
            or eff_lead_fp
        ):
            tier_v2 = "Tier2B_Credible_Qualified"
        elif n_mem >= 2:
            tier_v2 = "Tier3A_Broad_MultiMember_CS"
        else:
            tier_v2 = "Tier3B_Discordant_or_Dropout"

        # Explicit missingness and QC tags.
        tags: List[str] = []
        if not su_avail:
            tags.append("SuSiE_NA")
        if r["K"] == "1":
            tags.append("K1_fallback")
        if rsp_status == "fixed_only_mismatch_rescue":
            tags.append(
                "mismatch_sensitive_vare_pos" if adap_vare > 0 else "adaptive_dropout_fixed_rescue"
            )
        if rsp_status == "adaptive_only_fixed_discordant":
            tags.append("adaptive_only_fixed_discordant")
        if (b1 is not None and not b1_conv) or (b2 is not None and not b2_conv):
            tags.append("fixed_nonconverged")
        if (not rsp_supported) and ((b1_sc or 0.0) >= 0.5 or (b2_sc or 0.0) >= 0.5):
            tags.append("high_score_nonmember_unresolved")
        if eff_cs is not None and eff_cs <= 2 and (not eff_lead_fp) and (eff_fpw or 0.0) >= 0.35:
            tags.append("tight_LD_tie")
        if gctb_pip is not None and gctb_pip >= 0.5:
            tags.append("GCTB_ge_0.5")
        if gctb_pip is None:
            tags.append("GCTB_NA")

        tqc = trait_qc_map.get(r["trait"], {})
        raw_display = tqc.get("GCTB_display_flag", "unknown")
        gctb_trait_flag = "none" if raw_display in ("", "—", "-") else raw_display
        gctb_missing_reason = (
            "missing_from_gctb_hg19_panel" if gctb_pip is None else "NA"
        )

        vep_path = find_vep_json(r["rsid"], vep_dirs)
        vep_most_severe, vep_tx_details, scope_class = summarize_vep_record(vep_path)
        if scope_class == "coding_or_canonical_splice":
            tags.append("coding_or_canonical_splice_flag")
        elif scope_class in ("noncoding_utr_or_splice_region", "noncoding_rna_exon"):
            tags.append("RNA_UTR_or_splice_region_alternative")

        row = dict(r)
        row.update({
            "f001_member": b1["member"] if b1 else "NA",
            "f001_score": b1["score"] if b1 else "NA",
            "f001_cs_size": b1["cs_size"] if b1 else "NA",
            "f001_lead_in_fp": b1["lead_in_fp"] if b1 else "NA",
            "f001_converged": b1["converged"] if b1 else "NA",
            "f01_member": b2["member"] if b2 else "NA",
            "f01_score": b2["score"] if b2 else "NA",
            "f01_cs_size": b2["cs_size"] if b2 else "NA",
            "f01_lead_in_fp": b2["lead_in_fp"] if b2 else "NA",
            "f01_converged": b2["converged"] if b2 else "NA",
            "fm_in_cs": str(fm_in_cs),
            "su_in_cs": str(su_in_cs) if su_avail else "NA",
            "rsp_fixed_run": str(fixed_run),
            "rsp_status": rsp_status,
            "rsp_supported": str(rsp_supported),
            "eff_score": f"{eff_sc:.4f}" if eff_sc is not None else "NA",
            "eff_cs_size": str(int(eff_cs)) if eff_cs is not None and eff_cs.is_integer() else (str(eff_cs) if eff_cs is not None else "NA"),
            "eff_fp_cs_weight": f"{eff_fpw:.4f}" if eff_fpw is not None else "NA",
            "eff_lead_in_fp": str(eff_lead_fp),
            "n_reg_methods_avail": str(n_avail),
            "n_reg_methods_member": str(n_mem),
            "gctb_missing_reason": gctb_missing_reason,
            "gctb_trait_qc_flag": gctb_trait_flag,
            "gctb_global_rhat_flags": tqc.get("gctb_global_rhat_flags", "") or "none",
            "gctb_nonfinite_parameter_sd": tqc.get("gctb_nonfinite_parameter_sd", "") or "none",
            "vep_most_severe": vep_most_severe,
            "vep_transcript_details": vep_tx_details,
            "noncoding_scope_class": scope_class,
            "genetic_priority_tier_v2": tier_v2,
            "tier_rule_version": TIER_RULE_VERSION,
            "qc_tags": ";".join(tags) if tags else "none",
        })
        tiered_rows.append(row)

        if tier_v2.startswith(("Tier1", "Tier2")) or r["rsid"] in ("rs529511141", "rs28605390"):
            chrom, pos, alleles = r["variant_key"].split(":")
            coord_key = f"chr{chrom}:{pos}"
            var_hg38 = f"chr{chrom}:{pos}:{alleles}"
            tr = ucsc_cons.get(coord_key, {}).get("tracks", {})
            phylop = tr.get("phyloP100way", [{}])[0].get("value")
            phast = tr.get("phastCons100way", [{}])[0].get("value")
            annot_rows.append({
                "genetic_priority_tier_v2": tier_v2,
                "rsid": r["rsid"],
                "variant_key": r["variant_key"],
                "variant_hg38": var_hg38,
                "trait": r["trait"],
                "locus_id": r["locus_id"],
                "fp_id": r["fp_id"],
                "frozen_tier": r["frozen_tier"],
                "rsp_status": rsp_status,
                "n_reg_methods_member": str(n_mem),
                "n_reg_methods_avail": str(n_avail),
                "gctb_pip_separate": r["gctb_pip_separate"] or "NA",
                "gctb_trait_qc_flag": gctb_trait_flag,
                "phyloP100way": f"{phylop:.3f}" if isinstance(phylop, (int, float)) else "NA",
                "phastCons100way": f"{phast:.3f}" if isinstance(phast, (int, float)) else "NA",
                "vep_most_severe": vep_most_severe,
                "vep_transcript_details": vep_tx_details,
                "noncoding_scope_class": scope_class,
                "alphagenome_atlas_k562_url": atlas_links.get(var_hg38, "NA"),
                "tier_rule_version": TIER_RULE_VERSION,
            })

    return tiered_rows, annot_rows


def print_audit_summary(
    tiered_rows: List[Dict[str, str]],
    annot_rows: List[Dict[str, str]],
) -> None:
    """Print deterministic counts for downstream reports and manuscript verification."""
    print("=== V2 GENETIC PRIORITY TIER COUNTS ===")
    tier_order = [
        "Tier1A_Adaptive_Localized_3of3",
        "Tier1B_Adaptive_Localized_2of2_SuSiE_NA",
        "Tier2A_Mismatch_Sensitive_Fixed_Rescue",
        "Tier2B_Credible_Qualified",
        "Tier3A_Broad_MultiMember_CS",
        "Tier3B_Discordant_or_Dropout",
    ]
    for tier in tier_order:
        sub = [r for r in tiered_rows if r["genetic_priority_tier_v2"] == tier]
        n_var = len({r["variant_key"] for r in sub})
        n_fp = len({r["fp_id"] for r in sub})
        n_loc = len({r["locus_id"] for r in sub})
        n_gctb50 = sum(1 for r in sub if (parse_float(r["gctb_pip_separate"]) or -1.0) >= 0.5)
        n_gctb_clean = sum(
            1
            for r in sub
            if (parse_float(r["gctb_pip_separate"]) or -1.0) >= 0.5
            and r["gctb_trait_qc_flag"] == "none"
        )
        print(
            f"  {tier:42s}: {len(sub):3d} rows | {n_var:3d} vars | {n_fp:3d} fps | "
            f"{n_loc:3d} regions | GCTB>=0.5: {n_gctb50:2d} (unflagged={n_gctb_clean})"
        )

    prio = [r for r in tiered_rows if r["genetic_priority_tier_v2"].startswith(("Tier1", "Tier2"))]
    print(
        f"\nPrioritized (Tier1A+1B+2A+2B): {len(prio)} rows | "
        f"{len({r['variant_key'] for r in prio})} unique variants | "
        f"{len({r['fp_id'] for r in prio})} footprints | "
        f"{len({r['locus_id'] for r in prio})} trait-regions"
    )
    print("Prioritized noncoding_scope_class:", dict(Counter(r["noncoding_scope_class"] for r in prio)))
    print("rsp_status across all 210:", dict(Counter(r["rsp_status"] for r in tiered_rows)))
    missing_vep = [r["rsid"] for r in annot_rows if r["vep_most_severe"] == "NA"]
    print("Prioritized/audited rows missing cached VEP:", missing_vep)
    for r in prio:
        if r["noncoding_scope_class"] == "coding_or_canonical_splice":
            print(f"  CODING/SPLICE FLAG: {r['rsid']} ({r['trait']}, {r['genetic_priority_tier_v2']}): {r['vep_transcript_details']}")
    for r in tiered_rows:
        if r["rsid"] in ("rs529511141", "rs28605390", "rs146365324", "rs7251031"):
            print(
                f"  AUDITED CASE {r['rsid']} ({r['trait']}): tier={r['genetic_priority_tier_v2']} "
                f"rsp={r['rsp_status']} avail={r['n_reg_methods_avail']} mem={r['n_reg_methods_member']} "
                f"tags={r['qc_tags']}"
            )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--overlay",
        type=Path,
        default=Path("reports/k562_210_rsparsepro_20261125/collection/all210_adaptive_overlay.tsv"),
    )
    parser.add_argument(
        "--branches",
        type=Path,
        default=Path("reports/k562_210_rsparsepro_20261125/collection/all_branches.tsv"),
    )
    parser.add_argument(
        "--fig3-qc",
        type=Path,
        default=Path("manuscript/foodie_integrative_analysis_20261110/figures_2_3/Figure_3_region_QC.tsv"),
    )
    parser.add_argument(
        "--vep-dirs",
        nargs="+",
        type=Path,
        default=[Path(p) for p in DEFAULT_VEP_DIRS],
    )
    parser.add_argument("--ucsc-cons", type=Path, default=Path(DEFAULT_UCSC_CONS))
    parser.add_argument("--atlas-links", type=Path, default=Path(DEFAULT_ATLAS_LINKS))
    parser.add_argument(
        "--out-tiered",
        type=Path,
        default=Path("reports/k562_210_rsparsepro_20261125/tiered_genetic_candidates_v2.tsv"),
    )
    parser.add_argument(
        "--out-annot",
        type=Path,
        default=Path("reports/k562_210_rsparsepro_20261125/tier12_vep_conservation_v2.tsv"),
    )
    args = parser.parse_args()

    overlay_rows = load_tsv(args.overlay)
    branch_rows = load_tsv(args.branches)
    fig3_qc_rows = load_tsv(args.fig3_qc)

    ucsc_cons = json.loads(args.ucsc_cons.read_text()) if args.ucsc_cons.exists() else {}
    atlas_links: Dict[str, str] = {}
    if args.atlas_links.exists():
        for line in args.atlas_links.read_text().splitlines():
            if "\t" in line:
                var_hg38, url = line.split("\t", 1)
                atlas_links[var_hg38.strip()] = url.strip()

    tiered_rows, annot_rows = classify_candidates(
        overlay_rows=overlay_rows,
        branch_rows=branch_rows,
        fig3_qc_rows=fig3_qc_rows,
        vep_dirs=args.vep_dirs,
        ucsc_cons=ucsc_cons,
        atlas_links=atlas_links,
    )

    with args.out_tiered.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(tiered_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(tiered_rows)

    with args.out_annot.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(annot_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(annot_rows)

    print_audit_summary(tiered_rows, annot_rows)


if __name__ == "__main__":
    main()
