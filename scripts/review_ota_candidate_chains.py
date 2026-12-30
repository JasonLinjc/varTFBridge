#!/usr/bin/env python3
"""Additive evidence review of fixed 47 K562 pairs and 14 ordinary P1 variants.

No candidate tiers, PIPs, multiple-testing families or original results are changed.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control


P1_TRAITS = dict(rs10133795="MRV", rs10749636="IRF", rs112694524="HLDRC",
                 rs144204502="MCV", rs17272694="HLSRP", rs2720659="HC",
                 rs34651="HC", rs4332427="RBCDW", rs563995="MCHC",
                 rs57565032="RBCDW", rs59939420="HLSRP", rs731499="RBC",
                 rs73900579="RBCDW", rs879569838="MCV")
KEY = ["cell", "human_program_id", "target_gene_id"]
PAIR = ["tf_gene_id", "target_gene_id"]


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def number(x):
    return pd.to_numeric(x, errors="coerce")


def val(x):
    x = pd.to_numeric(x, errors="coerce")
    return float(x) if np.isfinite(x) else None


def clean(value):
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(x) for x in value]
    if isinstance(value, np.generic):
        return clean(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def dump(path, value):
    path.write_text(json.dumps(clean(value), ensure_ascii=False, indent=2, allow_nan=False) + "\n")


def write(frame, path):
    frame.to_csv(path, sep="\t", index=False, na_rep="")


def join_values(values):
    return ";".join(sorted({str(x) for x in values if str(x) not in {"", "nan"}}))


def join_programs(values):
    programs = {p for x in values for p in str(x).split(";") if p.startswith("P") and p[1:].isdigit()}
    return ";".join(sorted(programs, key=lambda p: int(p[1:])))


def state(measured, p, q, self_pair=False):
    if self_pair:
        return "self_knockdown_excluded"
    if not measured or not np.isfinite(p) or not np.isfinite(q):
        return "unmeasured_or_unavailable"
    if q <= .05:
        return "BH_supported"
    if p < .05:
        return "nominal_only_not_BH"
    return "measured_not_nominally_significant"


def review_group(tier, ai_concordant):
    if tier in {"P1", "P2"}:
        return "pair_supported_AI_concordant" if ai_concordant else "pair_supported_AI_uncertain"
    if tier == "P3":
        return "pair_supported_motif_or_expression_gap"
    return "pair_supported_outside_primary_ordinary"


def verify(folder):
    r = json.loads((folder / "COMPLETE.json").read_text())
    for name, digest in r.items():
        if sha(folder / name) != digest:
            raise ValueError("Changed source output: " + str(folder / name))


def representative(genetics, key, rsid):
    data = genetics.loc[genetics.cell.eq("K562") & genetics.variant_key.eq(key)
                        & genetics.oversized.eq("False")].drop_duplicates("trait").copy()
    preferred = data.loc[data.trait.eq(P1_TRAITS.get(rsid, ""))]
    if not preferred.empty:
        row = preferred.iloc[0]
        basis = "previous_P1_review_representative_trait"
    elif not data.empty:
        data["f"] = number(data.ordinary_finemap_eligible_pip)
        data["g"] = number(data.ordinary_gctb_eligible_pip)
        data["selected_ordinary"] = data.selected_primary_ordinary.eq("True")
        row = data.sort_values(["selected_ordinary", "f", "g"], ascending=False, na_position="last").iloc[0]
        basis = "display_only_selected_trait_then_FINEMAP_then_GCTB; see_all_trait_rows"
    else:
        return dict(display_trait="", trait_display_basis="no_ordinary_trait_row", finemap_qc_pip=None,
                    gctb_qc_pip=None, beta_alt=None, effect_allele="", display_locus="")
    return dict(display_trait=row.trait, trait_display_basis=basis,
                finemap_qc_pip=val(row.ordinary_finemap_eligible_pip),
                gctb_qc_pip=val(row.ordinary_gctb_eligible_pip), beta_alt=val(row.gwas_beta_alt),
                effect_allele=row.alt, display_locus=row.locus_id)


def main(args):
    base, ext, out = args.base, args.external, args.out
    verify(ext / "gene_pair_support")
    verify(ext / "program_mapping")
    source = base / "foodie_erythroid14_projection_20261022/results"
    paths = [ext / "gene_pair_support/unique_candidate_TF_target_perturbations.tsv.gz",
             ext / "gene_pair_support/candidate_TF_component_target_support.tsv.gz",
             ext / "gene_pair_support/all_candidate_chains_external_pair_support.tsv.gz",
             source / "evidence/all_projection_eligibility.tsv.gz",
             ext / "program_mapping/program_members_top300.tsv.gz",
             ext / "program_mapping/candidate_gene_program_perturbations.tsv.gz",
             ext / "program_mapping/K562_ordinary_top200_convergence.tsv",
             base / "foodie_p1_luciferase_review_20261022/selected_chip_review.json",
             base / "foodie_p1_luciferase_review_20261022/public_chip_metadata.json",
             base / "luciferase_first_batch_preorder_20261022/construct_manifest.json"]
    hashes = {str(p): sha(p) for p in paths}
    out.mkdir(parents=True, exist_ok=False)
    print("Reading frozen candidate and perturbation tables", flush=True)
    ren = {"gene_id": "tf_gene_id", "source_symbol": "tf_source_symbol"}
    pairs, components = read(paths[0]).rename(columns=ren), read(paths[1]).rename(columns=ren)
    chains, genetics = read(paths[2]), read(paths[3])
    if not chains.chain_id.is_unique or components.duplicated(KEY + ["tf_gene_id"]).any():
        raise ValueError("Duplicate source keys")
    for f in (pairs, components):
        for column in ["knockdown_target_p", "knockdown_target_log2fc", "q_K562_candidate_pairs", "q_all_three_cell_candidate_pairs"]:
            f[column] = number(f[column])
    k = pairs.in_K562_candidate_family.eq("True") & pairs.knockdown_target_p.notna()
    np.testing.assert_allclose(pairs.loc[k, "q_K562_candidate_pairs"],
        false_discovery_control(pairs.loc[k, "knockdown_target_p"].to_numpy()), rtol=1e-10, atol=1e-14)
    sig = pairs.loc[pairs.in_K562_candidate_family.eq("True") & pairs.q_K562_candidate_pairs.le(.05)
                    & pairs.self_knockdown.eq("False")].copy()
    if len(sig) != 47 or sig.duplicated(PAIR).any():
        raise ValueError("Fixed 47-pair family changed")
    allcomp = chains.merge(components, on=KEY, how="left", validate="many_to_many")
    if allcomp.tf_gene_id.isna().any():
        raise ValueError("Missing component join")
    allcomp["pair_id"] = [hashlib.sha256((a + "|" + b).encode()).hexdigest()[:16]
                           for a, b in allcomp[PAIR].to_numpy()]
    effective_q = np.where(allcomp.cell.eq("K562"), allcomp.q_K562_candidate_pairs, allcomp.q_all_three_cell_candidate_pairs)
    allcomp["pair_state"] = [state(m == "True", p, q, s == "True") for m, p, q, s in zip(
        allcomp.gene_pair_measured, allcomp.knockdown_target_p, effective_q, allcomp.self_knockdown)]
    allcomp["q_family_used"] = np.where(allcomp.cell.eq("K562"), "frozen_K562_candidate_pairs", "all_three_cell_candidate_pairs_cross_context_annotation")
    allcomp["scope"] = np.where(allcomp.cell.eq("K562"), "same_cell_K562", "cross_context_K562_not_validation")
    allcomp["AI_gene_direction_comparable"] = False
    allcomp["AI_comparability_reason"] = "existing_AI_outputs_are_not_target_gene_specific"
    allcomp["conditional_alt_gene_direction"] = [
        ("increase" if d * -b > 0 else "decrease") if np.isfinite(d) and np.isfinite(b) and d != 0 and b != 0 else "unavailable"
        for d, b in zip(number(allcomp.delta_alt_ref), allcomp.knockdown_target_log2fc)]
    allcomp["conditional_direction_assumption"] = "motif_binding_tracks_TF_dose; not_tested_allelic_gene_effect"
    write(allcomp, out / "all_component_chain_review.tsv.gz")
    primary = allcomp.loc[allcomp.cell.eq("K562")]
    p1 = primary.loc[primary.primary_ordinary_priority.str.startswith("P1")].copy()
    if p1.rsid.nunique() != 14 or set(p1.rsid) != set(P1_TRAITS):
        raise ValueError("Frozen 14-P1 panel changed")
    significant = primary.loc[primary.pair_state.eq("BH_supported")].copy()
    if set(map(tuple, significant[PAIR].drop_duplicates().to_numpy())) != set(map(tuple, sig[PAIR].to_numpy())):
        raise ValueError("Significant pair back-mapping mismatch")
    focus = pd.concat([p1, significant], ignore_index=True).drop_duplicates(["chain_id", "tf_gene_id"])
    print("Reviewing fixed 47 pairs and 14 P1 variants", len(focus), flush=True)
    # Resolve missing matrix coverage from the original matrix identifiers.
    rawp = ext / "resources/raw/data/Perturbseq/geneLevel/K562GW/limma_P_sum.txt"
    headers = set(pd.read_csv(rawp, sep="\t", nrows=0).columns) - {"GENE"}
    targets = set(pd.read_csv(rawp, sep="\t", usecols=["GENE"], dtype=str).GENE.str.replace(r"\.\d+$", "", regex=True))
    def missing_reason(row):
        if row.gene_pair_measured == "True":
            return "measured"
        missing = []
        if row.tf_source_symbol not in headers:
            missing.append("TF_column_unavailable_or_identifier_unresolved")
        if row.target_gene_id not in targets:
            missing.append("target_expression_row_unavailable")
        return ";".join(missing) or "numeric_result_unavailable"
    focus["matrix_coverage_reason"] = [missing_reason(r) for r in focus.itertuples()]
    # Cached peak overlaps are a bounded existing review, not new binding assays.
    chip, public = json.loads(paths[7].read_text()), json.loads(paths[8].read_text())
    released = {r["file"] for r in public["records"] if r.get("status") == "released" and r.get("assembly") == "GRCh38"}
    def chip_context(row):
        exact = [r for r in chip["matches"] if r["rsid"] == row.rsid and r["tf"] == row.tf_component]
        availability = [r for r in chip["availability"] if r["rsid"] == row.rsid and r["tf"] == row.tf_component]
        verified = [r["file"] for r in exact if r.get("md5_verified") and r["file"] in released]
        status = ("cached_exact_component_peak_overlap" if verified else "cached_peak_metadata_not_fully_reviewed" if exact
                  else "cached_selected_collection_no_peak" if any(r["selected_files"] > 0 for r in availability)
                  else "no_file_in_cached_selected_collection" if availability else "not_in_cached_peak_review")
        return status, ";".join(verified), join_values(r["tf"] for r in chip["matches"] if r["rsid"] == row.rsid and r["tf"] != row.tf_component)
    z = [chip_context(r) for r in focus.itertuples()]
    focus[["cached_chip_status", "cached_chip_files", "other_TF_peak_competitors"]] = pd.DataFrame(z, index=focus.index)
    construct = json.loads(paths[9].read_text())["constructs"]
    draft_variants = {r["rsid"] for r in construct}
    focus["existing_construct_draft"] = focus.rsid.isin(draft_variants)
    focus["synthesis_ready"] = [any(r["rsid"] == rs and r.get("synthesis_ready") for r in construct) for rs in focus.rsid]
    # Functional program membership and perturbation support remain separate.
    members, effects = read(paths[4]), read(paths[5])
    members = members.loc[number(members["rank"]).le(200)].rename(columns={"gene_id": "target_gene_id", "rank": "target_program_rank"})
    need = ["gene_id", "program", "knockdown_beta", "q_all_gene_program_tests"]
    ef = effects.loc[effects.gene_id.ne(""), need].copy()
    if ef.duplicated(["gene_id", "program"]).any():
        raise ValueError("Ambiguous stable-ID program effects")
    for c in need[2:]:
        ef[c] = number(ef[c])
    prog = focus.merge(members[["target_gene_id", "program", "program_label", "target_program_rank"]], on="target_gene_id")
    tfef = ef.rename(columns={"gene_id": "tf_gene_id", "knockdown_beta": "tf_program_beta", "q_all_gene_program_tests": "tf_program_q"})
    tgef = ef.rename(columns={"gene_id": "target_gene_id", "knockdown_beta": "target_program_beta", "q_all_gene_program_tests": "target_program_q"})
    prog = prog.merge(tfef, on=["tf_gene_id", "program"], how="left", validate="many_to_one")
    prog = prog.merge(tgef, on=["target_gene_id", "program"], how="left", validate="many_to_one")
    write(prog, out / "focus_program_evidence.tsv.gz")
    tfprogram = prog.loc[prog.tf_program_q.le(.05)].groupby(["chain_id", "tf_gene_id"]).program.agg(join_values)
    targetprogram = prog.loc[prog.target_program_q.le(.05)].groupby(["chain_id", "tf_gene_id"]).program.agg(join_values)
    index = pd.MultiIndex.from_frame(focus[["chain_id", "tf_gene_id"]])
    focus["TF_supported_target_member_programs"] = tfprogram.reindex(index).fillna("").to_numpy()
    focus["target_knockdown_supported_member_programs"] = targetprogram.reindex(index).fillna("").to_numpy()
    write(focus, out / "focus_component_chain_review.tsv.gz")
    # All available trait-specific QC rows: retain source values and absent traits.
    gf = genetics.loc[genetics.cell.eq("K562") & genetics.variant_key.isin(focus.variant_key)].copy()
    if gf.duplicated(["cell", "variant_key", "trait"]).any() or genetics.trait.nunique() != 14:
        raise ValueError("Trait evidence keys/panel changed")
    write(gf, out / "focus_14trait_genetic_QC.tsv.gz")
    joined = focus.merge(gf, on=["cell", "variant_key"], suffixes=("", "_genetic"), validate="many_to_many")
    if not joined.ref.eq(joined.ref_genetic).all() or not joined.alt.eq(joined.alt_genetic).all():
        raise ValueError("Allele mismatch in genetic evidence join")
    write(joined, out / "chain_component_14trait_QC.tsv.gz")
    candidates = chains.loc[chains.cell.eq("K562")].groupby("variant_key").target_gene_symbol.agg(join_values).to_dict()
    # Bounded pair-level review: every fixed significant pair remains represented.
    pair_rows = []
    for pair in sig.itertuples(index=False):
        d = focus.loc[focus.tf_gene_id.eq(pair.tf_gene_id) & focus.target_gene_id.eq(pair.target_gene_id)]
        ordinary = d.loc[d.primary_ordinary_priority.str.startswith(("P1", "P2"))]
        tiers = {x[:2] for x in d.primary_ordinary_priority if x.startswith(("P1", "P2", "P3"))}
        best = next((x for x in ("P1", "P2", "P3") if x in tiers), "outside_primary")
        coherent = ordinary.loc[ordinary.ai_status.eq("multifamily_direction_concordant")]
        pair_rows.append(dict(pair_id=d.pair_id.iloc[0], tf_current_symbols=join_values(d.tf_component),
            tf_source_symbol=pair.tf_source_symbol, tf_gene_id=pair.tf_gene_id,
            target=pair.target_source_symbol, target_gene_id=pair.target_gene_id,
            knockdown_log2fc=pair.knockdown_target_log2fc, raw_p=pair.knockdown_target_p,
            q_K562=pair.q_K562_candidate_pairs, best_original_tier=best,
            variants=join_values(d.rsid), variant_keys=join_values(d.variant_key),
            ordinary_screen_variants=join_values(ordinary.rsid), ordinary_screen_variants_n=ordinary.variant_key.nunique(),
            AI_concordant_variants=join_values(coherent.rsid), AI_concordant_variants_n=coherent.variant_key.nunique(),
            TF_supported_member_programs=join_programs(d.TF_supported_target_member_programs),
            cached_chip_status=join_values(d.cached_chip_status),
            motif_or_expression_gap_chains=int((~d.motif_screen_pass.eq("True") | ~d.expressed_both_reps.eq("True")).sum()),
            review_group=review_group(best, not coherent.empty)))
    pair_review = pd.DataFrame(pair_rows).sort_values(["best_original_tier", "q_K562"])
    write(pair_review, out / "fixed47_pair_review.tsv")
    sigfocus = focus.loc[focus.pair_state.eq("BH_supported")]
    shortlist = []
    for key, d in sigfocus.loc[sigfocus.primary_ordinary_priority.str.startswith(("P1", "P2"))].groupby("variant_key"):
        d = d.sort_values("q_K562_candidate_pairs")
        first = d.iloc[0]
        shortlist.append(dict(rsid=first.rsid, variant_key=key, original_tier=first.primary_ordinary_priority,
            supported_pairs_n=d[PAIR].drop_duplicates().shape[0], TFs=join_values(d.tf_component),
            targets=join_values(d.target_gene_symbol), best_pair=f"{first.tf_component}→{first.target_gene_symbol}",
            knockdown_log2fc=first.knockdown_target_log2fc, raw_p=first.knockdown_target_p,
            q_K562=first.q_K562_candidate_pairs, ai_status=first.ai_status, ai_direction=first.ai_direction,
            competing_targets=candidates[key], program_support=join_programs(d.TF_supported_target_member_programs),
            literature_role="existing_locus_positive_control_AP1_not_MAFK_validation" if first.rsid == "rs187500777" else "not_reaudited_for_novelty",
            gene_specific_AI_direction="not_available", **representative(gf, key, first.rsid)))
    shortlist = pd.DataFrame(shortlist)
    shortlist["AI_concordant"] = shortlist.ai_status.eq("multifamily_direction_concordant")
    shortlist = shortlist.sort_values(["AI_concordant", "q_K562"], ascending=[False, True])
    write(shortlist, out / "ordinary_pair_supported_variant_review.tsv")
    # Diagnose P1 without changing its multiple-testing family or causal labels.
    p1rows = []
    for key, d in focus.loc[focus.primary_ordinary_priority.str.startswith("P1")].groupby("variant_key"):
        paird = d.drop_duplicates(PAIR).copy()
        measured = paird.loc[paird.gene_pair_measured.eq("True") & paird.knockdown_target_p.notna()]
        nominal = measured.loc[measured.knockdown_target_p.lt(.05)]
        first = d.iloc[0]
        best = measured.sort_values("knockdown_target_p").iloc[0] if not measured.empty else None
        p1rows.append(dict(rsid=first.rsid, variant_key=key, pair_components_n=len(paird),
            measured_pairs_n=len(measured), unmeasured_pairs_n=len(paird) - len(measured),
            nominal_pairs_n=len(nominal), BH_pairs_n=int(measured.q_K562_candidate_pairs.le(.05).sum()),
            minimum_raw_p=best.knockdown_target_p if best is not None else None,
            minimum_q=measured.q_K562_candidate_pairs.min(),
            best_nominal_pair=f"{best.tf_component}→{best.target_gene_symbol}" if best is not None else "",
            best_pair_log2fc=best.knockdown_target_log2fc if best is not None else None,
            max_abs_tested_log2fc=measured.knockdown_target_log2fc.abs().max(),
            review_state="no_measured_pairs" if measured.empty else "nominal_only_not_BH" if not nominal.empty else "measured_no_nominal_support",
            missing_coverage_reason=join_values(paird.loc[paird.gene_pair_measured.ne("True"), "matrix_coverage_reason"]),
            unmeasured_targets=join_values(paird.loc[paird.gene_pair_measured.ne("True"), "target_gene_symbol"]),
            TFs=join_values(d.tf_component), competing_targets=candidates[key], ai_status=first.ai_status,
            cached_chip_files=join_values(d.cached_chip_files),
            TF_supported_member_programs=join_programs(d.TF_supported_target_member_programs),
            existing_construct_draft=first.existing_construct_draft, synthesis_ready=first.synthesis_ready,
            original_priority_preserved=True, **representative(gf, key, first.rsid)))
    p1review = pd.DataFrame(p1rows).sort_values("minimum_raw_p")
    write(p1review, out / "P1_14_variant_diagnostics.tsv")
    write(focus.loc[focus.primary_ordinary_priority.str.startswith("P1")].drop_duplicates(["variant_key"] + PAIR), out / "P1_all_pair_details.tsv.gz")
    write(read(paths[6]), out / "existing_program_context.tsv")
    # Explicit absence table: unavailable trait rows are not PIP=0.
    coverage = pd.MultiIndex.from_product([sorted(focus.variant_key.unique()), sorted(genetics.trait.unique())], names=["variant_key", "trait"]).to_frame(index=False)
    coverage = coverage.merge(gf[["variant_key", "trait"]].assign(source_trait_row_available=True), how="left", on=["variant_key", "trait"], validate="one_to_one")
    coverage["source_trait_row_available"] = coverage.source_trait_row_available.fillna(False).astype(bool)
    write(coverage, out / "trait_row_coverage.tsv")
    if len(pair_review) != 47 or len(p1review) != 14 or p1review.BH_pairs_n.sum() != 0:
        raise ValueError("Review reconciliation failed")
    for path, digest in hashes.items():
        if sha(path) != digest:
            raise ValueError("Frozen source changed during review")
    dump(out / "input_sha256.json", hashes)
    payload = dict(pairs=pair_review.to_dict("records"), p1=p1review.to_dict("records"), shortlist=shortlist.to_dict("records"))
    dump(out / "bounded_review_payload.json", payload)
    summary = dict(status="complete", fixed_significant_pairs=len(pair_review),
        ordinary_screen_supported_pairs=int(pair_review.ordinary_screen_variants_n.gt(0).sum()),
        ordinary_screen_supported_variants=len(shortlist),
        ordinary_AI_concordant_variants=int(shortlist.ai_status.eq("multifamily_direction_concordant").sum()),
        fixed_P1_variants=len(p1review), P1_pair_components=int(p1review.pair_components_n.sum()),
        P1_measured_pair_components=int(p1review.measured_pairs_n.sum()),
        P1_unmeasured_pair_components=int(p1review.unmeasured_pairs_n.sum()),
        P1_nominal_pair_components=int(p1review.nominal_pairs_n.sum()),
        P1_nominal_variants=int(p1review.nominal_pairs_n.gt(0).sum()), P1_BH_pairs=int(p1review.BH_pairs_n.sum()),
        P1_states=p1review.review_state.value_counts().to_dict(),
        scope="all 14 traits; K562 primary; other cells cross-context only",
        original_results_modified=False, original_tiers_modified=False, original_BH_family_modified=False,
        causal_gene_direction_claim=False, independent_assay_families_added=1,
        independent_q_recalculation_passed=True)
    dump(out / "summary.json", summary)
    dump(out / "COMPLETE.json", {p.name: sha(p) for p in out.iterdir() if p.is_file()})
    print(json.dumps(clean(summary), indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=Path("/__vartfbridge__/work/varTFBridge"))
    parser.add_argument("--external", type=Path, default=Path("/__vartfbridge__/work/varTFBridge/foodie_ota_perturbseq_20261025"))
    parser.add_argument("--out", type=Path, required=True)
    main(parser.parse_args())
