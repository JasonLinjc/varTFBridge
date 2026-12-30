#!/usr/bin/env python3
"""Attach explicit human review roles, without changing any original tier."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROLES = {
    "published_reference": {"rs1175550", "rs73660574", "rs57565032"},
    "published_statistical_target_support": {"rs4737010"},
    "published_target_conflict": {"rs6592965"},
    "coding_context_hold": {"rs1802241"},
    "priority_for_missing_evidence": {"rs183034862", "rs115730158", "rs147899431", "rs117111916"},
    "original_experimental_route_preserved": {"rs144204502", "rs4332427"},
    "published_prediction_or_thesis_context": {"rs376911010", "rs115806594"},
    "AI_conflict_sensitivity": {"rs73900579"},
}


def main(a):
    root = a.run / "results_v2"
    out = a.run / "curated"
    out.mkdir(exist_ok=False)
    audit = json.loads((a.run / "independent_audit.json").read_text())
    assert audit["status"] == "passed"
    d = pd.read_csv(root / "variant28_review.tsv", sep="\t", keep_default_na=False)
    g = pd.read_csv(root / "all14trait_genetic_QC.tsv", sep="\t", keep_default_na=False)
    for col in ("FINEMAP_qc_pip", "GCTB_qc_pip"):
        g[col] = pd.to_numeric(g[col], errors="coerce")
    hits = pd.read_csv(root / "selected_chip_peak_hits.tsv", sep="\t", keep_default_na=False)
    lit = json.loads((a.run / "literature_review.json").read_text())
    rows = []
    for r in d.to_dict("records"):
        key, rsid = r["variant_key"], r["rsid"]
        gg = g.loc[g.variant_key.eq(key)]
        qualifying = gg.loc[gg.same_trait_dual09].copy()
        # Representative display chosen within a real qualifying same-trait row; never marginal maxima.
        qualifying["minimum_pip"] = qualifying[["FINEMAP_qc_pip", "GCTB_qc_pip"]].min(axis=1)
        representative = qualifying.sort_values(["minimum_pip", "trait"], ascending=[False, True], kind="stable").iloc[0]
        own_tfs = {tf for label in r["candidate_TFs"].split(";") for tf in label.split("::")}
        hg = hits.loc[hits.variant_key.eq(key)]
        motif_tf_hits = sorted(set(hg.tf) & own_tfs)
        competition_hits = sorted(set(hg.tf) - own_tfs)
        l = lit["variants"].get(rsid, {"role": "bounded_search_no_confirmed_primary_functional_mechanism",
                                         "evidence": lit["default_for_unlisted_variants"], "sources": []})
        roles = [name for name, ids in ROLES.items() if rsid in ids]
        assert len(roles) <= 1
        r.update(review_role=roles[0] if roles else "retained_needs_evidence",
                 motif_TF_chip_support=";".join(motif_tf_hits), competitor_only_chip_support=";".join(competition_hits),
                 display_trait=representative.trait, effect_allele=representative.alt,
                 beta_alt=representative.gwas_beta_alt, finemap_qc_pip=representative.FINEMAP_qc_pip,
                 gctb_qc_pip=representative.GCTB_qc_pip,
                 display_trait_global_rhat_warning=representative.gctb_global_rhat_flags,
                 display_trait_nonfinite_parameter_sd=representative.gctb_nonfinite_parameter_sd,
                 literature_role=l["role"], literature_evidence=l["evidence"],
                 literature_sources=";".join(l["sources"]), literature_network_issue=l.get("network_issue", ""))
        rows.append(r)
    result = pd.DataFrame(rows)
    assert len(result) == 28 and result.variant_key.is_unique
    assert set(result.loc[result.review_role.eq("coding_context_hold"), "variant_key"]) == {"20:35284412:C>A"}
    assert set(result.loc[result.review_role.eq("priority_for_missing_evidence"), "rsid"]) == ROLES["priority_for_missing_evidence"]
    result.to_csv(out / "variant28_curated_review.tsv", sep="\t", index=False)
    summary = dict(status="complete", variants=28, role_counts=result.review_role.value_counts().to_dict(),
                   variants_with_any_selected_TF_chip=int(result.chip_files_n.gt(0).sum()),
                   variants_with_current_motif_TF_chip=int(result.motif_TF_chip_support.ne("").sum()),
                   AI_missing=int(result.ai_status.str.startswith("not_scored").sum()),
                   noncoding_main_panel_on_hold_coding_overlap=1,
                   original_tiers_and_thresholds_changed=False, new_mechanism_claims=False,
                   novelty_certified=False, source_audit=audit)
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True)
    main(p.parse_args())
