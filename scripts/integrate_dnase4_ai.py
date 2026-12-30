#!/usr/bin/env python3
"""Append new predictions to a separate four-candidate review, preserving the old review."""
import argparse
import json
from pathlib import Path

import pandas as pd


def main(a):
    r = a.run
    audit = json.loads((r / "metadata/independent_audit.json").read_text())
    assert audit["status"] == "passed"
    variants = pd.read_csv(r / "inputs/edits.tsv", sep="\t", keep_default_na=False)
    keys = set(variants.loc[variants.role.eq("new_candidate"), "match_key"])
    source = a.base / "dnase_peak_dual28_review_20261026/curated/variant28_curated_review.tsv"
    review = pd.read_csv(source, sep="\t", keep_default_na=False)
    review = review.loc[review.variant_key.isin(keys)]
    ai = pd.read_csv(r / "outputs/new4_direction_robustness.tsv", sep="\t", keep_default_na=False)
    ai = ai.rename(columns={"rsid": "ai_rsid"})
    joined = review.merge(ai, on="variant_key", validate="one_to_one")
    assert len(joined) == 4 and joined.rsid.eq(joined.ai_rsid).all()
    joined = joined.rename(columns={"ai_status": "prior_missing_AI_status"})
    joined["new_AI_role"] = "prediction_not_experimental_validation"
    joined["gene_expression_direction_inferred"] = False
    joined.to_csv(r / "outputs/new4_integrated_review.tsv", sep="\t", index=False)
    # Explicit evidence gaps remain; no replacement of the historical review or P1 labels.
    cols = ["rsid", "variant_key", "candidate_genes", "motif_TF_chip_support", "UTR_overlap_any_transcript",
            "any_trait_method_discrepancy", "ai_status_legacy_rule", "family_directions",
            "reporter_primary_direction", "reporter_robust_direction", "reporter_robust_outputs",
            "accessibility_primary_direction", "accessibility_robust_direction", "accessibility_robust_outputs"]
    joined[cols].to_csv(r / "outputs/new4_evidence_summary.tsv", sep="\t", index=False)
    (r / "metadata/integration.json").write_text(json.dumps(dict(status="complete", variants=4,
         prior_review_preserved=True, original_priorities_changed=False,
         inference="Compare reporter and accessibility separately; directions are not target expression or GWAS beta",
         audit=audit), indent=2) + "\n")
    print(joined[cols].to_string(index=False), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--base", type=Path, default=Path("/__vartfbridge__/work/varTFBridge"))
    main(p.parse_args())
