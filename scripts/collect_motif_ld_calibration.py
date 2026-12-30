#!/usr/bin/env python3
"""Audit conditional-null outputs and collect small evidence summaries."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def bh(values):
    p = np.asarray(values, dtype=float)
    assert np.isfinite(p).all() and ((p >= 0) & (p <= 1)).all()
    order = np.argsort(p, kind="stable")
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    adjusted = np.minimum(1, np.minimum.accumulate(ranked[::-1])[::-1])
    result = np.empty(len(p))
    result[order] = adjusted
    return result


def main(args):
    results, dominance, stability, convergence, matching, provenance = [], [], [], [], [], {}
    identity = ["trait", "method", "cell", "motif_id"]
    for trait in ("MCH", "MCV", "RBCDW"):
        root = args.root
        null_root, review_root = root / "null" / trait, root / "review" / trait
        ns = json.loads((null_root / "summary.json").read_text())
        rs = json.loads((review_root / "summary.json").read_text())
        ls = json.loads((root / "ld" / trait / "summary.json").read_text())
        assert ns["status"] == "conditional_spatial_calibration_complete"
        assert rs["status"] == "background_and_dominance_review_complete"
        assert ls["status"] == "ld_units_verified" and not ls["genotype_exported"]
        assert ns["reference_shifts"] == 9999 and ns["pseudo_observations"] == 1000
        units = pd.read_csv(root / "ld" / trait / "unit_membership.tsv", sep="\t")
        assert units.loc[units.threshold.eq(.1), "max_cross_unit_r2"].lt(.1 + 1e-8).all()
        null = pd.read_csv(null_root / "conditional_null_results.tsv", sep="\t")
        assert len(null) == 252 and not null.duplicated(identity + ["endpoint"]).any()
        assert null.p_raw_mc_for_audit.between(.0001, 1).all()
        assert not null.biological_exchangeability_validated.any()
        assert null.p_spatial_conditional.notna().eq(null.calibration_status.eq("internal_mc_pass")).all()
        old = pd.read_csv(args.pilot / "results" / trait / "descriptive_comparison.tsv", sep="\t")
        for endpoint, layer in [("FOODIE_raw_shift", "FOODIE_raw"), ("DNase_union_shift", "DNase_union")]:
            compare = null.loc[null.endpoint.eq(endpoint)].merge(
                old.loc[old.layer.eq(layer), identity + ["observed_all"]],
                on=identity, validate="one_to_one")
            assert len(compare) == 84
            np.testing.assert_allclose(compare.observed, compare.observed_all, atol=1e-8, rtol=1e-8)
        conditioned = null.loc[null.endpoint.eq("FOODIE_within_DNase")].set_index(identity)
        unconditioned = null.loc[null.endpoint.eq("FOODIE_raw_shift")].set_index(identity).reindex(conditioned.index)
        assert (conditioned.observed <= unconditioned.observed + 1e-9).all()
        with np.load(null_root / "null_draws.npz") as draws:
            total = draws["totals"]
            assert total.shape == (3, 3, 14, 12999, 2)
            assert np.isfinite(total).all() and (total >= -1e-12).all()
            # The observed statistic is the first draw, not an extra null draw.
            for ci, cell in enumerate(draws["cells"]):
                for ei, endpoint in enumerate(draws["endpoints"]):
                    for mi, motif in enumerate(draws["motifs"]):
                        for pi, method in enumerate(draws["methods"]):
                            record = null.loc[null.cell.eq(cell) & null.endpoint.eq(endpoint)
                                              & null.motif_id.eq(motif) & null.method.eq(method)].iloc[0]
                            values = total[ci, ei, mi, :, pi]
                            np.testing.assert_allclose(record.observed, values[0], atol=1e-10)
                            np.testing.assert_allclose(record.null_mean, values[1:10000].mean(), atol=1e-10)
                            p = (1 + int((values[1:10000] >= values[0] - 1e-12).sum()))/10000
                            np.testing.assert_allclose(record.p_raw_mc_for_audit, p, atol=1e-12)
        results.append(null)
        dominance.append(pd.read_csv(review_root / "locus_dominance.tsv", sep="\t"))
        stability.append(pd.read_csv(review_root / "background_stability.tsv", sep="\t"))
        convergence.append(pd.read_csv(review_root / "background_convergence.tsv", sep="\t"))
        for method, values in rs["matching"].items():
            matching.append(dict(trait=trait, method=method, **values))
        provenance[trait] = dict(ld=ls, background_review=rs, null=ns)
    results = pd.concat(results, ignore_index=True)
    primary = results.endpoint.eq("FOODIE_within_DNase")
    assert int(primary.sum()) == 252
    # Failed/noninformative hypotheses stay in the predeclared 252-test family.
    adjusted = bh(results.loc[primary, "p_spatial_conditional"].fillna(1).to_numpy())
    results.loc[primary, "q_conditional_family_252"] = adjusted
    results.loc[results.p_spatial_conditional.isna(), "q_conditional_family_252"] = np.nan
    results["interpretation"] = "conditional_spatial_only_not_biological_FDR"
    out = args.root / "collected"
    out.mkdir(exist_ok=False)
    results.to_csv(out / "conditional_null_results.tsv", sep="\t", index=False)
    pd.concat(dominance, ignore_index=True).to_csv(out / "locus_dominance.tsv", sep="\t", index=False)
    pd.concat(stability, ignore_index=True).to_csv(out / "background_stability.tsv", sep="\t", index=False)
    pd.concat(convergence, ignore_index=True).to_csv(out / "background_convergence.tsv", sep="\t", index=False)
    pd.DataFrame(matching).to_csv(out / "matching_summary.tsv", sep="\t", index=False)
    summary = dict(status="technical_collection_and_audit_passed", tests=len(results),
                   primary_family=252,
                   internal_calibration=results.loc[primary, "calibration_status"].value_counts().to_dict(),
                   conditional_q_lt005=int(results.loc[primary, "q_conditional_family_252"].lt(.05).sum()),
                   biological_discoveries_claimed=0,
                   notes="Conditional null and internal engine calibration do not establish biological exchangeability.",
                   stages=provenance)
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "stages"}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--pilot", type=Path, required=True)
    main(parser.parse_args())
