#!/usr/bin/env python3
"""Independent cohort/QC/CRISPR/alias and locus checks for the 28-row review."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def read(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False)


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as handle:
        for data in iter(lambda: handle.read(2**20), b""):
            h.update(data)
    return h.hexdigest()


def main(a):
    root = a.run / "results_v2"
    receipt = json.loads((root / "COMPLETE.json").read_text())
    assert receipt["status"] == "passed"
    selection = json.loads((a.run / "selection.json").read_text())
    fixed = read(a.run / "fixed28.tsv")
    assert len(fixed) == 28 and fixed.variant_key.is_unique
    assert set(fixed.variant_key) == set(selection["keys"])
    for path, sha in selection["inputs_sha256"].items():
        assert digest(Path(path)) == sha
    g = read(root / "all14trait_genetic_QC.tsv")
    assert not g.duplicated(["trait", "variant_key"]).any()
    for c in ("FINEMAP_qc_pip", "GCTB_qc_pip"):
        g[c] = pd.to_numeric(g[c], errors="coerce")
    for trait, d in g.groupby("trait"):
        l = pd.read_csv(a.panel / "traits" / trait / "locus_qc.tsv", sep="\t", dtype=str)
        sat = set(l.loc[l.kmax10_saturation_screen.eq("True"), "locus_id"])
        common = d.reference_status.eq("reference_validated_normalized")
        for flag in ("normalized_duplicate_key", "finemap_duplicate_key", "low_ld_mac_lt20"):
            common &= d[flag].astype(str).eq("False")
        for method, raw in (("FINEMAP", "finemap_pip"), ("GCTB", "gctb_PIP")):
            p = pd.to_numeric(d[raw], errors="coerce")
            eligible = common & p.between(0, 1)
            if method == "FINEMAP":
                eligible &= ~d.locus_id.isin(sat)
            else:
                eligible &= d.gctb_match_status.eq("exact_hg38_allele_pair")
                for flag in ("gctb_rhat_flag", "gctb_rhat_missing_or_nonfinite", "gctb_pip_invalid",
                             "gctb_skeptical", "cross_reference_af_difference_gt01"):
                    eligible &= d[flag].astype(str).eq("False")
            np.testing.assert_allclose(d[method + "_qc_pip"], p.where(eligible), equal_nan=True, atol=0, rtol=0)
    dual = ~g.oversized & g.FINEMAP_qc_pip.ge(.9) & g.GCTB_qc_pip.ge(.9)
    assert set(g.loc[dual, "variant_key"]) == set(fixed.variant_key)
    presence = read(root / "trait_presence.tsv")
    assert len(presence) == 28 * 14
    assert int(presence.regional_record_present.sum()) == len(g)
    c = read(root / "existing_CRISPR_all_competing_genes.tsv")
    valid = c.ValidConnection.astype(str).str.lower().eq("true")
    regulated = c.Regulated.astype(str).str.lower().eq("true")
    assert ((c.review_status.eq("positive")) == (valid & regulated)).all()
    for r in c.itertuples():
        p = int(r.variant_key.split(":")[1]) - 1
        assert bool(r.SNP_inside_perturbed_interval) == (r.chromStart <= p < r.chromEnd)
    v = read(root / "variant28_review.tsv")
    expected = set(c.loc[valid & regulated & c.SNP_inside_perturbed_interval, "variant_key"])
    actual = set(v.loc[v.direct_CRISPR_positive_genes.ne(""), "variant_key"])
    assert expected == actual
    ref = read(root / "reference_checks.tsv")
    assert len(ref) == 28 and ref.reference_pass.all()
    ctx = read(root / "gencode_v49_feature_overlaps.tsv.gz")
    coding = set(ctx.loc[ctx.feature.eq("CDS"), "variant_key"])
    assert coding == {"20:35284412:C>A"}
    # Report per-trait clumping units; validated MCH LD merges are a separate sensitivity.
    units = read(a.base / "foodie_mch_allqc_ld_calibration_20261025/prepared/unit_membership.tsv")
    rows = []
    for t, d in g.loc[dual].groupby("trait"):
        rows.append(dict(trait=t, variants=d.variant_key.nunique(), loci=d.locus_id.nunique(),
                         unit_definition="nominal_clumping_region_not_residual_LD_certified"))
        if t == "MCH":
            for threshold in (.1, .2):
                u = units.loc[units.threshold.eq(threshold)]
                m = d.merge(u, on="locus_id", how="left", validate="many_to_one")
                assert m.unit_id.notna().all()
                rows.append(dict(trait=t, variants=d.variant_key.nunique(), loci=m.unit_id.nunique(),
                                 unit_definition=f"validated_MCH_whole_locus_LD_r2_{threshold}"))
    pd.DataFrame(rows).to_csv(a.run / "locus_accounting.tsv", sep="\t", index=False)
    out = dict(status="passed", variants=28, exact_cohort_and_source_hashes_passed=True,
               genetic_rows=len(g), absent_trait_records=len(presence) - len(g),
               independent_QC_and_missingness_passed=True, same_trait_dual09_passed=True,
               CRISPR_uppercase_FALSE_is_not_positive=True, direct_CRISPR_positive_variants=len(expected),
               coding_overlap_variants=len(coding), reference_checks=28,
               no_expanded_pair_family_FDR_or_causal_claim=True)
    (a.run / "independent_audit.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--base", type=Path, default=Path("/__vartfbridge__/work/varTFBridge"))
    p.add_argument("--panel", type=Path, default=Path("/__vartfbridge__/work/finemap_gctb_foodie_ai_20261010/panel"))
    main(p.parse_args())
