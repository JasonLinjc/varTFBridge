#!/usr/bin/env python3
"""Independent bedtools, frozen-score and same-trait genetic audit."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd

from compare_foodie_dnase import ANNOTATIONS, dump, sha


def main(args):
    run = args.run
    out = run / args.out_name
    out.mkdir(exist_ok=False)
    receipt = json.loads((run / "projection_COMPLETE.json").read_text())
    assert receipt["old_FOODIE_regression_passed"] == 14
    cr = json.loads((run / "chains/COMPLETE.json").read_text())
    assert cr["status"] == "passed" and cr["old_results_unmodified"]
    selected = pd.read_csv(run / "selected_14trait_variants.tsv.gz", sep="\t", keep_default_na=False)
    for c in ("FINEMAP_qc_pip", "GCTB_qc_pip"):
        selected[c] = pd.to_numeric(selected[c], errors="coerce")
    assert not selected.duplicated(["trait", "variant_key"]).any()
    assert (selected.FINEMAP_qc_pip.ge(.1) | selected.GCTB_qc_pip.ge(.1)).all()
    qc_rows = 0
    for trait, g in selected.groupby("trait"):
        qpath = args.panel / "traits" / trait / "locus_qc.tsv"
        q = pd.read_csv(qpath, sep="\t", dtype=str)
        saturated = set(q.loc[q.kmax10_saturation_screen.eq("True"), "locus_id"])
        common = g.reference_status.eq("reference_validated_normalized")
        for flag in ("normalized_duplicate_key", "finemap_duplicate_key", "low_ld_mac_lt20"):
            common &= g[flag].astype(str).eq("False")
        for method, raw in (("FINEMAP", "finemap_pip"), ("GCTB", "gctb_PIP")):
            expected = pd.to_numeric(g[raw], errors="coerce")
            mask = common & expected.between(0, 1)
            if method == "FINEMAP":
                mask &= ~g.locus_id.isin(saturated)
            else:
                mask &= g.gctb_match_status.eq("exact_hg38_allele_pair")
                for flag in ("gctb_rhat_flag", "gctb_rhat_missing_or_nonfinite", "gctb_pip_invalid",
                             "gctb_skeptical", "cross_reference_af_difference_gt01"):
                    mask &= g[flag].astype(str).eq("False")
            np.testing.assert_allclose(g[method + "_qc_pip"], expected.where(mask), equal_nan=True, atol=0, rtol=0)
        qc_rows += len(g)
    for c in ANNOTATIONS:
        assert selected.groupby("variant_key")[c].nunique().max() == 1
    unique = selected.drop_duplicates("variant_key").copy()
    vbed = out / "selected_REF_spans.bed"
    with vbed.open("w") as h:
        for key in unique.variant_key:
            chrom, pos, alleles = key.split(":")
            s = int(pos) - 1
            e = s + len(alleles.split(">")[0])
            h.write(f"chr{chrom}\t{s}\t{e}\t{key}\n")
    independent = {}
    for c in ANNOTATIONS:
        annotation = run / "annotations" / f"{c}.bed"
        result = subprocess.run([str(args.bedtools), "intersect", "-u", "-a", str(vbed), "-b", str(annotation)],
                                check=True, text=True, capture_output=True)
        actual = {line.split("\t")[3] for line in result.stdout.splitlines()}
        expected = set(unique.loc[unique[c], "variant_key"])
        assert actual == expected, c
        independent[c] = len(actual)
    # Scores for shared SNPs must exactly reproduce the previous scan, within floating point tolerance.
    new = pd.read_csv(run / "chains/passing_allele_motif_scores.tsv.gz", sep="\t")
    old = pd.read_csv(args.base / "foodie_erythroid14_projection_20261022/results/evidence/all_resolved_motif_allele_scores.tsv.gz", sep="\t")
    old_pass = old.loc[old.modulation.abs().ge(.1) & old.binding_fraction.ge(.5)]
    seq_qc = pd.read_csv(run / "chains/sequence_qc.tsv", sep="\t")
    scored_keys = set(seq_qc.loc[seq_qc.status.eq("scored"), "variant_key"])
    old_pass = old_pass.loc[old_pass.variant_key.isin(scored_keys)]
    shared = old_pass.merge(new, on=["variant_key", "motif_id"], suffixes=("_old", "_new"), validate="one_to_one")
    assert len(shared) == len(old_pass)
    for c in ("ref_score", "alt_score", "delta_alt_ref", "modulation", "center_offset", "reverse_strand", "binding_fraction"):
        np.testing.assert_allclose(shared[c + "_old"], shared[c + "_new"], atol=1e-12, rtol=0)
    chains = pd.read_csv(run / "chains/symmetric_candidate_chains.tsv.gz", sep="\t", keep_default_na=False)
    for r in chains.itertuples():
        _, pos, _ = r.variant_key.split(":")
        p = int(pos) - 1
        center = p + r.center_offset
        assert r.annotation_start <= p < r.annotation_end
        assert r.annotation_start <= center < r.annotation_end
        assert r.element_start <= p < r.element_end
        assert r.element_start <= center < r.element_end
    # Independent numpy same-trait rule; never pair different traits' marginal maxima.
    ordinary = selected.loc[~selected.oversized]
    strong_by_key = set(ordinary.loc[(ordinary.FINEMAP_qc_pip >= .9) | (ordinary.GCTB_qc_pip >= .9)
                                     | ((ordinary.FINEMAP_qc_pip >= .5) & (ordinary.GCTB_qc_pip >= .5)), "variant_key"])
    for key, d in chains.groupby("variant_key"):
        assert d.ordinary_strong.nunique() == 1
        assert bool(d.ordinary_strong.iloc[0]) == (key in strong_by_key)
    # Full benchmark summaries are descriptive and do not recycle the old pair-family q as a new family.
    assert cr["expanded_pair_family_not_retested"] and cr["AI_selection_biased"]
    summary = dict(status="passed", traits_verified=14, unique_selected=len(unique),
                   bedtools_independent_overlap=independent, old_passing_motif_scores_reproduced=len(shared),
                   chain_geometry_checked=len(chains), same_trait_strong_checked=True,
                   missing_PIP_not_zero=True, old_FOODIE_selected_regression=14,
                   selected_trait_variant_QC_rows_rechecked=qc_rows,
                   no_new_causal_claims=True)
    dump(out / "COMPLETE.json", summary)
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--out-name", default="audit_v2")
    p.add_argument("--panel", type=Path, default=Path("/__vartfbridge__/work/finemap_gctb_foodie_ai_20261010/panel"))
    p.add_argument("--base", type=Path, default=Path("/__vartfbridge__/work/varTFBridge"))
    p.add_argument("--bedtools", type=Path, default=Path("/__vartfbridge__/shared/software/bedtools/2.31.0/bedtools"))
    main(p.parse_args())
