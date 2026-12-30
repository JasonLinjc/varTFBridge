#!/usr/bin/env python3
"""Expanded-background convergence and locus influence; no discovery claims."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from run_motif_perturbation_pilot import CELLS, METHODS, Intervals


def concentration(values):
    values = np.asarray(values, dtype=float)
    assert (values >= -1e-12).all()
    total = float(values.sum())
    if total <= 1e-12:
        return dict(top1_share=np.nan, top5_share=np.nan, effective_loci=np.nan, nonzero_loci=0)
    ordered = np.sort(values)[::-1]
    return dict(top1_share=float(ordered[0]/total), top5_share=float(ordered[:5].sum()/total),
                effective_loci=float(total*total/np.square(values).sum()),
                nonzero_loci=int((values > 1e-12).sum()))


def main(args):
    args.out.mkdir(parents=True, exist_ok=False)
    source = args.root / "results" / args.trait
    old = args.pilot / "results" / args.trait
    targets = pd.read_csv(source / "targets.tsv.gz", sep="\t", keep_default_na=False)
    previous = pd.read_csv(old / "targets.tsv.gz", sep="\t", keep_default_na=False)
    identity = ["method", "variant_key"]
    assert set(map(tuple, targets[identity].to_numpy())) == set(map(tuple, previous[identity].to_numpy()))
    t_old = previous.set_index(identity).sort_index()
    t_new = targets.set_index(identity).sort_index()
    np.testing.assert_allclose(t_old.pip, t_new.pip, rtol=0, atol=0)
    assert t_new.controls.ge(t_old.controls).all()
    pairs = pd.read_csv(source / "matched_pairs.tsv.gz", sep="\t", keep_default_na=False)
    pairs["rank"] = pairs.groupby(["method", "target"], sort=False).cumcount()
    seq = pd.read_csv(source / "sequence_qc.tsv.gz", sep="\t", dtype={"hg38_chrom": str},
                      usecols=["variant_key", "hg38_chrom", "hg38_pos", "score_status"])
    # Keep sequence coordinates for scored/used variants only.
    score_rows = pd.read_csv(source / "allele_scores.tsv.gz", sep="\t")
    index = seq.set_index("variant_key")
    scores = {k: g.set_index("variant_key") for k, g in score_rows.groupby("motif_id", sort=False)}
    del score_rows
    shared = 0
    for chunk in pd.read_csv(old / "allele_scores.tsv.gz", sep="\t", chunksize=100000):
        for motif, group in chunk.groupby("motif_id"):
            newer = scores[motif].loc[group.variant_key]
            numeric = ["ref_score", "alt_score", "delta_alt_ref", "modulation", "center_offset", "reverse_strand"]
            np.testing.assert_allclose(group[numeric], newer[numeric], atol=1e-12, rtol=0)
            shared += len(group)
    loci = pd.read_csv(source / "locus_contributions.tsv.gz", sep="\t")
    group_cols = ["trait", "method", "cell", "layer", "motif_id", "human_tf_symbols"]
    dominance, leave_one = [], []
    for key, group in loci.groupby(group_cols, sort=False):
        observed = group.observed_matched.to_numpy()
        differences = observed - group.expected_matched.to_numpy()
        total = float(differences.sum())
        stats = concentration(observed)
        absolute = concentration(np.abs(differences))
        loo = total - differences
        reversal = bool(((loo < -1e-12) & (total > 1e-12)
                         | (loo > 1e-12) & (total < -1e-12)).any())
        record = dict(zip(group_cols, key))
        record.update(stats, observed_matched_total=float(observed.sum()),
                      contrast_total=total, absolute_contrast_top1_share=absolute["top1_share"],
                      absolute_contrast_effective_loci=absolute["effective_loci"],
                      dominant_locus=group.iloc[int(observed.argmax())].locus_id if observed.sum() > 0 else "",
                      loo_contrast_min=float(loo.min()), loo_contrast_max=float(loo.max()),
                      loo_sign_reversal=reversal,
                      fragile=bool(stats["top1_share"] > .5 or stats["effective_loci"] < 5 or reversal))
        dominance.append(record)
        leave_one.extend(dict(zip(group_cols, key), excluded_locus=r.locus_id,
                              observed_contribution=float(r.observed_matched),
                              expected_contribution=float(r.expected_matched),
                              leave_one_out_contrast=float(value))
                         for r, value in zip(group.itertuples(), loo))
    pd.DataFrame(dominance).to_csv(args.out / "locus_dominance.tsv", sep="\t", index=False)
    pd.DataFrame(leave_one).to_csv(args.out / "leave_one_locus_out.tsv.gz", sep="\t", index=False)
    receipt = json.loads((args.pilot / "resources/receipt.json").read_text())
    annotation = {}
    for cell in CELLS:
        annotation[cell, "FOODIE_raw"] = Intervals([args.source / "input" / f"{cell}_NDR_Called_Footprints.bed"])
        annotation[cell, "DNase_union"] = Intervals(
            [Path(r["path"]) for r in receipt["files"] if r["cell"] == cell]
        )
    convergence = []
    for motif, s in scores.items():
        metadata = index.loc[s.index]
        for (cell, layer), intervals in annotation.items():
            hit = np.zeros(len(s), dtype=bool)
            for chrom, inds in metadata.reset_index().groupby("hg38_chrom").groups.items():
                inds = np.asarray(inds)
                x = metadata.iloc[inds].hg38_pos.to_numpy(dtype=int) - 1
                hit[inds] = intervals.contains("chr" + str(chrom).removeprefix("chr"), x) & intervals.contains(
                    "chr" + str(chrom).removeprefix("chr"), x + s.iloc[inds].center_offset.to_numpy())
            value = pd.Series(s.modulation.abs().to_numpy() * hit, index=s.index)
            for method in METHODS:
                t = targets.loc[targets.method.eq(method)].set_index("variant_key")
                p = pairs.loc[pairs.method.eq(method)]
                matched = t.controls.ge(3)
                observed = float((t.pip * value.reindex(t.index).fillna(0) * matched).sum())
                for cap in (8, 32, 128):
                    q = p.loc[p["rank"].lt(cap)].copy()
                    q["value"] = q.control.map(value)
                    assert q.value.notna().all()
                    expectation = q.groupby("target").value.mean().reindex(t.index).fillna(0)
                    total = float((t.pip * expectation * matched).sum())
                    convergence.append(dict(
                        trait=args.trait, method=method, cell=cell, layer=layer, motif_id=motif,
                        control_cap=cap, target_snvs=len(t), matched_ge3=int(matched.sum()),
                        targets_with_at_least_cap=int(t.controls.ge(cap).sum()),
                        controls_used=int(len(q)), observed_common_matched=observed, expected_matched=total,
                    ))
    convergence = pd.DataFrame(convergence)
    convergence.to_csv(args.out / "background_convergence.tsv", sep="\t", index=False)
    pivot_keys = ["trait", "method", "cell", "layer", "motif_id"]
    wide = convergence.pivot(index=pivot_keys, columns="control_cap", values="expected_matched")
    wide.columns = ["expected_" + str(x) for x in wide.columns]
    wide["absolute_change_32_to_128"] = (wide.expected_128-wide.expected_32).abs()
    wide["relative_change_32_to_128"] = wide.absolute_change_32_to_128 / wide.expected_128.replace(0, np.nan)
    wide["zero_expectation_128"] = wide.expected_128.eq(0)
    wide.reset_index().to_csv(args.out / "background_stability.tsv", sep="\t", index=False)
    summary = dict(trait=args.trait, status="background_and_dominance_review_complete",
                   unchanged_shared_score_rows=shared, unchanged_target_method_rows=len(targets),
                   dominance_tests=len(dominance),
                   fragile_nonzero_tests=sum(r["fragile"] and r["nonzero_loci"] > 0 for r in dominance),
                   nonzero_tests=sum(r["nonzero_loci"] > 0 for r in dominance),
                   matching={m: {
                       "targets": int((targets.method == m).sum()),
                       "old_matched_ge3": int(previous.loc[previous.method.eq(m), "controls"].ge(3).sum()),
                       "new_matched_ge3": int(targets.loc[targets.method.eq(m), "controls"].ge(3).sum()),
                       "median_controls": float(targets.loc[targets.method.eq(m), "controls"].median())}
                       for m in METHODS})
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root", "pilot", "source", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--trait", required=True)
    main(parser.parse_args())
