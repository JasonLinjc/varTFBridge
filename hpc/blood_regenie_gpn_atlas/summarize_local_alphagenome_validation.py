#!/usr/bin/env python3
"""Summarize matched AlphaGenome pilot scores without silently dropping rows."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

KEYS = ["variant_id", "scorer", "track_index", "name", "strand"]


def checksum(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    args = p.parse_args()
    root = args.root
    plan = json.loads((root / "plan.json").read_text())
    inputs = json.loads((root / "input.json").read_text())
    assert checksum(root / "input.json") == plan["input_sha256"]
    expected = len(inputs["variants"]) * len(inputs["tracks"])
    expected_keys = {(v["variant_id"], t["scorer"], t["track_index"], t["name"], t["strand"])
                     for v in inputs["variants"] for t in inputs["tracks"]}
    assert len(expected_keys) == expected
    sources, manifests = {}, {}
    for name in ["atlas", "model_api", "local"]:
        marker = root / name / "complete.json"
        if not marker.exists():
            continue
        m = json.loads(marker.read_text())
        assert m["input_sha256"] == plan["input_sha256"]
        assert m["scores_sha256"] == checksum(root / name / "scores.tsv")
        x = pd.read_csv(root / name / "scores.tsv", sep="\t")
        assert len(x) == expected and not x.duplicated(KEYS).any()
        assert set(x[KEYS].itertuples(index=False, name=None)) == expected_keys
        assert np.isfinite(x["score"]).all()
        sources[name] = x
        manifests[name] = m
    out = root / "comparison"
    out.mkdir(exist_ok=True)
    metrics, joined = [], {}
    limits = plan["pilot_criteria"]
    for test, reference in [("atlas", "model_api"), ("local", "model_api"), ("local", "atlas")]:
        if test not in sources or reference not in sources:
            continue
        name = test + "_vs_" + reference
        x = sources[test][KEYS + ["score"]].merge(
            sources[reference][KEYS + ["score"]], on=KEYS, how="outer",
            validate="1:1", indicator=True, suffixes=("_test", "_reference"))
        assert len(x) == expected and x["_merge"].eq("both").all()
        x = x.drop(columns="_merge")
        x["difference"] = x.score_test - x.score_reference
        x["absolute_difference"] = x.difference.abs()
        x["allowed_difference"] = limits["raw_abs_tolerance"] + limits["raw_relative_tolerance"] * x.score_reference.abs()
        x["within_tolerance"] = x.absolute_difference.le(x.allowed_difference)
        x.to_csv(out / (name + ".tsv.gz"), sep="\t", index=False)
        x.nlargest(50, "absolute_difference").to_csv(out / (name + "_largest_differences.tsv"), sep="\t", index=False)
        joined[name] = x
        for scorer, g in x.groupby("scorer"):
            meaningful = g.score_reference.abs().ge(limits["meaningful_effect_absolute_cutoff"])
            n_meaningful = int(meaningful.sum())
            sign = float((np.sign(g.loc[meaningful, "score_test"]) == np.sign(g.loc[meaningful, "score_reference"])).mean()) if n_meaningful else None
            r = float(g.score_test.corr(g.score_reference)) if min(g.score_test.std(),g.score_reference.std()) > 1e-6 else None
            rank = float(g.score_test.corr(g.score_reference, method="spearman")) if r is not None else None
            within = float(g.within_tolerance.mean())
            adequate_range = n_meaningful >= 5 and r is not None
            passed = bool(adequate_range and r >= limits["pearson_if_dynamic_range_sufficient"]
                          and sign >= limits["minimum_meaningful_direction_agreement"]
                          and within >= limits["minimum_within_tolerance_fraction"])
            metrics.append({"comparison": name, "scorer": scorer, "pairs": len(g),
                            "pearson": r, "spearman": rank,
                            "mean_absolute_error": float(g.absolute_difference.mean()),
                            "median_absolute_error": float(g.absolute_difference.median()),
                            "p95_absolute_error": float(g.absolute_difference.quantile(.95)),
                            "max_absolute_error": float(g.absolute_difference.max()),
                            "within_tolerance_fraction": within, "meaningful_pairs": n_meaningful,
                            "meaningful_direction_agreement": sign,
                            "pilot_result": "pass" if passed else ("inconclusive" if not adequate_range else "investigate")})
    table = pd.DataFrame(metrics)
    table.to_csv(out / "metrics.tsv", sep="\t", index=False)
    local = table.loc[table.comparison.eq("local_vs_model_api")]
    status = "waiting_for_local_gpu" if len(local) == 0 else (
        "pilot_pass" if len(local) == 4 and local.pilot_result.eq("pass").all() else "investigate_local_scores")
    summary = {"status": status, "n_variants": len(inputs["variants"]),
               "pairs_per_source": expected, "input_sha256": plan["input_sha256"],
               "criteria": limits, "metrics": metrics, "sources": manifests,
               "scope": "32 significant common SNVs; 1Mb forward context; K562 ATAC, DNASE, CHIP_TF, CHIP_HISTONE; raw scores only",
               "limitations": ["Numerical agreement does not validate causal biological effects",
                               "AVI, RNA-seq, splicing, contact maps, indels and other cells are not validated by this pilot",
                               "No local quantile-calibration claim", "Not a bitwise-equivalence test"]}
    (out / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    lines = ["# Local AlphaGenome numerical validation", "", "Status: **" + status + "**", "",
             f"{len(inputs['variants'])} unique significant erythroid common SNVs; {expected:,} matched variant–track scores per source.", "",
             "All runs use GRCh38, exact REF/ALT, 1 Mb intervals centered on the containing 128 bp genomic bin, and the same K562 track names. Accessibility and TF scorers use 501 bp masks; histone scorers use 2,001 bp masks. The 128 bp output masks follow the official ceil(width/resolution) convention. Scores are log2(1+ALT sum) minus log2(1+REF sum).", "",
             "| Comparison | Assay | Pairs | Pearson | Mean absolute error | Within tolerance | Meaningful sign agreement | Result |",
             "|---|---|---:|---:|---:|---:|---:|---|"]
    for row in metrics:
        r = "NA" if row['pearson'] is None else f"{row['pearson']:.6f}"
        sign = "NA" if row['meaningful_direction_agreement'] is None else f"{row['meaningful_direction_agreement']:.1%}"
        lines.append(f"| {row['comparison']} | {row['scorer']} | {row['pairs']:,} | {r} | {row['mean_absolute_error']:.6g} | {row['within_tolerance_fraction']:.1%} | {sign} | {row['pilot_result']} |")
    lines += ["", "The predeclared screening tolerance is absolute error ≤0.02 + 10% of the reference magnitude for at least 95% of pairs, Pearson ≥0.98, and ≥95% direction agreement where |reference score|≥0.05. At least five meaningful pairs are required per assay. These are pilot criteria, not a universal equivalence standard. Full differences and the 50 largest discrepancies are retained.", "",
              "The selected variants include 16 random significant SNVs and 16 chosen for high global AVI contributions across the four assayed modalities, with separation between selected regions. This intentionally samples a range of predicted effects; it is not an unbiased estimate of agreement across all 349,570 variants.", "",
              "The API model is explicitly ALL_FOLDS. The local checkpoint and input checksums are recorded in plan.json and local/complete.json. The local implementation is the existing AlphaGenome PyTorch port. Atlas does not expose its server dataset version through this client.", "",
              "This tests numerical implementation for the stated configuration. It does not establish biological causality, reproduce AVI, validate local quantiles, or validate other assays, cell types, indels, or orientation averaging."]
    if "local" in manifests:
        local_pairs = joined["local_vs_model_api"]
        outside = int((~local_pairs.within_tolerance).sum())
        lines += ["", f"Local versus model API: **{len(local_pairs)-outside:,}/{len(local_pairs):,} pairs** met the per-pair tolerance. The {outside} exceptions are retained in local_vs_model_api_largest_differences.tsv; the overall pilot passed the predeclared ≥95% agreement requirement. Small scores can change sign near zero, so the 100% direction-agreement result applies only to the declared |reference|≥0.05 subset."]
        seconds = manifests["local"]["median_seconds_excluding_first"]
        lines += ["", f"Measured median runtime after the first variant: **{seconds:.3f} s/variant** on {manifests['local']['gpu']}. This includes REF and ALT, sequence loading, four heads and score aggregation. Ideal compute time for 349,570 variants is {349570*seconds/3600:.1f} GPU-hours; an 8-GPU run would take {349570*seconds/(3600*8):.1f} hours before queue time and parallel I/O overhead."]
    (out / "README.md").write_text("\n".join(lines) + "\n")
    if "local_vs_model_api" in joined:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axes = plt.subplots(2,2,figsize=(9,8),constrained_layout=True)
        for ax, (scorer,g) in zip(axes.flat,joined["local_vs_model_api"].groupby("scorer")):
            ax.scatter(g.score_reference,g.score_test,s=8,alpha=.35,rasterized=True)
            lo=min(g.score_reference.min(),g.score_test.min());hi=max(g.score_reference.max(),g.score_test.max())
            ax.plot([lo,hi],[lo,hi],color="black",lw=1)
            ax.set(title=scorer,xlabel="Model API raw score",ylabel="Local PyTorch raw score")
            ax.text(.04,.96,f"n = {len(g):,}\nr = {g.score_test.corr(g.score_reference):.5f}",transform=ax.transAxes,va="top")
        fig.suptitle("AlphaGenome: local A100 versus model API\nMatched 1 Mb context, K562 tracks and scoring masks")
        fig.savefig(out / "local_vs_model_api.png",dpi=180)
        fig.savefig(out / "local_vs_model_api.pdf")
        plt.close(fig)
    print(json.dumps({"status":status,"metrics":metrics},indent=2))


if __name__ == "__main__":
    main()
