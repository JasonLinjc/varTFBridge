"""Collect small QC tables and draw the matched K562 ChIP comparison."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from plot import draw_comparison

work = Path(sys.argv[1])
out = Path(sys.argv[2])
panel = json.loads((work / "panel.json").read_text())
strict = "--strict" in sys.argv[3:]
calipers = {"log_dnase": 0.5, "gc101": 0.08, "log_tss": 0.5}
if strict:
    calipers.update(log_dnase=0.08, log_dnase_r1=0.08, log_dnase_r2=0.08)
out.mkdir(exist_ok=True, parents=True)
summary, balance, input_counts = [], [], []
for tf, config in panel.items():
    source = work / "results" / tf
    summary.append(pd.read_csv(source / "summary.tsv", sep="\t"))
    balance.append(pd.read_csv(source / "balance.tsv", sep="\t"))
    counts = json.loads((source / "input_counts.json").read_text())
    input_counts.append({"tf": tf, "profile": config["profile"], **counts})
    for scope in ("union", "both_replicates"):
        pairs = pd.read_csv(source / f"pairs_{scope}.tsv.gz", sep="\t")
        subset = summary[-1][summary[-1].scope == scope]
        assert (subset.pairs == len(pairs)).all()
        assert pairs.fp_exposed.all() and not pairs.control_exposed.any()
        for side in ("fp", "control"):
            keys = [f"{side}_{field}" for field in ("chrom", "start", "end", "strand")]
            assert not pairs.duplicated(keys).any()
            if scope == "both_replicates":
                assert pairs[f"{side}_both_dnase"].all()
        for variable in ("chrom", "score", "promoter"):
            assert (pairs[f"fp_{variable}"] == pairs[f"control_{variable}"]).all()
        for variable, caliper in calipers.items():
            assert ((pairs[f"fp_{variable}"] - pairs[f"control_{variable}"]).abs() <= caliper + 1e-10).all()
summary = pd.concat(summary, ignore_index=True)
balance = pd.concat(balance, ignore_index=True)
input_counts = pd.DataFrame(input_counts).fillna(0)
qc = balance.assign(abs_smd=balance.smd_after.abs()).groupby(["tf", "scope"]).abs_smd.max().rename("max_abs_smd")
summary = summary.merge(qc, on=["tf", "scope"], validate="many_to_one")
summary["retention"] = summary.pairs / summary.eligible_fp
summary["fp_support_rate"] = summary.footprint_bound / summary.pairs
summary["control_support_rate"] = summary.control_bound / summary.pairs
summary["balance_le_0_1"] = summary.max_abs_smd <= 0.1
summary["retention_ge_0_8"] = summary.retention >= 0.8
assert len(summary) == 48
assert (input_counts.reference_mismatches == 0).all()
assert (summary.pairs > 0).all()
assert np.allclose(summary.fp_support_rate - summary.control_support_rate, summary.delta)
summary.to_csv(out / "chip_matched_summary.tsv", sep="\t", index=False, float_format="%.8g")
balance.to_csv(out / "covariate_balance.tsv", sep="\t", index=False, float_format="%.8g")
input_counts.to_csv(out / "input_counts.tsv", sep="\t", index=False)

draw_comparison(summary, panel, out, strict)
