"""Collect target-signal summaries after all three full-region jobs have exited."""
import json
from pathlib import Path

import pandas as pd

root = Path.cwd()
export = root / "collection"
export.mkdir(exist_ok=True)
base = pd.read_csv(root / "baseline.tsv", sep="\t")
members = pd.read_csv(root / "baseline_members.tsv", sep="\t")
columns = base.columns.tolist()
ranked_members = []
comparisons = []
metadata = {}
for case in pd.read_csv(root / "cases.tsv", sep="\t").itertuples():
    region = root / case.trait
    meta = json.loads((region / "inputs.json").read_text(), parse_constant=lambda _: None)
    assert meta["ld_sha256"] == case.sha256
    rss = json.loads((region / "rss.json").read_text())
    meta.update(rss=rss, footprint_id=case.fp_id, adaptive_history=json.loads(
        (region / "adaptive_fit_history.json").read_text()))
    metadata[case.trait] = meta
    frame = pd.read_csv(region / "comparison.tsv", sep="\t")
    assert set(frame.branch) == {"adaptive", "fixed_0.001", "fixed_0.01"} and len(frame) == 3
    for row in frame.to_dict("records"):
        branch = row["branch"]
        row.update(method="RSparsePro", setting=branch, model_probability=None)
        cs = pd.read_csv(region / (branch + "_sets.tsv"), sep="\t")
        refs = set(members.loc[members.trait == case.trait, "rsid"])
        for group, cluster in cs.groupby("group"):
            if refs.intersection(cluster.rsid) or cluster.in_fp.any():
                cluster = cluster.copy()
                cluster["target"] = case.rsid
                cluster["trait"] = case.trait
                cluster["method"] = "RSparsePro"
                cluster["setting"] = branch + "/group" + str(group)
                ranked_members.append(cluster)
        comparisons.append(row)
result = pd.concat([base, pd.DataFrame(comparisons)], ignore_index=True)
result[columns + [c for c in result if c not in columns]].to_csv(
    export / "target_comparison.tsv", sep="\t", index=False, na_rep="NA")
pd.concat([members] + ranked_members, ignore_index=True).to_csv(
    export / "signal_members.tsv", sep="\t", index=False, na_rep="NA")
(export / "input_fit_diagnostics.json").write_text(json.dumps(metadata, indent=2, allow_nan=False) + "\n")
