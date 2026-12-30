#!/usr/bin/env python3
"""Collect model-size and two-candidate stability for the original monocyte window."""
from itertools import combinations
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sensitivity_core import parse_log, read_snps

TARGETS = ("rs150649461", "rs17131683")


def main(root, baseline):
    tasks = pd.read_csv(root / "cap_tasks.tsv", sep="\t")
    ids = (baseline / "ld.snplist").read_text().splitlines()
    options = [("baseline", 10, 0, baseline / "finemap")]
    options += [(f"k{r.cap}_rep{r.replicate}", r.cap, r.replicate,
                 root / "cap_runs" / f"k{r.cap}_rep{r.replicate}") for r in tasks.itertuples()]
    results, all_pips, target_sets = [], {}, {}
    for name, cap, rep, d in options:
        row = dict(run=name, cap=cap, replicate=rep)
        try:
            if name != "baseline" and not (d / "executed.success").is_file():
                raise ValueError("Missing completion marker")
            pips = read_snps(d / "output.snp", ids).prob.reindex(ids)
            m = parse_log(d / "output.log_sss")
            assert max(m["posterior_k"]) == cap
            cred = d / f"output.cred{m['map_k']}"
            cs = pd.read_csv(cred, sep=r"\s+", comment="#", dtype=str)
            sets = [set(cs[k].dropna()) for k in cs if re.fullmatch(r"cred\d+", k)]
            configs = pd.read_csv(d / "output.config", sep=r"\s+")
            row.update(status="collected", **{k:v for k,v in m.items() if k!="posterior_k"},
                       n_sets=len(sets), top_snp=pips.idxmax(), top_pip=pips.max(),
                       config_nonfinite_log10bf=int((~np.isfinite(pd.to_numeric(configs.log10bf,errors="coerce"))).sum()),
                       config_negative_h2=int((pd.to_numeric(configs.h2,errors="coerce")<0).sum()))
            for t in TARGETS:
                row[f"{t}_pip"] = pips.loc[t]
                groups = [s for s in sets if t in s]
                row[f"{t}_set_sizes"] = ",".join(str(len(s)) for s in groups)
                target_sets[name,t] = groups
            all_pips[name] = pips
        except (AssertionError, OSError, KeyError, ValueError) as exc:
            row.update(status="incomplete", detail=str(exc))
        results.append(row)
    pairs = []
    for left,right in combinations(all_pips,2):
        a,b=all_pips[left],all_pips[right]
        row=dict(left=left,right=right,pip_spearman=spearmanr(a,b).statistic,
                 max_abs_pip_change=(a-b).abs().max())
        for t in TARGETS:
            row[f"{t}_best_cs_jaccard"] = max((len(x&y)/len(x|y) for x in target_sets[left,t]
                                              for y in target_sets[right,t]),default=None)
        pairs.append(row)
    out = root / "cap_comparison"
    out.mkdir()
    pd.DataFrame(results).to_csv(out/"runs.tsv",sep="\t",index=False)
    pd.DataFrame(pairs).to_csv(out/"pairwise.tsv",sep="\t",index=False)
    print(len(all_pips), "collected including baseline", flush=True)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
