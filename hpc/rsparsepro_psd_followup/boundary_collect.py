#!/usr/bin/env python3
"""Compare original and extended monocyte windows at a common FINEMAP cap."""
from itertools import product
from pathlib import Path
import re
import sys

import pandas as pd
from scipy.stats import spearmanr
from sensitivity_core import parse_log, read_snps


def main(root):
    extension=root/"boundary_extension"
    loci={"original":root,"extended":extension}
    targets=("rs150649461","rs17131683")
    sets, pips, results = {}, {}, []
    for branch,p in loci.items():
        ids=((p/"ld.snplist").read_text().splitlines() if branch=="extended"
             else pd.read_csv(root/"input.z",sep=r"\s+").rsid.tolist())
        for i in range(1,4):
            d=p/"cap_runs"/f"k20_rep{i}"
            row=dict(branch=branch,replicate=i,variants=len(ids))
            try:
                if not (d/"executed.success").is_file():
                    raise ValueError("Missing completion marker")
                m=parse_log(d/"output.log_sss")
                v=read_snps(d/"output.snp",ids).prob
                cs=pd.read_csv(d/f"output.cred{m['map_k']}",sep=r"\s+",comment="#",dtype=str)
                groups=[set(cs[k].dropna()) for k in cs if re.fullmatch(r"cred\d+",k)]
                row.update(status="collected",map_k=m["map_k"],posterior_at_cap=m["posterior_at_cap"],
                           search_converged=m["search_converged"],credible_sets=len(groups))
                for t in targets:
                    row[f"{t}_pip"]=v.loc[t]
                    sets[branch,i,t]=[g for g in groups if t in g]
                    row[f"{t}_set_sizes"]=",".join(str(len(g)) for g in sets[branch,i,t])
                pips[branch,i]=v
            except (ValueError, OSError, AssertionError, KeyError) as exc:
                row.update(status="incomplete",detail=str(exc))
            results.append(row)
    pairs=[]
    for (a,i),(b,j) in product(pips,pips):
        if (a,b)!=("original","extended"):
            continue
        x,y=pips[a,i].align(pips[b,j],join="inner")
        row=dict(original_replicate=i,extended_replicate=j,n_shared=len(x),pip_spearman=spearmanr(x,y).statistic)
        for t in targets:
            row[f"{t}_best_cs_jaccard"]=max((len(g&h)/len(g|h) for g in sets[a,i,t] for h in sets[b,j,t]),default=None)
        pairs.append(row)
    pd.DataFrame(results).to_csv(extension/"run_summary.tsv",sep="\t",index=False)
    pd.DataFrame(pairs).to_csv(extension/"comparison.tsv",sep="\t",index=False)


if __name__=="__main__":
    main(Path(sys.argv[1]))
