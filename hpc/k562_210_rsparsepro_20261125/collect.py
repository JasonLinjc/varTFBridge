"""Collect all scheduled loci, with a row for every frozen candidate even on failure."""
import csv
import json
from pathlib import Path

import pandas as pd

root=Path.cwd()
targets=pd.read_csv("targets.tsv",sep="\t",keep_default_na=False)
regions=pd.read_csv("regions.tsv",sep="\t",keep_default_na=False)
rows=[]
states=[]
for i,r in regions.iterrows():
    folder=root/"results"/r.locus
    done=folder/"complete.json"
    state=dict(task=i,locus=r.locus,reuse=r.reuse,n=r.n,complete=done.exists())
    for b in ("adaptive","fixed_0.001","fixed_0.01"):
        p=folder/(b+"_target.tsv")
        if p.exists():
            tab=pd.read_csv(p,sep="\t")
            want=targets.loc[targets.locus_id==r.locus,"variant_key"]
            assert set(tab.variant_key)==set(want) and len(tab)==len(want)
            rows.append(tab)
            state[b]=True
        else:
            state[b]=False
    if done.exists():
        d=json.loads(done.read_text())
        assert state["adaptive"] and all(state[b]==d["fixed"] for b in ("fixed_0.001","fixed_0.01"))
    states.append(state)
out=root/"collection"
out.mkdir(exist_ok=True)
frame=pd.concat(rows,ignore_index=True) if rows else pd.DataFrame(columns=["variant_key","trait","locus_id","branch"])
keys=["variant_key","trait","locus_id"]
assert not frame.duplicated(keys+["branch"]).any()
adaptive=frame[frame.branch=="adaptive"].drop(columns="rsid",errors="ignore")
overlay=targets.merge(adaptive,on=keys,how="left",validate="one_to_one",suffixes=("","_result"))
assert len(overlay)==210
status=pd.DataFrame(states)
overlay["region_complete"]=overlay.locus_id.map(status.set_index("locus").complete)
overlay.to_csv(out/"all210_adaptive_overlay.tsv",sep="\t",index=False,na_rep="NA")
frame.to_csv(out/"all_branches.tsv",sep="\t",index=False,na_rep="NA")
status.to_csv(out/"regions.tsv",sep="\t",index=False)
stats=dict(regions_expected=len(regions),regions_complete=int(status.complete.sum()),
           adaptive_regions_collected=int(status.adaptive.sum()),adaptive_candidate_rows=len(adaptive),
           fixed_regions_collected=int((status["fixed_0.001"] & status["fixed_0.01"]).sum()))
(out/"summary.json").write_text(json.dumps(stats,indent=2))
print(stats)
