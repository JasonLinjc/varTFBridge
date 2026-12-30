"""Align measurements by variant ID and define overlap by the archived footprint BED interval."""
from pathlib import Path
import json
import sys
import pandas as pd
import numpy as np

out, old = map(Path, sys.argv[1:])
src = Path(json.loads(next(out.glob("*_inputs.json")).read_text())["source"])
rs = pd.read_csv(out/"rsparse.tsv.gz",sep="\t").set_index("rsid")
cs = pd.read_csv(old/"cs_members.tsv",sep="\t").set_index("rsid")
su = pd.read_csv(src/"susie/pip.tsv",sep="\t").set_index("rsid")
fm = pd.read_csv(src/"finemap/output.snp",sep=r"\s+").sort_values("index").set_index("rsid")
assert all(rs.index.equals(x.index) for x in (su,fm))
ids=["rs563995","rs649540"]
inside = rs.position.between(43774610,43774641)
ranks=[]
for method,vals in (("RSparsePro",rs.rsparse_pip),("SuSiE",su.pip),("FINEMAP",fm.prob)):
    for key in ids:
        ranks.append(dict(method=method,rsid=key,pip=vals[key],regional_rank_min=int((vals>vals[key]).sum()+1),
                          tied_at_score=int((vals==vals[key]).sum())))
pd.DataFrame(ranks).to_csv(out/"target_ranks.tsv",sep="\t",index=False)
groups=[]
members=[]
def record(method,group,v):
    v=v.dropna().sort_values(ascending=False)
    if not len(v): return
    in_fp=inside.reindex(v.index)
    groups.append(dict(method=method,group=group,n=len(v),lead=v.index[0],lead_position=int(rs.at[v.index[0],"position"]),
                       fp_members=int(in_fp.sum()),reported_member_mass_in_fp=float(v[in_fp].sum()),
                       reported_member_mass=float(v.sum()),rs563995=v.get(ids[0],np.nan),rs649540=v.get(ids[1],np.nan),
                       overlaps_susie_L6=len(set(v.index)&set(ids)),overlaps_finemap_k7=len(set(v.index)&set(cs.FINEMAP_k7_set_prob.dropna().index))))
    if method!="RSparsePro" or in_fp.any():
        for snp,weight in v.items():
            members.append(dict(method=method,group=group,rsid=snp,position=int(rs.at[snp,"position"]),in_fp=bool(inside[snp]),weight=weight))
record("SuSiE","L6",pd.read_csv(old/"susie_alpha.tsv",sep="\t").set_index("rsid").L6_alpha)
for k in (7,8):record("FINEMAP",f"k{k}_cred7",cs[f"FINEMAP_k{k}_set_prob"])
for k,sub in rs[rs.group>0].groupby("group"):
    record("RSparsePro",int(k),sub.group_prob)
pd.DataFrame(groups).to_csv(out/"group_comparison.tsv",sep="\t",index=False)
pd.DataFrame(members).to_csv(out/"matched_members.tsv",sep="\t",index=False)
