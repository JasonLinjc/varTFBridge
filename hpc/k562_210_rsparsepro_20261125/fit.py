"""Run a complete regional model or read the matching archived model."""
import hashlib
import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from compare import baselines, evaluate

root = Path.cwd()
base = root.parent
software = base/"rsparsepro_psd_pilot_20261112/software/RSparsePro_LD/src"
digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
assert digest(software/"rsparsepro_ld.py") == "6480474383858f1033f788cac2e82adf288d4261456bf14df1fd5e30389e5ea8"
sys.path.insert(0,str(software))
import rsparsepro_ld as rp

idx = int(sys.argv[1])
region = pd.read_csv(root/"regions.tsv", sep="\t", keep_default_na=False).iloc[idx]
src = Path(region.source)
out = root/"results"/region.locus
out.mkdir(parents=True, exist_ok=True)
if (out/"complete.json").exists():
    sys.exit(0)
logging.basicConfig(filename=str(out/"fit.log"),level=logging.INFO,format="%(asctime)s %(message)s")
targets = pd.read_csv(root/"targets.tsv",sep="\t",keep_default_na=False)
targets = list(targets[targets.locus_id==region.locus].itertuples())
s = pd.read_csv(src/"summary.tsv",sep="\t")
ids = s.rsid.tolist()
assert len(ids)==int(region.n) and len(set(ids))==len(ids) and ids==(src/"ld.snplist").read_text().split()
z = s.z.to_numpy()
assert np.isfinite(z).all() and np.allclose(z,s.beta/s.se)
for p in [src/"finemap/input.z",src/"susie/pip.tsv"]:
    if not p.exists() and p.parent.name=="susie":
        continue
    t = pd.read_csv(p,sep=r"\s+")
    for col in ["rsid","position","allele1","allele2"]:
        assert s[col].equals(t[col]), (p,col)
    for col in ["beta","se"]:
        assert np.allclose(s[col],t[col],rtol=1e-4,atol=1e-9)
index = s.set_index("rsid")
for x in targets:
    chrom,position,alleles = x.variant_key.split(":")
    row = index.loc[x.rsid]
    assert str(row.chromosome)==chrom and row.position==int(position)
    assert {row.allele1,row.allele2}==set(alleles.split(">")), x.variant_key
refs = {x.rsid:baselines(src,x.rsid,x.susie_status) for x in targets}
for x in targets:
    assert abs(refs[x.rsid][0]["score"]-float(x.finemap_pip))<0.00001
history = []
native_train = rp.RSparsePro.train
def tracked(model,*args):
    converged = native_train(model,*args)
    history.append(dict(K=model.k,vare=model.vare,converged=bool(converged)))
    return converged
rp.RSparsePro.train = tracked

n = len(ids)
R = None if region.reuse else np.empty((n,n))
sha = hashlib.sha256()
with (src/"ld.ld").open("rb") as handle:
    for i,line in enumerate(handle):
        sha.update(line)
        if R is not None:
            values = np.fromstring(line,sep=" ")
            assert len(values)==n and np.isfinite(values).all() and abs(values[i]-1)<1e-6
            R[i]=values
assert i+1==n
matrix_hash = sha.hexdigest()
if R is not None:
    assert all(np.max(abs(R[j:j+96]-R[:,j:j+96].T))<1e-7 for j in range(0,n,96))
ids_hash=digest(src/"ld.snplist")
(root/"results"/region.locus/"inputs.json").write_text(json.dumps(dict(ld_sha256=matrix_hash,
    ids_sha256=ids_hash, summary_sha256=digest(src/"summary.tsv"),n=n,source=str(src),reuse=region.reuse),indent=2))

def branch(label, vare):
    history.clear()
    if region.reuse.startswith("three/"):
        prior = base/"k562_three_rsparsepro_20261125"/region.trait
        meta = json.loads((prior/"inputs.json").read_text())
        assert meta["ld_sha256"]==matrix_hash and meta["ids_sha256"]==ids_hash and Path(meta["source"]).resolve()==src.resolve()
        score = pd.read_csv(prior/(label+"_scores.tsv.gz"),sep="\t").set_index("rsid").score
        sets = pd.read_csv(prior/(label+"_sets.tsv"),sep="\t")
        history.extend(json.loads((prior/(label+"_fit_history.json")).read_text()))
    elif region.reuse=="irf":
        prior = base/"rs563995_irf_rsparsepro_20261125"
        meta = json.loads((prior/"fit_inputs.json").read_text())
        assert meta["matrix_sha256"]==matrix_hash and meta["ordered_ids_sha256"]==ids_hash and Path(meta["source"]).resolve()==src.resolve()
        folder = prior if vare is None else prior/label
        data = pd.read_csv(folder/"rsparse.tsv.gz",sep="\t")
        assert np.allclose(data.z,z)
        score = data.set_index("rsid").rsparse_pip
        sets = data.loc[data.group>0,["group","rsid","group_prob"]].rename(columns={"group_prob":"weight"})
        if vare is None:
            log=(prior/"fit.log").read_text().strip().splitlines()
            assert log[-1].endswith("vare = 0") and any("algorithm has converged." in line for line in log[-8:])
            history.append(dict(K=10,vare=0,converged=True))
        else:
            qc=json.loads((folder/"fixed_qc.json").read_text())
            history.append(dict(K=10,vare=qc["vare"],converged=qc["converged"]))
    else:
        if vare is None:
            eff,weights,_,pip,zfit=rp.adaptive_train(z,R,10,100,1e-5,100000,.95,.7,.2,1.5,100,.001)
            assert np.isfinite(zfit).all()
        else:
            model=rp.RSparsePro(n,10,R,vare)
            model.train(z,R,100,1e-5,100000)
            eff,weights,_=model.get_effect(.95)
            pip=model.get_PIP()
        sets=pd.DataFrame([(g+1,ids[j],float(w)) for g,ix in eff.items() for j,w in zip(ix,weights[g])],
                          columns=["group","rsid","weight"])
        score=pd.Series(pip,index=pd.Index(ids,name="rsid"),name="score")
        score.to_csv(out/(label+"_scores.tsv.gz"),sep="\t")
        sets.to_csv(out/(label+"_sets.tsv"),sep="\t",index=False)
    assert score.index.tolist()==ids and np.isfinite(score).all() and score.between(0,1).all()
    (out/(label+"_history.json")).write_text(json.dumps(history))
    rows=[evaluate(x,score,sets,history,refs[x.rsid],index.position) for x in targets]
    for row in rows:
        row["branch"]=label
        row["source_mode"]=region.reuse or "new_fit"
    pd.DataFrame(rows).to_csv(out/(label+"_target.tsv"),sep="\t",index=False)
    return rows

adaptive=branch("adaptive",None)
trigger=bool(region.reuse) or any(row["fixed_trigger"] for row in adaptive)
if trigger:
    for vare in [.001,.01]:
        branch("fixed_"+str(vare),vare)
tmp=out/"complete.tmp"
tmp.write_text(json.dumps(dict(n=n,targets=len(targets),fixed=trigger,reuse=region.reuse)))
tmp.replace(out/"complete.json")
