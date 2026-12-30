"""Fit three RSparsePro settings on the unchanged full matrix; export signal-level and input diagnostics."""
import hashlib
import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar

out = Path.cwd()
panel = pd.read_csv(out.parent/"cases.tsv", sep="\t").set_index("trait")
case = panel.loc[out.name]
src = Path(case.source)
software = out.parent.parent/"rsparsepro_psd_pilot_20261112/software/RSparsePro_LD/src"
sys.path.insert(0, str(software))
import rsparsepro_ld as rp

s = pd.read_csv(src/"summary.tsv",sep="\t")
ids = s.rsid
assert ids.is_unique and ids.tolist()==(src/"ld.snplist").read_text().split()
z = s.z.to_numpy()
assert np.isfinite(z).all() and np.allclose(z, s.beta/s.se)
target = ids.tolist().index(case.rsid)
fp = (s.position>case.fp_start0)&(s.position<=case.fp_end0)
assert fp[target]
for file in ("susie/pip.tsv","finemap/input.z"):
    t=pd.read_csv(src/file,sep=r"\s+")
    for col in ("rsid","position","allele1","allele2"):
        assert t[col].equals(s[col])
    for col in ("beta","se"):
        assert np.allclose(t[col],s[col],rtol=1e-4,atol=1e-9)
n=len(s)
R=np.empty((n,n))
sha=hashlib.sha256()
with (src/"ld.ld").open("rb") as f:
    for i,line in enumerate(f):
        a=np.fromstring(line,sep=" ")
        assert len(a)==n and np.isfinite(a).all() and abs(a[i]-1)<1e-6
        R[i]=a
        sha.update(line)
assert i+1==n and sha.hexdigest()==case.sha256
asym=max(np.max(abs(R[i:i+128]-R[:,i:i+128].T)) for i in range(0,n,128))
assert asym<1e-7
diag=pd.read_csv(src/"susie/diagnostics.tsv",sep="\t").set_index("metric").value.to_dict()
meta=dict(n=n,ld_sha256=sha.hexdigest(),ids_sha256=hashlib.sha256((src/"ld.snplist").read_bytes()).hexdigest(),
          source=str(src),original_qc=diag,software_sha256=hashlib.sha256((software/"rsparsepro_ld.py").read_bytes()).hexdigest(),
          fp_variants=ids[fp].tolist(),max_asymmetry=float(asym))
def save(name,obj): (out/name).write_text(json.dumps(obj,indent=2))
save("inputs.json",meta)
logging.basicConfig(filename=str(out/"fit.log"),level=logging.INFO,format="%(asctime)s %(message)s")
history=[]
native_train=rp.RSparsePro.train
def tracked(self,*args):
    status=native_train(self,*args)
    history.append(dict(vare=self.vare,K=self.k,converged=bool(status)))
    return status
rp.RSparsePro.train=tracked
rows=[]
for label,v in [("fixed_0.001",.001),("fixed_0.01",.01),("adaptive",None)]:
    history.clear()
    if v is None:
        eff,weights,mu,pip,zfit=rp.adaptive_train(z,R,10,100,1e-5,100000,.95,.7,.2,1.5,100,.001)
    else:
        model=rp.RSparsePro(n,10,R,v)
        model.train(z,R,100,1e-5,100000)
        eff,weights,mu=model.get_effect(.95)
        pip=model.get_PIP()
        del model
    save(label+"_fit_history.json",history)
    assert np.isfinite(pip).all()
    members=[]
    for group,ix in eff.items():
        for rank,(j,w) in enumerate(zip(ix,weights[group]),1):
            members.append(dict(group=group+1,rank=rank,rsid=ids[j],position=int(s.position[j]),
                                in_fp=bool(fp[j]),weight=float(w),r_to_target=float(R[target,j])))
    frame=pd.DataFrame(members,columns=["group","rank","rsid","position","in_fp","weight","r_to_target"])
    frame.to_csv(out/(label+"_sets.tsv"),sep="\t",index=False)
    pd.DataFrame({"rsid":ids,"score":pip}).to_csv(out/(label+"_scores.tsv.gz"),sep="\t",index=False)
    hit=frame[frame.rsid==case.rsid]
    row=dict(trait=out.name,target=case.rsid,branch=label,**history[-1],n=n,groups=len(eff),target_score=pip[target],
             regional_rank_min=int(1+np.sum(pip>pip[target])),in_CS=not hit.empty,
             min_within_ld=rp.get_eff_minld(eff,R),max_between_ld=rp.get_eff_maxld(eff,R))
    if not hit.empty:
        group=frame[frame.group==hit.iloc[0].group]
        row.update(group=int(hit.iloc[0].group),cs_size=len(group),lead=group.iloc[0].rsid,target_local_rank=int(hit.iloc[0]["rank"]),
                   fp_member_weight=group[group.in_fp].weight.sum(),target_weight=hit.iloc[0].weight)
    rows.append(row)
    pd.DataFrame(rows).to_csv(out/"comparison.tsv",sep="\t",index=False)
d,V=eigh(R,driver="evd",check_finite=False)
sample=float(diag["gwas_n"])
assert sample==round(float(s.n.median()))
w=(V.T@(z*np.sqrt((sample-1)/(z*z+sample-2))))**2
ev=np.where(d<1e-8,0,d)
def nll(x):
    den=(1-x)*ev+x
    return .5*np.sum(np.log(den)+w/den)
fit=minimize_scalar(nll,bounds=(1e-12,1),method="bounded",options={"xatol":1e-12})
assert fit.success
save("rss.json",dict(null_mle_s=float(fit.x),min_eigenvalue=float(d[0]),negative_below_tol=int((d< -1e-8).sum()),sample_n=sample))
