"""Check and load the archived ordered input. Run the frozen model or full-region RSS diagnostic."""
import hashlib
import importlib.util
import json
import logging
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar

src, prior, out = map(Path, sys.argv[1:4])
stage = sys.argv[4]
s = pd.read_csv(src / "summary.tsv", sep="\t")
ids = s.rsid.tolist()
assert len(ids) == len(set(ids)) == 20856 and (src / "ld.snplist").read_text().split() == ids
z = s.z.to_numpy()
assert np.allclose(z, s.beta/s.se) and np.isfinite(z).all() and (s.n > 1).all()
for fn in ["finemap/input.z", "susie/pip.tsv"]:
    frame = pd.read_csv(src / fn, sep=r"\s+")
    for col in ["rsid","position","allele1","allele2"]:
        assert frame[col].equals(s[col])
    assert np.allclose(frame.beta,s.beta,rtol=1e-4,atol=1e-9)
    assert np.allclose(frame.se,s.se,rtol=1e-4,atol=1e-9)
R = np.empty((len(s),len(s)))
sha = hashlib.sha256()
with (src / "ld.ld").open("rb") as handle:
    for i,line in enumerate(handle):
        a = np.fromstring(line, sep=" ")
        assert len(a)==len(ids) and np.isfinite(a).all() and abs(a[i]-1)<1e-6
        R[i] = a
        sha.update(line)
assert i+1 == len(s)
sym = max(float(np.max(np.abs(R[i:i+100] - R[:,i:i+100].T))) for i in range(0,len(s),100))
assert sym < 1e-7
meta = dict(n=len(s), source=str(src), ordered_ids_sha256=hashlib.sha256((src/"ld.snplist").read_bytes()).hexdigest(),
            matrix_sha256=sha.hexdigest(),max_asymmetry=sym)
(out/(stage+"_inputs.json")).write_text(json.dumps(meta,indent=2))
if stage == "rss":
    d,V = eigh(R,driver="evd",check_finite=False)
    n = float(pd.read_csv(src/"susie/diagnostics.tsv",sep="\t").set_index("metric").at["gwas_n","value"])
    assert n == round(float(s.n.median()))
    w = (V.T @ (z*np.sqrt((n-1)/(z*z+n-2))))**2
    ev = np.where(d<1e-8,0,d)
    def nll(x):
        den=(1-x)*ev+x
        return .5*np.sum(np.log(den)+w/den)
    fit=minimize_scalar(nll,bounds=(1e-12,1),method="bounded",options={"xatol":1e-12})
    assert fit.success
    meta.update(null_mle_s=float(fit.x),min_eigenvalue=float(d[0]),negative_below_minus_1e_neg8=int((d< -1e-8).sum()),sample_n=n)
    (out/"rss.json").write_text(json.dumps(meta,indent=2))
else:
    code=prior/"software/RSparsePro_LD/src/rsparsepro_ld.py"
    spec=importlib.util.spec_from_file_location("rsparse",code)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    logging.basicConfig(filename=str(out/"fit.log"),level=logging.INFO,format="%(asctime)s %(message)s")
    if stage == "fit":
        eff,gamma,mu,pip,zfit=mod.adaptive_train(z,R,10,100,1e-5,100000,.95,.7,.2,1.5,100,.001)
    else:
        vare=float(stage.removeprefix("fixed_"))
        model=mod.RSparsePro(len(s),10,R,vare)
        converged=model.train(z,R,100,1e-5,100000)
        eff,gamma,mu=model.get_effect(.95)
        pip,zfit=model.get_PIP(),model.get_ztilde()
        meta.update(vare=vare,converged=converged,within_min=float(mod.get_eff_minld(eff,R)),between_max=float(mod.get_eff_maxld(eff,R)))
        (out/"fixed_qc.json").write_text(json.dumps(meta,indent=2))
    res=s[["rsid","position","allele1","allele2","z"]].copy()
    assert np.isfinite(pip).all() and np.isfinite(zfit).all()
    res["rsparse_pip"]=pip
    res["zfit"]=zfit
    res["group"]=0
    res["group_prob"]=np.nan
    for k,ix in eff.items():
        res.loc[ix,"group"]=k+1
        res.loc[ix,"group_prob"]=gamma[k]
    res.to_csv(out/"rsparse.tsv.gz",sep="\t",index=False)
    fmask=res.position.between(43774610,43774641)
    print(res.loc[fmask].to_string(index=False))
    for k in res.loc[fmask,"group"].unique():
        if k: print(res.loc[res.group==k].sort_values("group_prob",ascending=False).head(12).to_string(index=False))
