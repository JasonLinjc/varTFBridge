import os,sys,hashlib,json,csv,logging
from pathlib import Path
import numpy as np
import pandas as pd
script=Path('../rsparsepro_psd_pilot_20261112/software/RSparsePro_LD/src')
assert hashlib.sha256((script/'rsparsepro_ld.py').read_bytes()).hexdigest()=='6480474383858f1033f788cac2e82adf288d4261456bf14df1fd5e30389e5ea8'
sys.path.insert(0,str(script.resolve()))
import rsparsepro_ld as rp
j=sys.argv[1]
i,task,v,t=Path('code/rsp_tasks.tsv').read_text().splitlines()[int(j)].split()
assert i==j
a=next(r for r in csv.DictReader(open('code/panel.tsv'),delimiter='\t') if r['task']==task and r['rsid']==t)
d=Path(a['source'])
p=Path('../k562_210_rsparsepro_20261125/results')/a['locus']
info=json.loads((p/'inputs.json').read_text())
history=json.loads((p/'adaptive_history.json').read_text())
vare=float(v)
if vare==0:assert history[-1]['K']==1 and history[-1]['vare']==0
else:assert not (p/('fixed_'+v+'_history.json')).exists()
dest=Path('out')/('control.'+j)
dest.mkdir()
logging.basicConfig(filename=str(dest/'fit.log'),level=logging.INFO)
n=int(a['n'])
df=pd.read_csv(d/'summary.tsv',sep='\t')
ids=df.rsid.tolist()
z=df.z.to_numpy()
assert ids==(d/'ld.snplist').read_text().split() and len(set(ids))==n
assert hashlib.sha256((d/'summary.tsv').read_bytes()).hexdigest()==info['summary_sha256']
assert np.isfinite(z).all() and np.allclose(z,df.beta/df.se)
R=np.empty((n,n))
h=hashlib.sha256()
with (d/'ld.ld').open('rb') as f:
    for i,line in enumerate(f):
        h.update(line)
        row=np.fromstring(line,sep=' ')
        assert len(row)==n and np.isfinite(row).all()
        R[i]=row
assert i+1==n and h.hexdigest()==info['ld_sha256']
print('inputs checked',n,flush=True)
model=rp.RSparsePro(n,10,R,vare)
conv=model.train(z,R,100,1e-5,100000)
eff,weights,_=model.get_effect(.95)
scores=model.get_PIP()
assert np.isfinite(scores).all() and min(scores)>=0 and max(scores)<=1
groups={k+1:{ids[u]:float(w) for u,w in zip(ix,weights[k])} for k,ix in eff.items()}
pd.DataFrame(dict(rsid=ids,score=scores)).to_csv(dest/'scores.tsv.gz',sep='\t',index=False)
(dest/'sets.json').write_text(json.dumps({str(k):g for k,g in groups.items()}))
hit=[g for g in groups.values() if t in g]
assert len(hit)<=1
g=hit[0] if hit else {}
out=dict(task=task,rsid=t,trait=a['locus'].split('clump')[0],locus_id=a['locus'],variant_key=a['variant_key'],K=10,vare=vare,converged=bool(conv),raw_member=bool(hit),score=float(scores[ids.index(t)]),group_size=len(g) if hit else None,lead=[x for x in g if g[x]==max(g.values())],n_groups=len(groups),ld_sha256=h.hexdigest(),first_adaptive_converged=history[0]['converged'])
print(out,flush=True)
with Path('small/rsp.'+j+'.json').open('x') as f:json.dump(out,f)
