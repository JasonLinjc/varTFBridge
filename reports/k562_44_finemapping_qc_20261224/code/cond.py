import os, sys, csv, hashlib, json
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor,cho_solve
task=sys.argv[1]
p=[r for r in csv.DictReader(open('code/panel.tsv'),delimiter='\t') if r['task']==task]
a=p[0]
src=Path(a['source'])
inp=json.loads((Path('../k562_210_rsparsepro_20261125/results')/a['locus']/'inputs.json').read_text())
g=list(csv.DictReader(open(src/'summary.tsv'),delimiter='\t'))
ids=[r['rsid'] for r in g]
assert ids==(src/'ld.snplist').read_text().split()
z=np.array([float(r['z']) for r in g])
N=round(np.median([int(r['n']) for r in g]))
z=z*np.sqrt((N-1)/(z*z+N-2))
n=len(ids)
ix=[ids.index(x['rsid']) for x in p]
for x in ('rs563995','rs182898363'):
    if x in ids and ids.index(x) not in ix and ('rs649540' in [r['rsid'] for r in p] or 'rs187500777' in [r['rsid'] for r in p]):ix.append(ids.index(x))
R=np.empty((n,n))
h=hashlib.sha256()
with (src/'ld.ld').open('rb') as fh:
    for i,l in enumerate(fh):
        h.update(l)
        row=np.fromstring(l,sep=' ')
        assert len(row)==n
        R[i]=row
assert i+1==n and h.hexdigest()==inp['ld_sha256']
eye=np.zeros((n,len(ix)),order='F')
eye[ix,range(len(ix))]=1.
out={ids[i]:{} for i in ix}
for s in (0.01,0.05,0.10):
    M=R.T*(1-s)
    M[np.diag_indices(n)]+=s
    factor=cho_factor(M,lower=True,overwrite_a=True,check_finite=False)
    cols=cho_solve(factor,eye,check_finite=False)
    diag=cols[ix,range(len(ix))]
    residual=(cols.T@z)/np.sqrt(diag)
    assert np.isfinite(residual).all()
    for j,i in enumerate(ix):
        out[ids[i]]['resid_s'+str(s)]=float(residual[j])
    del M,factor
    print(s,residual,flush=True)
Path('small/'+task+'.cond.json').write_text(json.dumps(out))
