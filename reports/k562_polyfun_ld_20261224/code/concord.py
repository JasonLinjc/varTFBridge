from common import *
from scipy.linalg import cho_factor,cho_solve
M=json.load(open(f'small/{i}.matrices.json'));st=next(r for r in M['branches'] if r['scope']=='region')
src=Path(f'work/{i}.region');nr=st['n'];a=st['target_index']-1
def load(ref):
    X=np.empty((nr,nr));h=hashlib.sha256()
    with (src/ref/'ld.ld').open('rb') as f:
        for j,l in enumerate(f):h.update(l);X[j]=np.fromstring(l,sep=' ')
    assert j+1==nr and h.hexdigest()==st[ref+'_ld'];return X
R=load('uk');P=load('pf')
rowr=np.array([np.corrcoef(R[u],P[u])[0,1] for u in range(nr)])
sel=np.where(rowr>=.9)[0];assert a in sel
J=np.load(f'work/{i}.row.npz')['J']
base=Path(f'work/{i}.concord')
for r in('uk','pf'):(base/r).mkdir(parents=True)
for name in('input.z','summary.tsv'):
    raw=(src/name).read_bytes().splitlines(keepends=True)
    with (base/name).open('xb') as f:f.write(raw[0]);f.writelines(raw[j+1] for j in sel)
np.savetxt(f'work/{i}.rowr.tsv',np.c_[J,rowr],fmt=['%d','%.6f'],delimiter='\t')
r=dict(scope='concord',n=len(sel),n_removed=int(nr-len(sel)),target_index=int(np.where(sel==a)[0][0])+1,N=N,z=sha(base/'input.z'),summary=sha(base/'summary.tsv'))
zz=np.array([float(g[j]['z']) for j in J[sel]]);zz*=np.sqrt((N-1)/(zz**2+N-2));qc=[]
for ref,X in(('uk',R),('pf',P)):
    X=X[np.ix_(sel,sel)]
    with (base/ref/'ld.ld').open('x') as f:
        for u in range(0,len(sel),256):np.savetxt(f,X[u:u+256],fmt='%.12g')
    r[ref+'_ld']=sha(base/ref/'ld.ld')
    (base/ref/'hashes').write_text(r[ref+'_ld']+'  ld.ld\n'+r['z']+'  ../input.z\n'+r['summary']+'  ../summary.tsv\n')
    k=r['target_index']-1;o=dict(scope='concord',ref=ref,n=len(sel),highLD=int((X[k]**2>=.8).sum()-1))
    for q in(.01,.05,.1):
        C=X*(1-q);C[np.diag_indices(len(sel))]+=q;e=np.zeros(len(sel));e[k]=1
        try:c=cho_solve(cho_factor(C,lower=True),e);o[f'residual_s{q}']=float(c@zz/math.sqrt(c[k]))
        except np.linalg.LinAlgError:o[f'residual_s{q}']=None
    qc.append(o)
r['qc']=qc;print(r);save('concord',r)
