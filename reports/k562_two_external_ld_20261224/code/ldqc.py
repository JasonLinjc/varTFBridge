import sys,os,csv
from pathlib import Path
job=sys.argv[1]
row=list(csv.DictReader(open('code/ldqc.tsv'),delimiter='\t'))[int(job)]
assert row['job']==job
sys.argv[1]=row['task']
from common import *
from scipy.linalg import cho_factor,cho_solve
scope=row['scope'];ref=row['ref']
base=Path(f'work/{i}.{scope}')
stat=next(r for r in json.load(open(f'small/{i}.matrices.json'))['branches'] if r['scope']==scope)
inp=list(rows(base/'summary.tsv'))
idx={k:j for j,k in enumerate(ids)}
indexes=np.array([idx[r['rsid']] for r in inp])
assert (np.diff(indexes)>0).all() and all(g[j]==r for j,r in zip(indexes,inp))
nr=len(inp);anchor=stat['target_index']-1
assert nr==stat['n'] and inp[anchor]['rsid']==t
assert sha(base/'input.z')==stat['z'] and sha(base/'summary.tsv')==stat['summary']
assert (base/'input.z').read_bytes()==z[0]+b''.join(z[j+1] for j in indexes)
ld=base/ref/'ld.ld'
h=hashlib.sha256()
R=np.empty((nr,nr))
with ld.open('rb') as f:
    for j,line in enumerate(f):
        h.update(line)
        R[j]=np.fromstring(line,sep=' ')
assert j+1==nr and h.hexdigest()==stat[ref+'_ld']
diff=max(abs(R[j:j+256]-R.T[j:j+256]).max() for j in range(0,nr,256))
assert diff<1e-8 and np.all(np.diag(R)==1) and np.isfinite(R).all() and R.max()<=1+1e-10 and R.min()>=-1-1e-10
if ref=='uk':
    data=np.load(old/'out'/(i+'.ld.npz'))
    verify=data['r'][data['target'].tolist().index(t),indexes]
else:
    data=np.load(f'work/verified.{i}.dose.npz')
    w=np.searchsorted(data['J'],indexes)
    assert np.array_equal(data['J'][w],indexes)
    D=data['D'][w].astype(float)
    D-=D.mean(axis=1,keepdims=True)
    D/=np.linalg.norm(D,axis=1,keepdims=True)
    verify=D@D[anchor]
err=abs(R[anchor]-verify).max()
assert err<1e-9
zv=np.array([float(x['z']) for x in inp])
zv*=np.sqrt((N-1)/(zv*zv+N-2))
out=dict(scope=scope,ref=ref,n=nr,target_row_max_error=err,asymmetry=diff,highLD=int((R[anchor]**2>=.8).sum()-1),perfect=int((abs(R[anchor])>=1-1e-10).sum()-1),ld_sha=h.hexdigest(),z_sha=stat['z'])
for s in (.01,.05,.1):
    C=R.T*(1-s)
    C[np.diag_indices(nr)]+=s
    f=cho_factor(C,lower=True,overwrite_a=True,check_finite=False)
    vec=np.zeros(nr);vec[anchor]=1
    col=cho_solve(f,vec,check_finite=False)
    out['residual_s'+str(s)]=float(col@zv/math.sqrt(col[anchor]))
    del C,f
print(out)
save(scope+'.'+ref+'.qc',out)
