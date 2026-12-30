from common import *
from scipy.linalg import solve
inp=list(rows(Path('work')/(i+'.primary')/'summary.tsv'))
order=[r['rsid'] for r in inp]
anchor=order.index(t)
cn=g[0]['chromosome']
prefix='/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr'+cn+'_GEL'
nuk=24986
assert sum(1 for row in open(prefix+'.fam'))==nuk
ix={};wanted=set(order)
with open(prefix+'.bim') as f:
    for j,line in enumerate(f):
        c,k,_,bp,a1,a2=line.split()
        if k in wanted:
            x=inp[len(ix)]
            assert k==x['rsid'] and [c,bp,a1,a2]==[x[y] for y in fields[1:5]] and k not in ix
            ix[k]=j
assert list(ix)==order
width=(nuk+3)//4
table=np.array([2,3,1,0],dtype='u1')[(np.arange(256)[:,None]>>np.arange(0,8,2))&3]
bed=np.empty((nuk,len(order)),dtype=np.uint8,order='F')
with open(prefix+'.bed','rb') as f:
    assert f.read(3)==bytes([108,27,1])
    for j,k in enumerate(order):
        f.seek(3+width*ix[k]);bed[:,j]=table[np.frombuffer(f.read(width),dtype='u1')].reshape(-1)[:nuk]
bed=np.ascontiguousarray(bed)
v=np.load(f'work/verified.{i}.dose.npz')
lookup={ids[k]:j for j,k in enumerate(v['J'])}
kg=v['D'][[lookup[x] for x in order]].astype(float)
kg-=kg.mean(1,keepdims=True)
kg/=np.linalg.norm(kg,axis=1,keepdims=True)
Z=np.array([float(x['z']) for x in inp])
Z*=np.sqrt((N-1)/(Z**2+N-2))
def resid(X,y,k,s=.05):
    A=X.T@X
    A[np.diag_indices(len(A))]+=s/(1-s)
    beta=solve(A,X[k],assume_a='pos')
    w=-(X@beta)
    w[k]+=1
    return float(w@y/np.sqrt(s*w[k]))
full=resid(kg,Z,anchor)
ref=json.load(open(f'small/{i}.primary.kg.qc.json'))['residual_s0.05']
assert abs(full-ref)<1e-7
rng=np.random.default_rng(120261224+int(i))
draws=[]
for j in range(50):
    x=bed[rng.choice(nuk,489,replace=False),:].astype(float).T
    x[x==3]=np.nan
    x-=np.nanmean(x,axis=1,keepdims=True)
    x=np.nan_to_num(x)
    norms=np.linalg.norm(x,axis=1)
    use=norms>1e-10
    if not use[anchor]:
        draws.append(dict(draw=j+1,available=False));continue
    k=int(use[:anchor].sum())
    draws.append(dict(draw=j+1,available=True,kept=int(use.sum()),uk=resid(x[use]/norms[use,None],Z[use],k),kg=resid(kg[use],Z[use],k)))
    if j%10==0:print(draws[-1])
save('size',dict(kg_resid=full,verification=abs(full-ref),draws=draws))
