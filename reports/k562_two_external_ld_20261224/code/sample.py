from common import *
from itertools import combinations
prior=Path('../k562_5_finemapping_followup_20261224')
previous=json.loads((prior/'small'/f'{i}.fits.json').read_text())
interesting=[t]+[r['rsid'] for r in previous['members'] if r['rsid']!=t and (r['proxy80'] or r['SuSiE_same_target_CS'] or r['base_same_target_CS'])]
groups=[['rs8014409','rs45542836','rs112017048'],['rs10140036','rs7148979','rs75646425']] if i=='6' else [['rs112832462','rs57586121']]
want=interesting+sum(groups,[])
cn=g[0]['chromosome']
prefix='/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr'+cn+'_GEL'
nuk=24986
assert sum(1 for row in open(prefix+'.fam'))==nuk
ix={}
with open(prefix+'.bim') as f:
    for j,line in enumerate(f):
        c,k,_,bp,a1,a2=line.split()
        if k in want:
            x=g[ids.index(k)]
            assert [c,bp,a1,a2]==[x[y] for y in fields[1:5]] and k not in ix
            ix[k]=j
assert set(ix)==set(want)
width=(nuk+3)//4
table=np.array([2.,np.nan,1.,0.])[(np.arange(256)[:,None]>>np.arange(0,8,2))&3]
uk={}
with open(prefix+'.bed','rb') as f:
    assert f.read(3)==bytes([108,27,1])
    for k,j in ix.items():
        f.seek(3+width*j)
        uk[k]=table[np.frombuffer(f.read(width),dtype='u1')].reshape(-1)[:nuk]
        assert abs(np.nanmean(uk[k])/2-af[k])<1e-7
v=np.load('work/verified.'+i+'.dose.npz')
kg={ids[j]:r.astype(float) for j,r in zip(v['J'],v['D']) if ids[j] in want}
assert set(interesting)<=set(kg)
def center(X):
    X=np.nan_to_num(X-np.nanmean(X,axis=-1,keepdims=True))
    with np.errstate(invalid='ignore',divide='ignore'):return X/np.linalg.norm(X,axis=-1,keepdims=True)
def corr(X):
    z=center(X);return np.einsum('...ij,...j->...i',z,z[...,0,:])
X=np.stack([uk[x] for x in interesting])
Y=np.stack([kg[x] for x in interesting])
ru=corr(X);rk=corr(Y)
cached=np.load(old/'out'/(i+'.ld.npz'))
assert np.allclose(ru,cached['r'][0,[ids.index(k) for k in interesting]],atol=1e-8)
rng=np.random.default_rng(20261224+int(i))
allr=[]
for batch in range(50):
    subset=np.stack([rng.choice(nuk,489,replace=False) for _ in range(100)])
    allr.append(corr(X[:,subset].transpose(1,0,2)))
sim=np.vstack(allr)
stats=[]
for j,k in enumerate(interesting[1:],1):
    s=sim[:,j];s=s[np.isfinite(s)]
    ok=np.isfinite(X[0]+X[j])
    stats.append(dict(partner=k,r_uk=ru[j],r_kg=rk[j],uk_complete=int(ok.sum()),uk_different=int(sum(X[0,ok]!=X[j,ok])),kg_different=int(sum(Y[0]!=Y[j])),valid=len(s),
        lo=np.quantile(s,.025),median=np.median(s),hi=np.quantile(s,.975),perfect=int((abs(s)>=1-1e-10).sum()),fraction=float(np.mean(abs(s)>=1-1e-10))))
joint=[]
for group in groups:
    for name,data in [('uk',uk),('kg',kg)]:
        x=dict(panel=name,markers=group,absent=[k for k in group if k not in data])
        if not x['absent']:
            W=np.stack([data[k] for k in group])
            A=center(W);R=A@A.T
            w,V=np.linalg.eigh(R)
            Z=np.array([float(g[ids.index(k)]['z']) for k in group])
            x.update(min_eigen=w[0],max_abs_r=abs(R-np.eye(len(w))).max(),abs_z_projection=abs(float(V[:,0]@Z)))
            if len(w)==3:
                V=W[:,np.isfinite(W).all(0)]
                x.update(n_complete=V.shape[1],n_disagree=int(np.count_nonzero(V[0]-V[1]-V[2])))
        joint.append(x)
save('resample',dict(seed=20261224+int(i),stats=stats,joint=joint))
print(stats)
