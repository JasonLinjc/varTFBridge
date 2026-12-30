from common import *
import gzip
from bisect import bisect_right
from scipy.linalg import cho_factor,cho_solve
block={'6':'chr14_73000001_76000001','13':'chr19_1_3000001'}[i]
start=int(block.split('_')[1]);end=int(block.split('_')[2])
m0=dict(m)
pg=ids.index(t);bp=int(g[pg]['position']);chrom=g[pg]['chromosome'].replace('chr','')
# chain blocks for this chromosome, best score first
blocks=[];keep=False
with gzip.open('/__vartfbridge__/shared/liftover/hg38ToHg19.over.chain.gz','rt') as f:
    for line in f:
        w=line.split()
        if not w:continue
        if w[0]=='chain':
            keep=w[2]=='chr'+chrom
            if keep:
                assert w[4]=='+'
                score=int(w[1]);T=int(w[5]);Q=int(w[10]);qc=w[7];qs=w[9]
        elif keep:
            s=int(w[0]);blocks.append((T,T+s,Q,qc,qs,score))
            if len(w)==3:T+=s+int(w[1]);Q+=s+int(w[2])
blocks=[b for b in blocks if b[1]>int(g[0]['position'])-10 and b[0]<int(g[-1]['position'])+10]
def lift(p):
    hits=[b for b in blocks if b[0]<=p-1<b[1]]
    if not hits:return None,'unlifted'
    h=max(hits,key=lambda b:b[5])
    if h[3]!='chr'+chrom:return None,'other_chrom'
    if h[4]!='+':return None,'minus_strand'
    return h[2]+p-1-h[0]+1,'ok'
pfv=[l.rstrip('\n').split('\t') for l in gzip.open(f'source/{block}.gz','rt')]
assert pfv[0]==['rsid','chromosome','position','allele1','allele2'];pfv=pfv[1:]
key={}
for j,r in enumerate(pfv):key.setdefault((int(r[2]),frozenset(r[3:5])),[]).append(j)
led=[];J=[];K=[];S=[]
for j,r in enumerate(g):
    q,st=lift(int(r['position']));k=None
    if st=='ok':
        c=key.get((q,frozenset((r['allele1'],r['allele2']))),[])
        if not start<=q<=end:st='outside_block'
        elif not c:st='no_exact_match'
        elif len(c)>1:st='ambiguous'
        elif mac[r['rsid']]<10:st='uk_mac_lt10'
        else:
            k=c[0];J.append(j);K.append(k)
            S.append(1. if pfv[k][3]==r['allele1'] else -1.)
    led.append((j,r['rsid'],r['position'],q,r['allele1'],r['allele2'],mac[r['rsid']],st,'' if k is None else pfv[k][0]))
with open(f'work/{i}.ledger.tsv','x') as f:
    print('index','rsid','hg38','hg19','a1','a2','ukMAC','status','polyfun_id',sep='\t',file=f)
    for r in led:print(*r,sep='\t',file=f)
from collections import Counter
counts=Counter(r[7] for r in led);print(counts,flush=True)
J=np.array(J);K=np.array(K);S=np.array(S)
assert pg in J and len(set(K))==len(K)
nr=len(J);a=J.tolist().index(pg)
npz=np.load(f'source/{block}.npz',allow_pickle=False)
nv=len(pfv);assert tuple(npz['shape'])==(nv,nv)
inv=np.full(nv,-1);inv[K]=np.arange(nr)
ro=inv[npz['row']];co=inv[npz['col']];m=(ro>=0)&(co>=0)
ro=ro[m];co=co[m];v=npz['data'][m].astype(float);del m
P=np.zeros((nr,nr));P[ro,co]=v;del ro,co,v
P=P+P.T
dg=np.diag(P).copy();assert abs(dg-1).max()<1e-3
P*=S[:,None];P*=S[None,:]
P[np.diag_indices(nr)]=1.
assert np.isfinite(P).all() and abs(P).max()<=1+1e-5
np.clip(P,-1,1,out=P)
near=np.array([abs(int(g[j]['position'])-bp)<=100000 for j in J])
scopes={'region':np.arange(nr),'local':np.where(near)[0]}
summary=(d/'summary.tsv').read_bytes().splitlines(keepends=True);assert len(summary)==n+1
for s,sel in scopes.items():
    for r in('uk','pf'):Path(f'work/{i}.{s}/{r}').mkdir(parents=True)
    for name,raw in[('input.z',z),('summary.tsv',summary)]:
        with open(f'work/{i}.{s}/{name}','xb') as f:
            f.write(raw[0]);f.writelines(raw[j+1] for j in J[sel])
# source 25K matrix, hash verified while streaming
R=np.empty((nr,nr));w={int(j):u for u,j in enumerate(J)};h=hashlib.sha256()
with (d/'ld.ld').open('rb') as f:
    for j,line in enumerate(f):
        h.update(line)
        if j in w:
            x=np.fromstring(line,sep=' ');assert len(x)==n and x[j]==1;R[w[j]]=x[J]
assert j+1==n and h.hexdigest()==m0['ld_sha256']
assert np.isfinite(R).all() and max(abs(R[u:u+256]-R.T[u:u+256]).max() for u in range(0,nr,256))<1e-8
data=np.load(old/'out'/(i+'.ld.npz'))
assert abs(R[a]-data['r'][data['target'].tolist().index(t),J]).max()<1e-9
hi=abs(R)>=.3;np.fill_diagonal(hi,False)
flip=int((hi&(np.sign(R)!=np.sign(P))).sum()//2)
rowr=np.array([np.corrcoef(R[u],P[u])[0,1] for u in range(nr)])
big=abs(R-P)
agree=dict(pairs_uk_ge03=int(hi.sum()//2),sign_discordant=flip,row_r_min=float(rowr.min()),row_r_median=float(np.median(rowr)),row_r_lt05=int((rowr<.5).sum()),row_r_neg=[g[J[u]]['rsid'] for u in np.where(rowr<0)[0]][:50],
    max_abs_diff=float(big.max()),pairs_diff_ge01=int((big>=.1).sum()//2),target_row_r=float(rowr[a]),target_max_diff=float(big[a].max()),target_max_diff_id=g[J[big[a].argmax()]]['rsid'],polyfun_diag_max_error=float(abs(dg-1).max()))
print(agree,flush=True)
np.savez(f'work/{i}.row.npz',J=J,pf=P[a],uk=R[a])
zall=np.array([float(g[j]['z']) for j in J]);zall*=np.sqrt((N-1)/(zall**2+N-2))
stats=[];qc=[]
for s,sel in scopes.items():
    base=Path(f'work/{i}.{s}')
    r=dict(scope=s,n=len(sel),target_index=int(np.where(sel==a)[0][0])+1,N=N,z=sha(base/'input.z'),summary=sha(base/'summary.tsv'))
    for ref,M in(('uk',R),('pf',P)):
        X=M[np.ix_(sel,sel)]
        with (base/ref/'ld.ld').open('x') as f:
            for u in range(0,len(sel),256):np.savetxt(f,X[u:u+256],fmt='%.12g')
        r[ref+'_ld']=sha(base/ref/'ld.ld')
        (base/ref/'hashes').write_text(r[ref+'_ld']+'  ld.ld\n'+r['z']+'  ../input.z\n'+r['summary']+'  ../summary.tsv\n')
        o=dict(scope=s,ref=ref,n=len(sel),highLD=int((X[r['target_index']-1]**2>=.8).sum()-1))
        ev=np.linalg.eigvalsh(X);o['min_eigen']=float(ev[0])
        for q in(.01,.05,.1):
            C=X*(1-q);C[np.diag_indices(len(sel))]+=q
            try:
                e=np.zeros(len(sel));e[r['target_index']-1]=1
                c=cho_solve(cho_factor(C,lower=True),e);o[f'residual_s{q}']=float(c@zall[sel]/math.sqrt(c[r['target_index']-1]))
            except np.linalg.LinAlgError:o[f'residual_s{q}']=None
        qc.append(o);print(o,flush=True)
    stats.append(r)
save('matrices',dict(source=m0['ld_sha256'],block=block,hg19_range=[int(led[J[0]][3]),int(led[J[-1]][3])],hg38_range=[int(g[J[0]]['position']),int(g[J[-1]]['position'])],counts=counts,n_original=n,agreement=agree,branches=stats,qc=qc))
