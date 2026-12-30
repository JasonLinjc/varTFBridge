"""Run on the cluster. Return compact diagnostics and the union of CS members and proxies."""
import csv, gzip, hashlib, json, math, re, sys, itertools
from pathlib import Path
import numpy as np

def tab(p,sep='\t'):
    op=gzip.open if str(p).endswith('.gz') else open
    with op(p,'rt') as f:
        return list(csv.DictReader(f,delimiter=sep,skipinitialspace=True))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(2**20),b''):h.update(block)
    return h.hexdigest()
def numbers(rows,key):
    return np.array([float(r[key]) for r in rows])
def checkrows(rows):
    assert len(rows)==n
    assert all(tuple(r[k] for k in fields)==tuple(b[k] for k in fields) for r,b in zip(rows,g))
    for key in ('beta','se'):
        assert np.allclose(numbers(rows,key),numbers(g,key),rtol=1e-4,atol=1e-9)
def prob(rows,key):
    v=numbers(rows,key)
    assert (v>=0).all() and (v<=1).all()
    return dict(zip(ids,v.tolist()))
def cslist(groups,t):
    return sorted(set().union(*(set(row) for row in groups.values() if t in row)))
def describe(groups,t):
    hit=[k for k in groups if t in groups[k]]
    return dict(sets=hit, sizes=[len(groups[k]) for k in hit],
        lead=['/'.join(m for m,v in groups[k].items() if v==max(groups[k].values())) for k in hit],
        target_weight=[groups[k][t] for k in hit])
def finemap(dir_,label):
    rows=sorted(tab(dir_/'output.snp',' '),key=lambda v:int(v['index']))
    assert [int(r['index']) for r in rows]==list(range(1,n+1))
    checkrows(rows)
    post=prob(rows,'prob')
    log=(dir_/'output.log_sss').read_text()
    def field(patt):return re.search(patt,log).group(1)
    k=int(field(r'n-causal-snps +: (\d+)'))
    assert k==(15 if label=='higher' else 10)
    assert int(field(r'Number of GWAS samples +: (\d+)'))==N
    assert int(field(r'Number of SNPs +: (\d+)'))==n
    assert float(field(r'prob-cred-set +: (\S+)'))==.95
    pk={int(i):float(v) for i,v in re.findall(r'^\s*(\d+) -> (\S+)',log.split('Post-Pr(# of causal SNPs is k)')[-1],re.M)}
    assert abs(sum(pk.values())-1)<.01 and max(pk)==k
    master=(dir_/'master').read_text().splitlines()[1].split(';')
    assert Path(master[0]).resolve()==(d/'finemap/input.z').resolve() and Path(master[1]).resolve()==(d/'ld.ld').resolve()
    if label!='base':
        assert (dir_/'computed').exists()
        for l in (dir_/'inputs.sha256').read_text().splitlines():
            h,path=l.split()
            assert h==sha(Path(path))
    branch={}
    for path in sorted(dir_.glob('output.cred[0-9]*')):
        with path.open() as f:
            first=f.readline()
            p=float(first.split('=')[-1])
            m=int(path.name.split('cred')[1])
            assert abs(pk[m]-p)<.001
            logbf=f.readline()
            vals=f.readline().split()[1::2]
            data=csv.DictReader((l for l in f if not l.startswith('#')),delimiter=' ',skipinitialspace=True)
            groups={'cred'+str(j+1):{} for j in range(m)}
            for row in data:
                for j,key in enumerate(groups):
                    x=row[key]
                    if x!='NA':
                        assert x in post
                        groups[key][x]=float(row['prob'+str(j+1)])
            branch[m]=(p,groups,dict(zip(groups,vals)))
    best=max(branch,key=lambda m:branch[m][0])
    assert pk[best]>=max(pk.values())-.001
    for t in targets:
        for m,(q,groups,purity) in branch.items():
            desc=describe(groups,t)
            condsets.append(dict(task=task,rsid=t,locus_id=loc,run=label,k=m,k_posterior=q,modal=(m==best),
                **desc,min_abs_r=[purity[key] for key in desc['sets']]))
    warn=[line.strip() for line in log.splitlines() if re.search(r'warning|error|non.?converg|did not|failed',line,re.I)]
    if label!='base':
        j=2*int(task)+int(label=='higher')
        log2=next(Path('log').glob('search.*.'+str(j)+'.log'))
        warn+= [l[:240] for l in log2.read_text().splitlines() if re.search(r'warning|error|non.?converg|did not|failed',l,re.I)]
    res=dict(run=label,kmax=k,cap=pk[k],mode=best,posterior=branch[best][0],converged=bool(re.search(': converged after',log)),
       search=next(l.strip() for l in log.splitlines() if 'configurations evaluated' in l),warnings=warn,
       iterations_limit=field(r'n-iter +: (\d+)'),threads=field(r'n-threads +: (\d+)'),prior=field(r'prior-std +: (\S+)'),
       version=field(r'Welcome to FINEMAP (\S+)'),config_sha256=sha(dir_/'output.config'),snp_sha256=sha(dir_/'output.snp'),master=str(dir_/'master'))
    assert int(res['iterations_limit'])==100000 and float(res['prior'])==.05
    return post,branch[best][1],res

task=sys.argv[1]
panel=[r for r in tab('code/panel.tsv') if r['task']==task]
a=panel[0]
loc=a['locus']
d=Path(a['source'])
n=int(a['n'])
g=tab(d/'summary.tsv')
ids=[r['rsid'] for r in g]
index={x:i for i,x in enumerate(ids)}
assert ids==(d/'ld.snplist').read_text().split() and len(index)==len(ids)==n
fields=['rsid','chromosome','position','allele1','allele2']
checkrows(tab(d/'finemap/input.z',' '))
ldq=tab(d/'ld.variant_qc.tsv')
assert [x['rsid'] for x in ldq]==ids
Z=numbers(g,'z')
N=round(np.median(numbers(g,'n')))
assert np.allclose(Z,numbers(g,'beta')/numbers(g,'se'),atol=1e-10,rtol=1e-8)
assert np.isfinite(Z).all() and (numbers(g,'se')>0).all()
assert (numbers(g,'n')==numbers(g,'source_n')).all()
assert len({tuple(r[k] for k in fields[1:]) for r in g})==n
ld=json.loads(Path('small/'+task+'.ld.json').read_text())
assert ld['summary_sha256']==sha(d/'summary.tsv') and ld['ids_sha256']==sha(d/'ld.snplist')
data=np.load('out/'+task+'.ld.npz')
targets=data['target'].tolist()
assert targets==ld['targets']
ldlog=json.loads((d/'ld.log').read_text())
assert ldlog['n']==24986 and ldlog['variants']==n and 'A1' in ldlog['method']
ld['ld_method']=ldlog['method']
ld['input_z_sha256']=sha(d/'finemap/input.z')
ld['n_raw']=sum(1 for line in open(d/'summary.raw.tsv'))-1
ld['source_dir']=str(d)
ld['actual_af_gap_max']=float(max(abs(numbers(g,'effect_allele_frequency')-numbers(ldq,'ld_a1_frequency'))))
ld['max_missing_rate']=float(max(numbers(ldq,'missing_rate')))
ld['task']=task
su_dir=d/'susie'
su_diag={}
su={}
susets={}
purity={}
if (su_dir/'diagnostics.tsv').is_file():
    su_diag={r['metric']:r['value'] for r in tab(su_dir/'diagnostics.tsv')}
    assert su_diag['converged']=='TRUE' and int(su_diag['gwas_n'])==N and int(su_diag['variants'])==n
    rows=tab(su_dir/'pip.tsv')
    checkrows(rows)
    su=prob(rows,'pip')
    for x in tab(su_dir/'credible_sets.tsv'):
        key=x['credible_set']
        assert abs(su[x['rsid']]-float(x['pip']))<1e-8
        susets.setdefault(key,{})[x['rsid']]=float(x['pip'])
        purity[key]=float(x['min_abs_corr'])
    assert len(susets)==int(su_diag['credible_sets'])
assert bool(su)==(a['susie_status']=='converged')
condsets=[]
fits={'base':finemap(d/'finemap','base')}
for name,k in [('repeat',10),('higher',15)]:
    folder=Path('out')/(task+'.k'+str(k))
    if (folder/'computed').is_file():fits[name]=finemap(folder,name)
for left,right in itertools.combinations(fits,2):
    diff=np.array([abs(fits[left][0][x]-fits[right][0][x]) for x in ids])
    ld[left+'_'+right+'_max_delta']=float(diff.max())
    ld[left+'_'+right+'_max_rsid']=ids[diff.argmax()]
    ld[left+'_'+right+'_n_ge_0.1']=int(sum(diff>=.1))
rsp=Path('../k562_210_rsparsepro_20261125/results')/loc
ri=json.loads((rsp/'inputs.json').read_text())
rfolder=rsp
if ri['reuse']=='irf':
    rfolder=Path('../rs563995_irf_rsparsepro_20261125')
elif ri['reuse'].startswith('three/'):
    rfolder=Path('../k562_three_rsparsepro_20261125')/loc.split('clump')[0]
if rfolder!=rsp:
    meta=json.loads((rfolder/('fit_inputs.json' if ri['reuse']=='irf' else 'inputs.json')).read_text())
    assert meta.get('ld_sha256',meta.get('matrix_sha256'))==ld['ld_sha256']
    assert meta.get('ids_sha256',meta.get('ordered_ids_sha256'))==ld['ids_sha256']
    rss=json.loads((rfolder/'rss.json').read_text())
    assert rss['sample_n']==N
    ld.update(rss_s=rss['null_mle_s'],min_eigen=rss['min_eigenvalue'])
branches={}
for name in ('adaptive','fixed_0.001','fixed_0.01'):
    hist=rsp/(name+'_history.json')
    if not hist.exists():continue
    history=json.loads(hist.read_text())
    if ri['reuse']=='irf':
        folder=rfolder if name=='adaptive' else rfolder/name
        raw=tab(folder/'rsparse.tsv.gz')
        scores=prob(raw,'rsparse_pip')
        rs=[(r['group'],r['rsid'],float(r['group_prob'])) for r in raw if float(r['group'])>0]
    else:
        raw=tab(rfolder/(name+'_scores.tsv.gz'))
        scores=prob(raw,'score')
        rs=[(r['group'],r['rsid'],float(r['weight'])) for r in tab(rfolder/(name+'_sets.tsv'))]
    assert [x['rsid'] for x in raw]==ids
    groups={}
    for k,x,v in rs:groups.setdefault(k,{})[x]=v
    branches[name]=scores,groups,history
    for rec in tab(rsp/(name+'_target.tsv')):
        t=rec['rsid']
        assert abs(float(rec['score'])-scores[t])<1e-7
        assert bool(cslist(groups,t))==(rec['member']=='True')
        assert int(rec['K'])==history[-1]['K']
ld['rsp_folder']=str(rfolder)
ld['rsparse_history']={b:branches[b][2] for b in branches}
ld['su_diagnostics']=su_diag
ld['finemap']=[fit[2] for fit in fits.values()]


def orientation(r):
    x,y=r['source_allele1'],r['source_allele0']
    b=float(r['source_beta'])
    for flag,u,v in [('source',x,y),('swap',y,x)]:
        if (u,v)==(r['allele1'],r['allele2']) and math.isclose(float(r['beta']),b if flag=='source' else -b,abs_tol=1e-10):
            return flag
    return 'other'
ld['unmatched_source_alleles_or_sign']=sum(orientation(r)=='other' for r in g)
audit=[]
peers=[]
for j,t in enumerate(targets):
    ix=index[t]
    r=g[ix]
    assert r['rsid']==t
    R=data['r'][j]
    assert abs(R[ix]-1)<1e-6
    prox=(R*R>=.8)
    prox[ix]=False
    exact=prox & (R*R>=1-1e-10)
    high=prox & ~exact
    errors=np.abs(Z[high]-R[high]*Z[ix])/np.sqrt(1-R[high]**2)
    group={ids[k] for k in np.flatnonzero(prox)}|{t}
    af=float(ldq[ix]['ld_a1_frequency'])
    delta=abs(af-float(r['effect_allele_frequency']))
    item=dict(task=task,locus_id=loc,trait=loc.split('clump')[0],**r,ordered_index=ix+1,orientation=orientation(r),ld_empirical_a1=af,
        ld_mac_est=2*24986*min(af,1-af),ld_missing=float(ldq[ix]['missing_rate']),abs_af_delta=delta,
        n_proxy80=int(prox.sum()),n_proxy99=int((prox & (R*R>=.99)).sum()),n_exact=int(exact.sum()),
        max_pair_resid=float(errors.max()) if high.any() else None,
        exact_max_z_gap=float(np.max(abs(Z[exact]-R[exact]*Z[ix]))) if exact.any() else None)
    methodsets={}
    for name,(post,sets,_) in fits.items():
        members=cslist(sets,t)
        methodsets[name]=set(members)
        group.update(members)
        item[name]=dict(pip=post[t],**describe(sets,t))
    if su:
        members=cslist(susets,t)
        methodsets['su']=set(members)
        group.update(members)
        desc=describe(susets,t)
        item['su']=dict(pip=su[t],**desc,min_r=[purity[key] for key in desc['sets']])
    for name,(scores,sets,history) in branches.items():
        members=cslist(sets,t)
        group.update(members)
        methodsets[name]=set(members)
        item[name]=dict(score=scores[t],**describe(sets,t),**history[-1])
    for pair in [('rs563995','rs649540'),('rs187500777','rs182898363')]:
        if t in pair and set(pair)<=set(targets):group.update(pair)
    for x in sorted(group,key=index.get):
        k=index[x]
        entry=dict(locus_id=loc,anchor=t,rsid=x,position=g[k]['position'],allele1=g[k]['allele1'],allele2=g[k]['allele2'],
                   signed_r=R[k],r2=R[k]**2,proxy80=bool(prox[k]),z=float(Z[k]),n=g[k]['n'])
        for name in methodsets:
            entry[name+'_same_target_set']=x in methodsets[name]
            entry[name+('_pip' if name in ('base','repeat','higher','su') else '_score')]=(fits[name][0] if name in fits else su if name=='su' else branches[name][0])[x]
        peers.append(entry)
    for label in ('repeat','higher','su','adaptive'):
        if label in methodsets:
            old=methodsets['base']
            new=methodsets[label]
            item[label+'_jaccard']=len(old&new)/len(old|new) if old|new else None
    audit.append(item)
print(loc,len(targets),len(fits),len(peers),ld['unmatched_source_alleles_or_sign'])
if len(fits)==3:
    dest=Path('small')/(task+'.result.json')
    with dest.open('x') as f:
        json.dump(dict(region=ld,targets=audit,peers=peers,sets=condsets),f,allow_nan=False)
