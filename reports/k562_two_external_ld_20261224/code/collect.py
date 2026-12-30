from common import *
fitrows=[]; per_k=[]; scores={}; modal={}; sets={}; extra={}; pos={x:j for j,x in enumerate(ids)}
def readpost(folder,b,method):
    inp=list(rows(folder/'output.snp',' ')) if method=='FM' else list(rows(folder/'pip.tsv'))
    if method=='FM':
        inp.sort(key=lambda r:int(r['index']))
        assert all(int(r['index'])==j for j,r in enumerate(inp,1))
    expected=list(rows(Path(f'work/{i}.{b}')/'summary.tsv'))
    assert len(inp)==len(expected)
    for r,x in zip(expected,inp):
        assert all(r[k]==x[k] for k in fields[:5])
        assert all(math.isclose(float(r[k]),float(x[k]),rel_tol=1e-4,abs_tol=1e-9) for k in ('beta','se'))
    out={x['rsid']:float(x['prob' if method=='FM' else 'pip']) for x in inp}
    assert all(0<=v<=1 for v in out.values())
    return out
def csinfo(groups,purity):
    hits=[j for j,G in groups.items() if t in G]
    return dict(member=bool(hits),sets=hits,size=[len(groups[j]) for j in hits],
        lead=[max(groups[j],key=groups[j].get) for j in hits],
        target_rank=[1+sum(v>groups[j][t] for v in groups[j].values()) for j in hits],
        target_weight=[groups[j][t] for j in hits],min_abs_r=[purity[j] for j in hits])
def config(folder):
    def val(s):
        try:return float(s)
        except ValueError:return math.nan
    cnt=neg=sd=other=bad=0
    mass=badmass=0.
    first=None
    for r in rows(folder/'output.config',' '):
        cnt+=1
        if cnt==1:
            best=r['config']; bf=r['log10bf']
        v=float(r['prob'])
        assert 0<=v<=1 and int(r['rank'])==cnt
        mass+=v
        flag=val(r['h2'])<0
        flag2=any(not math.isfinite(val(s)) for s in r['sd'].split(','))
        flag3=not all(math.isfinite(val(r[k])) for k in ('h2','log10bf'))
        neg+=flag;sd+=flag2;other+=flag3
        if flag or flag2 or flag3:
            first=first or cnt
            bad+=1;badmass+=v
    return dict(configs=cnt,printed_mass=mass,negative_h2=neg,invalid_sd=sd,invalid_bf_or_h2=other,any_bad=bad,
                first_bad=first,flag_mass=badmass,best_log10bf=bf,best=best)
def fm(name,folder,b,k,rep,job=None):
    post=scores[name]=readpost(folder,b,'FM')
    base=Path(f'work/{i}.{b}')
    zfile=base/'input.z'
    master=(folder/'master').read_text().splitlines()[1].split(';')
    assert Path(master[0]).resolve()==zfile.resolve() and Path(master[1]).resolve()==(base/ref/'ld.ld').resolve() and int(master[6])==N
    binsha=None
    if job is not None:
        assert (folder/'computed').exists()
        for line in (folder/'inputs.sha256').read_text().splitlines():
            h,file=line.split()
            assert h==sha(file)
            if binsha is None:binsha=h
    text=(folder/'output.log_sss').read_text()
    def field(pat):return re.search(pat,text).group(1)
    assert int(field(r'n-causal-snps +: (\d+)'))==k and int(field(r'Number of GWAS samples +: (\d+)'))==N
    assert int(field(r'Number of SNPs +: (\d+)'))==len(post) and float(field(r'prob-cred-set +: (\S+)'))==.95
    assert int(field(r'n-iter +: (\d+)'))==100000 and float(field(r'prior-std +: (\S+)'))==.05
    pk={int(j):float(v) for j,v in re.findall(r'^\s*(\d+) -> (\S+)',text.split('Post-Pr(# of causal SNPs is k)')[-1],re.M)}
    assert abs(sum(pk.values())-1)<.01 and max(pk)==k
    branches={}
    for path in folder.glob('output.cred[0-9]*'):
        with path.open() as f:
            u=int(path.name.split('cred')[1]); pr=float(f.readline().split('=')[-1]);f.readline()
            assert abs(pk[u]-pr)<.001
            purity=f.readline().split()[1::2]
            groups={'cred'+str(j+1):{} for j in range(u)}
            for row in csv.DictReader((l for l in f if not l.startswith('#')),delimiter=' ',skipinitialspace=True):
                for j,y in enumerate(groups,1):
                    x=row[y]
                    if x!='NA':
                        assert x in post
                        groups[y][x]=float(row['prob'+str(j)])
            branches[u]=(pr,groups,csinfo(groups,dict(zip(groups,purity))))
    mode=max(branches,key=lambda j:branches[j][0])
    assert pk[mode]>=max(pk.values())-.001
    for u,(pr,groups,desc) in sorted(branches.items()):
        per_k.append(dict(run=name,k=u,posterior=pr,modal=u==mode,**desc))
    modal[name]=branches[mode][1]
    diag=config(folder)
    log=text
    if job is not None:
        log+='\n'+next(Path('log').glob('fm'+'.*.'+job+'.log')).read_text()
    warnings=sorted({l[:180] for l in log.splitlines() if re.search(r'warning|error|non.?converg|did not|failed',l,re.I)})
    conv=bool(re.search(': converged after',text))
    unusable=(not conv or (diag['first_bad'] or 100)<=5 or diag['flag_mass']>=.05)
    fitrows.append(dict(run=name,job=job,scope=b,ref=ref,cap=k,rep=rep,n=len(post),N=N,pip=post[t],**branches[mode][2],
        mode=mode,mode_prob=branches[mode][0],cap_mass=pk[k],cap_review=pk[k]>=.05,reported_convergence=conv,
        status='unusable' if unusable else 'flag' if diag['any_bad'] or warnings else 'no_numeric_flag',
        **diag,warnings=warnings,threads=field(r'n-threads +: (\d+)'),search=next(l.strip() for l in text.splitlines() if 'configurations evaluated' in l),
        config_sha256=sha(folder/'output.config'),snp_sha256=sha(folder/'output.snp'),binary_sha256=binsha,master=str((folder/'master').resolve())))



def linked(G):return set().union(*(set(K) for K in G.values() if t in K))
def jac(one,two):return len(one&two)/len(one|two) if one|two else None
def su(name,folder,b,job):
    details={x['metric']:x['value'] for x in rows(folder/'diagnostics.tsv')}
    post=scores[name]=readpost(folder,b,'SU')
    assert int(details['variants'])==len(post) and int(details['gwas_n'])==N
    assert int(details['ld_reference_n'])==(24986 if ref=='uk' else 489) and int(details['max_causal'])==10
    assert int(details['max_iterations'])==1000 and details['susieR_version']=='0.14.2'
    assert (folder/'computed').is_file()
    for line in (folder/'inputs.sha256').read_text().splitlines():
        h,file=line.split()
        assert h==sha(Path(file) if Path(file).is_absolute() else folder/file)
    gs={};pur={}
    for r in rows(folder/'credible_sets.tsv'):
        x=r['rsid'];j=r['credible_set']
        assert abs(post[x]-float(r['pip']))<1e-8
        gs.setdefault(j,{})[x]=post[x]
        pur[j]=float(r['min_abs_corr'])
    assert len(gs)==int(details['credible_sets'])
    modal[name]=gs
    fitrows.append(dict(run=name,job=job,scope=b,ref=ref,cap=10,rep=1,n=len(post),N=N,pip=post[t],**csinfo(gs,pur),**details,
        status='no_numeric_flag' if details['converged']=='TRUE' else 'unusable',
        pip_sha256=sha(folder/'pip.tsv'),cs_sha256=sha(folder/'credible_sets.tsv')))
prior=Path('../k562_5_finemapping_followup_20261224')
prev=json.loads((prior/'small'/f'{i}.fits.json').read_text())
oldgroups={method:{r['rsid'] for r in prev['members'] if r[method+'_same_target_CS']} for method in ['base','SuSiE']}
targets={t}|oldgroups['base']|oldgroups['SuSiE']
comparators=targets|{r['rsid'] for r in prev['members'] if r['proxy80']}
ld=np.load(old/'out'/(i+'.ld.npz'))
uk=ld['r'][ld['target'].tolist().index(t)]
data=np.load(f'work/verified.{i}.dose.npz')
D=data['D'];J=data['J'];ext={}
c=D.astype(float);c-=c.mean(1)[:,None];c/=np.linalg.norm(c,axis=1)[:,None]
exr=c@c[J.tolist().index(pos[t])]
for j,k in enumerate(J):
    x=ids[k];r=float(np.clip(exr[j],-1,1));ac=int(D[j].sum())
    ext[x]=(r,ac/978,min(ac,978-ac))
    if r*r>=.8:comparators.add(x)
allruns={};failures=[]
for method in ['fm','su']:
    for row in rows('code/'+method+'.tsv'):
        if row['task']!=i:continue
        job=row['job'];ref=row['ref'];b=row['scope'];k=int(row['cap']);rep=int(row['rep'])
        name=f'{method}.{b}.{ref}.k{k}.r{rep}'
        folder=Path('work')/(method+'.'+job)
        if not (folder/'computed').is_file():
            failures.append(dict(run=name,job=job,reason='no_completed_output'))
            continue
        if method=='fm':fm(name,folder,b,k,rep,job)
        else:su(name,folder,b,job)
        allruns[name]=dict(row,method=method)
        group=sets[name]=linked(modal[name])
        comparators.update(group)
        post=scores[name]
        anchor=oldgroups['base' if method=='fm' else 'SuSiE']
        fitrows[-1].update(method=method,CS=sorted(group),historical_set_retained=len(anchor&post.keys()),
             historical_CS_jaccard=jac(group,anchor),historical_CS_overlap=len(group&anchor),
             ld_sha=next(r for r in json.load(open(f'small/{i}.matrices.json'))['branches'] if r['scope']==b)[ref+'_ld'])
        if method=='fm':
            fitrows[-1]['config_identical_to']=[r['run'] for r in fitrows[:-1] if r.get('config_sha256')==fitrows[-1]['config_sha256']]
        if i=='6':
            proxy='rs544453779'
            fitrows[-1].update(proxy_pip=post.get(proxy),proxy_in_target_CS=proxy in group if group else None)
        if i=='13':fitrows[-1].update(proxy_pip=post.get('rs8103761'),proxy_in_target_CS='rs8103761' in group if group else None)
pairs=[]
from itertools import combinations
for (one,a1),(two,a2) in combinations(allruns.items(),2):
    if any(a1[k]!=a2[k] for k in ['scope','method']):continue
    if a1['ref']!=a2['ref'] and (a1['cap']!=a2['cap'] or a1['rep']!=a2['rep']):continue
    p=scores[one];v=scores[two]
    assert list(p)==list(v)
    delta=abs(p[t]-v[t])
    worst=max(p,key=lambda x:abs(p[x]-v[x]))
    pairs.append(dict(run1=one,run2=two,comparison='panel' if a1['ref']!=a2['ref'] else 'search',n=len(p),
        delta=delta,cross_01=(p[t]>=.1)!=(v[t]>=.1),set_jaccard=jac(sets[one],sets[two]),changed=sets[one]!=sets[two],
        flip=bool(sets[one])!=bool(sets[two]),worst=worst,worst_delta=abs(p[worst]-v[worst]),n_delta_ge01=sum(abs(p[x]-v[x])>=.1 for x in p)))
members=[]
for x in sorted(comparators,key=pos.get):
    j=pos[x];r,afk,mk=ext.get(x,(None,None,None))
    info={k:g[j][k] for k in ('rsid','chromosome','position','allele1','allele2','beta','se','z','n','effect_allele_frequency')}
    info.update(uk_MAC=mac[x],kg_MAC=mk,uk_AF=af[x],kg_AF=afk,uk_r=float(uk[j]),kg_r=r,uk_r2=float(uk[j]**2),kg_r2=r*r if r!=None else None,
       uk_proxy=bool(uk[j]**2>=.8) if x!=t else False,kg_proxy=(r*r>=.8 and x!=t) if r!=None else None,
       historical_fm=x in oldgroups['base'],historical_su=x in oldgroups['SuSiE'])
    for name in allruns:
        info[name+'_pip']=scores[name].get(x)
        info[name+'_same_set']=x in sets[name] if sets[name] and x in scores[name] else None
    members.append(info)
save('results',dict(runs=fitrows,conditional=per_k,members=members,pairs=pairs,missing=failures))
print(i,len(fitrows),len(pairs),len(members),len(failures))
