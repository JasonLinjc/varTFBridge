from common import *
from eigen import diagnose
from itertools import combinations
p=json.loads(Path('small/'+i+'.pre.json').read_text())
assert p['source_z']==sha(d/'finemap/input.z') and p['qc_hash']==sha(d/'ld.variant_qc.tsv')
fitrows=[]; per_k=[]; scores={}; modal={}; sets={}; extra={}; pos={x:j for j,x in enumerate(ids)}
def readpost(folder,b,method):
    inp=list(rows(folder/'output.snp',' ')) if method=='FM' else list(rows(folder/'pip.tsv'))
    if method=='FM':
        inp.sort(key=lambda r:int(r['index']))
        assert all(int(r['index'])==j for j,r in enumerate(inp,1))
    expected=[r for r in g if r['rsid'] not in removed] if b=='probe' else [r for r in g if mac[r['rsid']]>=b]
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
    base=sub(b) if b else d
    zfile=base/'input.z' if b else d/'finemap/input.z'
    master=(folder/'master').read_text().splitlines()[1].split(';')
    assert Path(master[0]).resolve()==zfile.resolve() and Path(master[1]).resolve()==(base/'ld.ld').resolve() and int(master[6])==N
    binsha=None
    if name!='base':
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
        log+='\n'+next(Path('log').glob(('probe' if b=='probe' else 'fm')+'.*.'+job+'.log')).read_text()
    warnings=sorted({l[:180] for l in log.splitlines() if re.search(r'warning|error|non.?converg|did not|failed',l,re.I)})
    conv=bool(re.search(': converged after',text))
    unusable=(not conv or (diag['first_bad'] or 100)<=5 or diag['flag_mass']>=.05)
    fitrows.append(dict(run=name,job=job,MAC_min=b or 'full',cap=k,rep=rep,n=len(post),N=N,pip=post[t],**branches[mode][2],
        mode=mode,mode_prob=branches[mode][0],cap_mass=pk[k],cap_review=pk[k]>=.05,reported_convergence=conv,
        status='unusable' if unusable else 'flag' if diag['any_bad'] or warnings else 'no_numeric_flag',
        **diag,warnings=warnings,threads=field(r'n-threads +: (\d+)'),search=next(l.strip() for l in text.splitlines() if 'configurations evaluated' in l),
        config_sha256=sha(folder/'output.config'),snp_sha256=sha(folder/'output.snp'),binary_sha256=binsha,master=str((folder/'master').resolve())))


for name,folder in orig.items():fm(name,folder,0,15 if name=='higher' else 10,2 if name=='repeat' else 1)
for r in rows('code/jobs.tsv'):
    if r['task']!=i:continue
    b,k,rep=[int(r[v]) for v in ('mac','cap','rep')]
    name=f'm{b}.k{k}.r{rep}'
    extra[name]=Path('work')/('job.'+r['job'])
    fm(name,extra[name],b,k,rep,r['job'])
assert len(fitrows)==9 and len(set(row['binary_sha256'] for row in fitrows[1:]))==1
if i!='30':
    qprobe=json.loads(Path('small/'+i+'.probe.json').read_text())
    removed=set(qprobe['excluded'])
    assert removed==set(next(r['excluded'] for r in rows('code/probes.tsv') if r['task']==i).split(','))
    for r in rows('code/probe_jobs.tsv'):
        if r['task']!=i:continue
        k,rep=int(r['cap']),int(r['rep'])
        name=f'probe.k{k}.r{rep}'
        extra[name]=Path('work')/('job.'+r['job'])
        fm(name,extra[name],'probe',k,rep,r['job'])
    assert len(fitrows)==11 and len(set(row['binary_sha256'] for row in fitrows[1:]))==1
su=Path('work')/(i+'.su') if i in ('9','13') else d/'susie'
details={x['metric']:x['value'] for x in rows(su/'diagnostics.tsv')}
assert int(details['variants'])==n and int(details['gwas_n'])==N and int(details['ld_reference_n'])==24986
assert int(details['max_causal'])==10 and int(details['max_iterations'])==1000
st=readpost(su,0,'SU')
gs={};pur={}
for r in rows(su/'credible_sets.tsv'):
    x=r['rsid'];j=r['credible_set']
    assert abs(st[x]-float(r['pip']))<1e-8
    gs.setdefault(j,{})[x]=st[x]
    pur[j]=float(r['min_abs_corr'])
assert len(gs)==int(details['credible_sets'])
sus=dict(source=str(su.resolve()),new=i in ('9','13'),pip=st[t],**csinfo(gs,pur),**details,pip_sha256=sha(su/'pip.tsv'),cs_sha256=sha(su/'credible_sets.tsv'))
def linked(groups):
    return set().union(*(set(G) for G in groups.values() if t in G))
def jac(a,b):
    return len(a&b)/len(a|b) if a|b else None
pairs=[]
for name1,name2 in combinations(scores,2):
    one,two=scores[name1],scores[name2]
    x,y=linked(modal[name1]),linked(modal[name2])
    common=sorted(one.keys()&two.keys())
    worst=max(common,key=lambda k:abs(one[k]-two[k]))
    pairs.append(dict(run1=name1,run2=name2,n_common=len(common),target_delta=abs(one[t]-two[t]),CS_jaccard=jac(x,y),
       CS_change=x!=y,member_flip=bool(x)!=bool(y),cross_01=(one[t]>=.1)!=(two[t]>=.1),max_delta=abs(one[worst]-two[worst]),
       worst=worst,MAC=mac[worst],pip1=one[worst],pip2=two[worst],n_delta_ge01=sum(abs(one[k]-two[k])>=.1 for k in common)))
scores['SuSiE']=st;modal['SuSiE']=gs
ld=np.load(old/'out'/(i+'.ld.npz'))
R=ld['r'][ld['target'].tolist().index(t)]
assert abs(R[pos[t]]-1)<1e-8
union={x for x,r in zip(ids,R) if r*r>=.8}
for name,groups in modal.items():
    sets[name]=linked(groups)
    union.update(sets[name])
prev=sets['base']
match=[]
for name,groups in modal.items():
    key=max(groups,key=lambda j:jac(prev,set(groups[j]))) if groups else None
    best=set(groups[key]) if key else set()
    same=best&prev
    match.append(dict(run=name,base_size=len(prev),overlap=len(same),best_jaccard=jac(best,prev),
        matched_set=key if same else None,matched_size=len(best) if same else None,matched_lead=max(groups[key],key=groups[key].get) if same else None,
        matched_includes_target=(t in best) if same else None,target_set_jaccard=jac(prev,sets[name]),lost=sorted(prev-best) if same else None,
        joined=sorted(best-prev) if same else None))
    if same:union.update(best)
members=[]
for x in sorted(union,key=pos.get):
    r=float(R[pos[x]])
    member={key:g[pos[x]][key] for key in ('rsid','position','allele1','allele2','z','n')}
    member.update(MAC=mac[x],signed_r=r,r2=r*r,proxy80=r*r>=.8)
    for name,post in scores.items():
        member[name+'_pip']=post.get(x)
        member[name+'_same_target_CS']=(x in sets[name]) if t in sets[name] and x in post else None
        member[name+'_any_CS']=any(x in G for G in modal[name].values()) if x in post else None
    members.append(member)
save('fits',dict(fits=fitrows,susie=sus,pairs=pairs,members=members,matching=match,per_k=per_k,eigen=diagnose(extra)))
print(t,[(r['run'],r['pip'],r['size'],r['status']) for r in fitrows],sus)
