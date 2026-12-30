"""Build small tables locally from captured JSON. Run from the follow-up directory."""
import csv, json, sys, math, hashlib, collections
from pathlib import Path
prior=Path('../k562_44_finemapping_qc_20261224/results')
out=Path(sys.argv[1])
out.mkdir()
def read(p):
    with Path(p).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def cols(data):return list(dict.fromkeys(k for r in data for k in r))
def fmt(v):
    if isinstance(v,list):return ';'.join(str(x) for x in v) or 'NA'
    if isinstance(v,dict):return json.dumps(v,ensure_ascii=False,sort_keys=True)
    if isinstance(v,bool):return 'TRUE' if v else 'FALSE'
    return 'NA' if v is None else str(v)
def write(p,data):
    with (out/(p+'.tsv')).open('x') as f:
        ks=cols(data)
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(ks)
        for r in data:writer.writerow([fmt(r.get(k)) for k in ks])
def key(row):return row['variant_key'],row['trait'],row['locus_id']
old=read(prior/'audited_S2.tsv')
rev=read(prior/'review_44.tsv')
detail=read(prior/'target_diagnostics.tsv')
prev=read(prior/'members_proxies.tsv')
panel=read('code/panel.tsv')
bykey={}
tabs=collections.defaultdict(list)
def num(x):return f'{x:.4g}'
def span(data):
    v=[r['pip'] for r in data]
    return num(min(v))+'–'+num(max(v)) if v else 'NA'
def total(data,k):return sum(bool(r[k]) for r in data)
for a in panel:
    i=a['task'];t=a['rsid'];loc=a['locus']
    variant=a['variant_key'];trait=loc.split('clump_')[0]
    meta=dict(task=i,anchor=t,trait=trait,variant_key=variant,locus_id=loc)
    matches=[r for r in detail if key(r)==key(meta) and r['rsid']==t and r['role']=='S2']
    assert len(matches)==1
    diag=matches[0]
    review=next(r for r in rev if r['rsid']==t and r['locus_id']==loc and r['variant']==variant and r['trait']==trait)
    assert len([r for r in old if key(r)==key(meta)])==1
    def load(label):return json.loads(Path('small/'+i+'.'+label+'.json').read_text())
    def add(name,items):
        for item in items:tabs[name].append({**meta,**item})
    pre=load('pre');a1=load('fits');fits=a1['fits'];su=a1['susie']
    assert pre['target_MAC']==int(diag['ld_mac_obs']) and pre['locus']==loc and pre['rsid']==t and pre['n']==int(a['n'])
    assert all(r['N']==int(float(diag['N_median'])) for r in fits)
    for r in fits[:3]:
        assert abs(float(diag[r['run']+'_pip'])-r['pip'])<1e-8
    assert su['new']==(diag['su_fit']!='TRUE')
    if not su['new']:assert abs(float(diag['su_pip'])-su['pip'])<1e-8
    assert len(fits)==(9 if i=='30' else 11)
    assert len(a1['pairs'])==len(fits)*(len(fits)-1)//2
    assert all((r['member']==bool(r['size'])) and 0<=r['pip']<=1 for r in fits)
    filtered=pre.pop('filtered')
    if i!='30':
        probe=load('probe')
        filtered.update(probe['filtered'])
    for b,e in filtered.items():
        assert pre['n']==e['n']+e['removed']
        add('inputs',[dict(**pre,branch=b,retained=e['n'],removed=e['removed'],removed_ids=probe['excluded'] if b=='probe' else None,subset_ld=e['ld'],subset_z=e['z'])])
    rss=load('rss')
    assert rss['n']==pre['n'] and rss['max_delta_cholesky']<1.e-5
    add('rss',[rss])
    for row in fits:
        row['config_matches']=[x['run'] for x in fits if row is not x and x['config_sha256']==row['config_sha256']]
    add('finemap',fits);add('susie',[su]);add('joint_ld',load('native'))
    add('top5',load('eigen')+a1['eigen'])
    for field in ('per_k','pairs','matching'):add(field,a1[field])
    cached={r['rsid']:r for r in prev if r['anchor']==t and r['locus_id']==loc}
    assert t in cached
    for member in a1['members']:
        prevrow=cached.get(member['rsid'])
        if prevrow:
            assert abs(float(prevrow['signed_r'])-member['signed_r'])<1e-7
            member.update({k:v for k,v in prevrow.items() if k.startswith(('adaptive_','fixed_'))})
    assert sum(m['proxy80'] and m['rsid']!=t for m in a1['members'])==int(diag['n_proxy80'])
    add('members',a1['members'])
    groups={'original':fits[:3],'mac20':fits[3:7],'mac50':fits[7:9],'filtered':fits[3:9],'probe':fits[9:]}
    rr={}
    for label,subset in groups.items():
        if not subset:continue
        valid=[x for x in subset if x['status']!='unusable']
        sel={x['run'] for x in valid}
        cp=[r for r in a1['pairs'] if r['run1'] in sel and r['run2'] in sel]
        worst=max(cp,key=lambda r:r['max_delta']) if cp else {}
        assert all(x['n']==(pre['n'] if label=='original' else filtered[str(x['MAC_min'])]['n']) for x in subset)
        v=[x['pip'] for x in valid]
        r=dict(group=label,runs=len(subset),usable_numerically=len(v),config_hashes=len({x['config_sha256'] for x in subset}),
            raw_range=span(subset),eligible_range=span(valid),min_pip=min(v) if v else None,max_pip=max(v) if v else None,
            pip_range_ge01=max(v)-min(v)>=.1 if len(v)>1 else None,threshold_crossing=min(v)<.1<=max(v) if len(v)>1 else None,
            memberships=total(valid,'member'),modal_sizes=[','.join(map(str,x['size'])) or 'out' for x in valid],
            cap_flags=total(valid,'cap_review'),warnings=sum(x['status']=='flag' for x in valid),
            regional_max=worst.get('max_delta'),worst=worst.get('worst'),run1=worst.get('run1'),run2=worst.get('run2'))
        rr[label]=r
        add('groups',[r])
    repeat=[]
    for cap in [10,15]:
        reps=[x for x in groups['mac20'] if x['cap']==cap]
        assert len(reps)==2
        repeat.append(abs(reps[0]['pip']-reps[1]['pip']))
    s=rr['filtered'];pro=rr.get('probe',{})
    brief=dict(original_tier=review['tier'],rss_s=rss['s'],target_residual=rss['target_resid'],target_MAC=pre['target_MAC'],original_pips=[r['pip'] for r in fits[:3]],
        original_exclude=[x['run'] for x in fits[:3] if x['status']=='unusable'],
        MAC20=rr['mac20']['eligible_range'],MAC50=rr['mac50']['eligible_range'],
        MAC20_repeat_delta_K10=repeat[0],MAC20_repeat_delta_K15=repeat[1],
        filtered_range=s['eligible_range'],filtered_n=s['usable_numerically'],filtered_CS=s['memberships'],filtered_cap=s['cap_flags'],
        filtered_worst=s['worst'],filtered_max_delta=s['regional_max'],probe_range=pro.get('eligible_range'),probe_n=pro.get('usable_numerically'),probe_CS=pro.get('memberships'),probe_cap=pro.get('cap_flags'),
        su_source='recovered' if su['new'] else 'archive',su_converged=su['converged'],su_pip=su['pip'],su_member=su['member'],su_size=su['size'],su_lead=su['lead'],
        RSparsePro_adaptive=review['RSparsePro_adaptive'],K10_v0=review['K10_v0_control'],K10_v001=review['K10_v001'],K10_v01=review['K10_v01'],GCTB_PIP=review['GCTB_PIP'],GCTB_global=review['GCTB_global'])
    bykey[key(meta)]={'followup_'+k:v for k,v in brief.items()}
    add('five',[brief])
assert len(bykey)==5 and len(old)==44
overlay=[{**r,'followup_evaluated':key(r) in bykey,**bykey.get(key(r),{})} for r in old]
assert sum(r['followup_evaluated'] for r in overlay)==5
write('audited_S2_followup',overlay)
for name,data in tabs.items():write(name,data)
assert len(tabs['finemap'])==53 and len(tabs['top5'])==265
assert sum(r['new'] for r in tabs['susie'])==2
assert len({r['job'] for r in tabs['finemap'] if r['job'] is not None})==38
print({k:len(v) for k,v in tabs.items()})
