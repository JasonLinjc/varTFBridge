import csv,hashlib,json,sys,statistics as st,math
from collections import Counter,defaultdict
from pathlib import Path
def load(p):return json.loads(Path(p).read_text())
def read(p,sep='\t'):
    with open(p) as f:return list(csv.DictReader(f,delimiter=sep))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def verify(path):
    rows=Path(path).read_text().splitlines()
    for l in rows:
        h,f=l.split(maxsplit=1);assert sha(f)==h,f
    return len(rows)
def val(x):
    if x is None:return 'NA'
    if isinstance(x,bool):return str(x).upper()
    if isinstance(x,list):return ';'.join(map(str,x)) if x else 'NA'
    if isinstance(x,dict):return json.dumps(x,ensure_ascii=False,sort_keys=True)
    return x
def write(path,table):
    cols=list(dict.fromkeys(k for r in table for k in r))
    with (out/(path+'.tsv')).open('x') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(cols)
        for r in table:w.writerow([val(r.get(k)) for k in cols])
def key(row):return tuple(row[k] for k in ['rsid','trait','variant_key','locus_id'])
def limits(v):return [min(v),max(v)] if v else []
def disp(v):return '–'.join(f'{x:.5g}' for x in limits(v)) if len(v)>1 else f'{v[0]:.5g}' if v else 'NA'
prior=Path('../k562_5_finemapping_followup_20261224/results')
original=read(prior/'audited_S2_followup.tsv')
assert len(original)==44 and len(original[0])==262
receipt=dict(files_verified=verify('summary.sha256'),cluster_code_verified=verify('receipts/cluster_code.sha256'),plan_verified=verify('receipts/before.sha256'))
account=read('receipts/jobs.psv','|')
seen=Path('receipts/observed').read_text().strip()
for a in account:
    a['checked_at']=seen
    a['parent_dependency']=next((s.split('=')[1] for s in a['SubmitLine'].split() if s.startswith('--dependency=')),None)
success=Counter(a['JobName'] for a in account if a['State']=='COMPLETED' and a['ExitCode']=='0:0')
failed=[r['JobID'] for r in account if r['State']!='COMPLETED' or r['ExitCode']!='0:0']
assert len(account)==len(set(a['JobID'] for a in account))
print(success,failed)
assert success['exld_fm']==24 and success['exld_su']==8
out=Path(sys.argv[1]);out.mkdir()
write('jobs',account)
tables=defaultdict(list)
extra={};pop_hash=set()
for a in read('code/panel.tsv'):
    i=a['task'];t=a['rsid'];loc=a['locus'];trait=loc.split('clump_')[0]
    meta=dict(anchor=t,trait=trait,variant_key=a['variant_key'],locus_id=loc)
    k=key(dict(meta,rsid=t))
    prev=next(r for r in original if key(r)==k)
    def obj(label):return load(f'small/{i}.{label}.json')
    def add(name,r):tables[name].append({**meta,**r})
    src=obj('source')
    assert src['nref']==489 and src['rsid']==t and src['variant']==a['variant_key']
    pop_hash.add(src['sample_sha'])
    assert sum(src['counts'].values())==src['n'] and sum(src['gt_counts'])==489
    add('source',src)
    models=obj('results')
    assert len(models['runs'])==16 and not models['missing']
    mats=obj('matrices')
    qcs={}
    for branch in mats['branches']:
        b=branch['scope']
        for ref in ['uk','kg']:
            qcs[b,ref]=r=obj(b+'.'+ref+'.qc')
            assert r['n']==branch['n'] and r['z_sha']==branch['z'] and r['ld_sha']==branch[ref+'_ld']
            assert r['target_row_max_error']<1e-9 and r['asymmetry']<1e-8
            add('ld',dict(**r,N=src['N'],source_variants=src['n'],original_ld=mats['source'],retention=r['n']/src['n'],
                 AF_gap_ge05=branch['af_gap05'],matched_n_median=branch['n_median'],reference_n=489 if ref=='kg' else 24986))
    assert qcs['primary','kg']['n']==src['counts']['primary']
    assert qcs['broad','kg']['n']==src['counts']['primary']+src['counts']['broad_only']
    for label in ('conditional','members','pairs'):
        for r in models[label]:add(label,r)
    for row in obj("competition"):add("competition",row)
    for label in ('stats','joint'):
        for r in obj('resample')[label]:add('proxy_sampling' if label=='stats' else 'joint_ld',r)
    draws=obj('size')
    assert draws['verification']<1e-7 and len(draws['draws'])==50
    for r in draws['draws']:add('size_draws',r)
    for ref in ('uk','kg'):
        vs=[r[ref] for r in draws['draws'] if r['available']]
        add('size_check',dict(ref=ref,total=50,valid=len(vs),min=min(vs),median=st.median(vs),max=max(vs),
            abs_ge5=sum(abs(x)>=5 for x in vs),woodbury_error=draws['verification']))
    flags={}
    matches=defaultdict(list)
    for r in models['runs']:
        method=r['method'];b=r['scope'];ref=r['ref']
        q=qcs[b,ref]
        assert r['n']==q['n'] and r['N']==src['N'] and q['ld_sha']==r['ld_sha']
        assert 0<=r['pip']<=1 and bool(r['CS'])==r['member']
        triggers=[]
        if r['status']!='no_numeric_flag':triggers.append(r['status'])
        if r.get('cap_review') or r.get('causal_limit_review')=='TRUE':triggers.append('cap')
        if r.get('boundary_review')=='TRUE':triggers.append('edge')
        if abs(q['residual_s0.05'])>=5:triggers.append('z_LD')
        if q['perfect']:triggers.append('perfect_proxy')
        r['review']=triggers or ['none']
        r['residual_s0.05']=q['residual_s0.05']
        flags[r['run']]=r['review']
        matches[method,b,ref].append(r)
        add('finemap' if method=='fm' else 'susie',r)
    for r in tables['pairs']:
        if r['anchor']==t:r.update(qc1=flags[r['run1']],qc2=flags[r['run2']])
    entry={'evaluated':True,'panel':'1KGP_EUR_489','uk_MAC':src['UKB_MAC'],'kg_MAC':min(src['gt_counts'][1]+2*src['gt_counts'][0],src['gt_counts'][1]+2*src['gt_counts'][2])}
    for (method,scope,ref),runs in matches.items():
        usable=[r for r in runs if r['status']!='unusable']
        summary=dict(method=method,scope=scope,reference=ref,n=runs[0]['n'],attempts=len(runs),
            numeric_eligible=len(usable),raw_pip=disp([r['pip'] for r in runs]),pip=disp([r['pip'] for r in usable]),
            member_n=sum(r['member'] for r in usable),sets=['/'.join(map(str,r['size'])) or 'out' for r in usable],
            leads=['/'.join(r['lead']) or 'out' for r in usable],cap_n=sum('cap' in r['review'] for r in usable),
            z_residual=qcs[scope,ref]['residual_s0.05'],perfect=qcs[scope,ref]['perfect'],
            review=sorted({k for r in runs for k in r['review'] if k!='none'}) or ['none'])
        add('overview',summary)
        if scope=='primary':
            for field in ('n','numeric_eligible','pip','member_n','sets','leads','review'):
                entry[f'{method}_{ref}_{field}']=summary[field]
    extra[k]={'extLD_'+k:v for k,v in entry.items()}
assert len(pop_hash)==1 and len(extra)==2
overlay=[{**r,**extra.get(key(r),{'extLD_evaluated':False})} for r in original]
assert sum(r['extLD_evaluated'] for r in overlay)==2
write('audited_S2_external',overlay)
for p,rows in tables.items():write(p,rows)
receipt.update(checked_at=seen,successful=success,failed=failed,table_counts={p:len(rows) for p,rows in tables.items()},
    old_rows=44,reviewed_rows=2,cohort_sample_hash=list(pop_hash)[0],old_columns=262,
    scientific_review='See README.md. Completion alone does not validate a target.')
print(receipt)
with (out/'collection.json').open('x') as f:json.dump(receipt,f,indent=2)
