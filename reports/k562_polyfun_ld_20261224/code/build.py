"""Build result tables from collected JSON. Run from report directory: python3 code/build.py"""
import json,csv,os
small='small/';RUNS=20+12
def dump(name,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with open('results/'+name,'w',newline='') as f:
        w=csv.DictWriter(f,keys,delimiter='\t',lineterminator='\n',restval='NA');w.writeheader()
        for r in rows:w.writerow({k:'NA' if v is None else ';'.join(map(str,v)) if isinstance(v,list) else v for k,v in r.items()})
models=[];pairs=[];members=[];cond=[];ld=[];pend=0
for i,a,tr,proxy in(('6','rs533217053','MCH','rs544453779'),('13','rs112624009','RBCDW','rs8103761')):
    p=small+i+'.results.json'
    if not os.path.exists(p):p=small+i+'.partial3.json'
    r=json.load(open(p));M=json.load(open(small+i+'.matrices.json'));C=json.load(open(small+i+'.concord.json'))
    q={(x['scope'],x['ref']):x for x in M['qc']+C['qc']}
    key=dict(anchor=a,trait=tr)
    for x in q.values():ld.append({**key,**x})
    res={k:(v['residual_s0.05'],v['residual_s0.1']) for k,v in q.items()}
    for x in r['runs']:
        a5,a10=res[(x['scope'],x['ref'])];cap=x.get('cap_mass')
        flags=[n for n,c in(('cap',cap is not None and cap>=.05),('edge',x.get('boundary_review')=='TRUE'),('z_LD',any(v is not None and abs(v)>=5 for v in(a5,a10))))if c]
        models.append({**key,'state':'completed','source':p,**{k:x.get(k) for k in('run','method','scope','ref','cap','rep','n','N','pip','member','CS','lead','target_rank','target_weight')},
          'competitor':proxy,'competitor_pip':x['proxy_pip'],'mode':x.get('mode'),'cap_mass':cap,'converged':x.get('reported_convergence',x.get('converged')),'negative_h2':x.get('negative_h2'),'invalid_sd':x.get('invalid_sd'),'warnings':x.get('warnings'),'credible_sets':x.get('credible_sets'),
          'residual_s0.05':a5,'residual_s0.1':a10,'status':x['status'],'review':';'.join(flags) or 'none'})
    for x in r['missing']:
        pend+=1;_,s,ref,k,rep=x['run'].split('.');models.append({**key,'state':'not_collected','source':p,'run':x['run'],'method':x['run'][:2],'scope':s,'ref':ref})
    pairs+=[{**key,**x} for x in r['pairs']];members+=[{**key,**x} for x in r['members']];cond+=[{**key,**x} for x in r['conditional']]
assert len(models)==RUNS
for n,x in(('models.tsv',models),('pairs.tsv',pairs),('members.tsv',members),('conditional.tsv',cond),('ld.tsv',ld)):dump(n,x)
print('completed',RUNS-pend,'pending',pend)
for r in models:
    print(r['anchor'],r['run'],r.get('pip'),r.get('competitor_pip'),len(r.get('CS') or []),(r.get('lead') or ['-'])[0],r.get('cap_mass'),r.get('review'),r.get('residual_s0.1'))
