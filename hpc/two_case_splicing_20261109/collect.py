"""Bounded remote comparison; never fill missing predictions with zero."""
import csv
import hashlib
import json
from pathlib import Path
import numpy as np

ROOT = Path('/__vartfbridge__/work/varTFBridge/two_case_splicing_20261109')
API = ROOT.parent / 'two_case_splicing_20261107/api_audit/predictions_api_v2'
OUT = ROOT / 'collected'
OUT.mkdir(exist_ok=False)
rows, statuses = [], []
for rs, position, cls, ids, edges in [
    ('rs144204502',78187147,2,[2,3],[(78186818,78187147),(78186818,78186928)]),
    ('rs187500777',69316013,0,[0,1],[(69316014,69343826),(69319010,69343826)])]:
    base = ROOT / 'predictions' / rs
    receipt = base / 'receipt.json'
    if not receipt.exists():
        statuses.append(dict(rsid=rs,status='missing_complete_receipt',scientific_QC='not_assessed'))
        continue
    rec=json.loads(receipt.read_text())
    assert rec['status']=='complete' and len(rec['shifts'])==3
    statuses.append(dict(rsid=rs,status='complete',scientific_QC='descriptive_cross_route_comparison',receipt=rec))
    for shift in [-128,0,128]:
        p=np.load(base/f'shift_{shift:+d}.npz')
        ai=API/f'{rs}_{shift:+d}'
        origin=int(p['start0'])
        for head, key, channels in [('SPLICE_SITES','sites',[cls]),('SPLICE_SITE_USAGE','usage',ids)]:
            ar=np.load(ai/f'REF_{head}.npz');aa=np.load(ai/f'ALT_{head}.npz')
            assert int(ar['start0'])==origin
            meta=json.loads(str(ar['metadata']))
            for c in channels:
                lr=float(p[f'REF_{key}'][position-origin,c]);la=float(p[f'ALT_{key}'][position-origin,c])
                rr=float(ar['values'][position-origin,c]);ra=float(aa['values'][position-origin,c])
                rows.append(dict(rsid=rs,shift=shift,endpoint=head,position0=position,track=meta[c]['name'],
                    local_REF=lr,local_ALT=la,api_REF=rr,api_ALT=ra,local_delta=la-lr,api_delta=ra-rr,
                    direction_agrees=bool(np.sign(la-lr)==np.sign(ra-rr))))
        ar=np.load(ai/'REF_SPLICE_JUNCTIONS.npz');aa=np.load(ai/'ALT_SPLICE_JUNCTIONS.npz')
        for start,end in edges:
            donor=start-1 if cls==0 else end
            acceptor=end if cls==0 else start-1
            di=np.flatnonzero(p['site_positions0'][cls]==donor)
            ac=np.flatnonzero(p['site_positions0'][cls+1]==acceptor)
            api_i=np.flatnonzero((ar['coords'][:,0]==start)&(ar['coords'][:,1]==end)&(ar['strands']==('+' if cls==0 else '-')))
            if not len(di) or not len(ac) or not len(api_i):
                statuses.append(dict(rsid=rs,shift=shift,junction=[start,end],status='missing_in_one_site_basis'))
                continue
            assert len(di)==len(ac)==len(api_i)==1
            for k,c in enumerate(ids):
                lr=float(p['REF_junctions'][di[0],ac[0],c]);la=float(p['ALT_junctions'][di[0],ac[0],c])
                rr=float(ar['values'][api_i[0],k]);ra=float(aa['values'][api_i[0],k])
                rows.append(dict(rsid=rs,shift=shift,endpoint='SPLICE_JUNCTIONS',position0=f'{start}:{end}',track=['polyA','totalRNA'][k],
                    local_REF=lr,local_ALT=la,api_REF=rr,api_ALT=ra,local_delta=la-lr,api_delta=ra-rr,
                    direction_agrees=bool(np.sign(la-lr)==np.sign(ra-rr))))
if rows:
    with (OUT/'comparison.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
(OUT/'status.json').write_text(json.dumps(dict(cases=statuses,rows=len(rows),
    interpretation='different implementations and site bases; directional cross-check, not exact reproducibility or independent biological validation',
    source_hashes={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in ROOT.glob('predictions/*/receipt.json')}),indent=2)+'\n')
print(json.dumps(dict(completed_cases=sum(x['status']=='complete' for x in statuses),expected=2,comparison_rows=len(rows))))
