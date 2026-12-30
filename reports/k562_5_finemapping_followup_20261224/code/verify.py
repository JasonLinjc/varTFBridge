import json, csv, sys, hashlib
from pathlib import Path
from collections import Counter
def read(p,sep='\t'):
    with open(p) as f:return list(csv.DictReader(f,delimiter=sep))
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def verify(p):
    data=Path(p).read_text().splitlines()
    for row in data:
        digest,name=row.split(maxsplit=1)
        assert sha(name)==digest,(p,name)
    return len(data)
verify('summary.sha256')
files=verify('complete.sha256')
cluster=verify('receipts/final_code.sha256')
for name in ('plan','rss','probe'):verify('receipts/'+name+'.sha256')
obs=Path('receipts/final_observed').read_text().strip()
jobs=read('receipts/final_jobs.psv','|')
assert len({r['JobID'] for r in jobs})==len(jobs)
counts=Counter(r['JobName'] for r in jobs if r['State']=='COMPLETED' and r['ExitCode']=='0:0')
assert counts==dict(fq5susie=2,fq5prep=5,fq5eig=5,fq5fm=30,fq5nat=5,fq5cut=4,fq5probe=8,fq5rss=5,fq5tab=5,fq5cs=1),counts
for r in jobs:
    r['checked_at']=obs
    r['dependency']=next((x.split('=')[1] for x in r['SubmitLine'].split() if x.startswith('--dependency=')),'NA')
with open('jobs.tsv','x') as f:
    writer=csv.DictWriter(f,fieldnames=list(jobs[0]),delimiter='\t',lineterminator='\n')
    writer.writeheader();writer.writerows(jobs)
def load(p):return json.loads(Path(p).read_text())
validation=[load('results/'+x+'_validation.json') for x in ['overlay','previous']]
assert all(r['status']=='pass' and r['source_rows']==r['overlay_rows']==44 for r in validation)
assert [r['original_columns_verified'] for r in validation]==[102,229]
counts_table={p.name:len(read(p)) for p in Path('results').glob('*.tsv')}
assert counts_table['five.tsv']==5 and counts_table['finemap.tsv']==53
assert counts_table['groups.tsv']==24 and counts_table['pairs.tsv']==256 and counts_table['top5.tsv']==265
for p in Path('results').glob('*.tsv'):
    for r in read(p):
        assert None not in r and None not in r.values()
runs=read('results/finemap.tsv')
failed=[r['JobID'] for r in jobs if r['State']!='COMPLETED' or r['ExitCode']!='0:0']
res=dict(checked_at=obs,successful_jobs=counts,unsuccessful_jobs=failed,summary_files_verified=files,cluster_code_files_verified=cluster,
    expected_small_json=29,received_small_json=len(list(Path('small').glob('*.json'))),table_counts=counts_table,
    frozen_original_columns=102,prior_overlay_columns=229,retained_S2_rows=44,new_reviews=5,full_archived=15,MAC_runs=30,probe_runs=8,
    numeric_flags=[(r['anchor'],r['run'],r['status']) for r in runs if r['status']!='no_numeric_flag'],
    scientific_status='See README.md for locus-specific interpretation. No tier changes.')
assert res['received_small_json']==29
with open('collection_receipt.json','x') as f:json.dump(res,f,indent=2)
print(res)
