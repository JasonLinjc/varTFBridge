"""Overlay measured chromatin peaks on the frozen tables, keeping each fit and cell."""
import csv
import gzip
import hashlib
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

from metadata import marks

previous=Path('../foodie24_ld_competitors_20261120')
labels=['DNase','ATAC',*marks]


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f,delimiter='\t'))


def write(path,rows):
    with open(path,'x') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def append_table(name, source, key, annotations):
    overlay=[dict(**r,**annotations[key(r)]) for r in source]
    assert all(all(r[k]==s[k] for k in s) for r,s in zip(overlay,source))
    write(name,overlay)
    return overlay


sites=read(previous/'variant_cells.tsv')
pilot=read('pilot_source.tsv')
def pilot_key(r):
    return (f"{r['chrom']}:{r['pos']}:{r['ref']}>{r['alt']}",'HepG2')
for r in pilot:
    k,cell=pilot_key(r)
    sites.append(dict(key=k,rsid=r['rsid'],cell=cell,chrom=r['chrom'],pos=r['pos'],seq_QC='True'))
assert len({(s['key'],s['cell']) for s in sites})==len(sites)==402
indels={(r['key'],r['cell']):int(r['end0']) for r in read(previous/'indel_span.tsv')}
index=defaultdict(list)
max_span=1
for s in sites:
    k=(s['key'],s['cell'])
    a=int(s['pos'])-1
    b=indels.get(k,a+1)
    assert b>=a+1
    index[s['cell'],s['chrom']].append((a,b,k))
    max_span=max(max_span,b-a)
for group in index.values():
    group.sort()
starts={g:[v[0] for v in rows] for g,rows in index.items()}
tracks=read('track_manifest.tsv')
hits=[]
file_hits=defaultdict(set)
span_hits=defaultdict(set)
panels=defaultdict(list)
for r in tracks:
    cell,label,acc=r['cell'],r['track'],r['accession']
    panels[cell,label].append(r)
    path=Path('tracks')/(acc+'.bed.gz')
    assert hashlib.md5(path.read_bytes()).hexdigest()==r['md5']
    n=0
    with gzip.open(path,'rt') as f:
        for line in f:
            chrom,left,right,*_=line.rstrip().split('\t',3)
            group=index.get((cell,chrom))
            if not group:
                continue
            a,b=int(left),int(right)
            n+=1
            coords=starts[cell,chrom]
            for pos,end,k in group[bisect_left(coords,a-max_span+1):bisect_left(coords,b)]:
                if end<=a:
                    continue
                anchor=pos>=a
                span_hits[k,label].add(acc)
                if anchor:
                    file_hits[k,label].add(acc)
                hits.append(dict(key=k[0],cell=cell,track=label,experiment=r['experiment'],accession=acc,
                                 chrom=chrom,peak_start0=a,peak_end0=b,anchor_overlap=anchor))
    assert n>0
source={r['accession']:r for r in tracks}
def status(group,ids):
    if not group:return 'not_assessed'
    if not ids:return 'no_peak'
    if all(source[i]['audit_error'] for i in ids):return 'hit_ERROR'
    if all(source[i]['audit_error'] or source[i]['audit_noncompliant'] for i in ids):return 'hit_FLAG'
    return 'hit'

annotations={}
evidence=[]
for site in sites:
    k=(site['key'],site['cell'])
    ann={}
    for label in labels:
        group=panels[k[1],label]
        ids=file_hits[k,label]
        ann[label+'_peak']=status(group,ids)
        evidence.append(dict(key=k[0],rsid=site['rsid'],cell=k[1],assay=label,anchor_status=ann[label+'_peak'],
                             n_files_hit=len(ids),n_files_tested=len(group),
                             n_experiments_hit=len({source[i]['experiment'] for i in ids}),
                             n_experiments_tested=len({r['experiment'] for r in group}),
                             hit_files=';'.join(sorted(ids)),conservative_span_status=status(group,span_hits[k,label]),
                             span_hit_files=';'.join(sorted(span_hits[k,label]))))
    ann['indel_span_additional_marks']=';'.join(label for label in labels if span_hits[k,label] and not file_hits[k,label]) if k in indels else ''
    annotations[k]=ann
write('peak_overlaps.tsv',hits)
write('variant_assay_qc.tsv',evidence)
variant_key={(r['rsid'],r['cell']):(r['key'],r['cell']) for r in sites}
for tab in ['candidate_summary','fit_summary','comparison']:
    rows=read(previous/(tab+'.tsv'))
    key=(lambda r:(r['key'],r['cell'])) if tab=='comparison' else (lambda r:variant_key[r['rsid'],r['cell']])
    append_table(tab+'.tsv',rows,key,annotations)
append_table('rs945631_pilot.tsv',pilot,pilot_key,annotations)
print('annotated',len(sites),'sites using',len(tracks),'tracks and',len(hits),'peak overlaps')
