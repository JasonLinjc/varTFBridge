"""Audit clump spans/merged boundaries and input rows on HPC."""
from pathlib import Path
from collections import defaultdict
import csv,sys,json,re,math
task=sys.argv[1]
def tab(path):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter='\t')
p=[r for r in tab(Path('code/panel.tsv')) if r['task']==task]
d=Path(p[0]['source'])
trait=d.parent.parent
source=json.loads((trait/'qc/source.json').read_text())
manifest=next(x for x in tab(trait/'manifests/all_loci.tsv') if x['locus_id']==d.name)
c=manifest['chrom']
lo,hi=int(manifest['start']),int(manifest['end'])
fit=list(tab(d/'summary.tsv'))
raw=list(tab(d/'summary.raw.tsv'))
assert len(raw)==int(manifest['n_variants_raw'])
assert set((d/'variants.extract').read_text().split())=={x['rsid'] for x in raw}
clumps=[]
with (trait/f'clumps/chr{c}.clumped').open() as f:
    header=f.readline().split()
    for line in f:
        if not line.strip():continue
        row=dict(zip(header,line.split()))
        ids=[row['SNP']]
        if row['SP2']!='NONE':ids.extend(re.sub(r'\(\d+\)$','',t) for t in row['SP2'].split(','))
        clumps.append(ids)
want=set().union(*clumps)
position={}
regional=set()
for line in (trait/f'loci/native_hg38_chr{c}_sourceall/summary.raw.tsv').open():
    if line.startswith('rsid\t'):continue
    t,_,pos,_=line.split('\t',3)
    if t in want:position[t]=int(pos)
    if lo<=int(pos)<=hi:regional.add(t)
assert regional=={r['rsid'] for r in raw}
spans=[]
for ids in clumps:
    coord=[position[x] for x in ids]
    spans.append([max(1,min(coord)-500000),max(coord)+500000,ids])
merged=[]
for left,right,ids in sorted(spans):
    if merged and left<=merged[-1][1]:
        merged[-1][1]=max(merged[-1][1],right)
        merged[-1][2].append(ids)
    else:merged.append([left,right,[ids]])
(matched,)= [group for left,right,group in merged if left==lo and right==hi]
ref={r['rsid']:r for r in raw}
for r in fit:
    x=ref[r['rsid']]
    assert all(x[k]==r[k] for k in ('position','allele1','allele2'))
    assert all(math.isclose(float(r[k]),float(x[k]),rel_tol=1e-8,abs_tol=1e-14) for k in ('beta','se','n','z'))
ids=[x['rsid'] for x in p]
if 'rs649540' in ids:ids.append('rs563995')
if 'rs187500777' in ids:ids.append('rs182898363')
lookup=defaultdict(list)
with (trait/f'raw/chr{c}.tsv').open() as f:
    keys=f.readline().rstrip().split('\t')
    positions={ref[x]['position'] for x in ids}
    for l in f:
        if l.split('\t',2)[1] in positions:
            rawrow=dict(zip(keys,l.rstrip().split('\t')))
            lookup[rawrow['GENPOS']].append(rawrow)
out=[]
for t in ids:
    x=ref[t]
    rows=[v for v in lookup[x['position']] if (v['ALLELE0'],v['ALLELE1'])==(x['source_allele0'],x['source_allele1'])]
    assert len(rows)==1,(t,len(rows))
    b=rows[0]
    for k,u in [('N','n'),('BETA','source_beta'),('SE','se'),('INFO','info')]:
        assert math.isclose(float(b[k]),float(x[u]),rel_tol=1e-7,abs_tol=1e-12),(t,k,b[k],x[u])
    af=float(b['A1FREQ'])
    aligned=af if b['ALLELE1']==x['allele1'] else 1-af
    assert abs(aligned-float(x['effect_allele_frequency']))<1e-6
    assert b['TEST']=='ADD'
    out.append(dict(task=task,trait=manifest['trait'],locus_id=d.name,rsid=t,source_id=b['ID'],source_N=b['N'],source_beta=b['BETA'],source_SE=b['SE'],source_A1=b['ALLELE1'],source_AF=b['A1FREQ'],region_lead=manifest['lead_variant'],merged_clumps=len(matched),index_ids=[v[0] for v in matched],clump_role='index' if t in [v[0] for v in matched] else 'SP2' if t in set().union(*matched) else 'regional_only',n_raw=len(raw),n_fit=len(fit),source_path=source['source'],recorded_source_sha=source['sha256']))
print(d.name,len(out))
with open('small/'+task+'.source.json','x') as f:json.dump(out,f)
