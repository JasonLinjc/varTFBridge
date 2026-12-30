"""Pair the same genomic start/strand on both alleles, and attach matched local peaks."""
import csv
import gzip
import math
import re
from collections import defaultdict
from pathlib import Path

def read(p):
    fn=gzip.open if str(p).endswith('.gz') else open
    with fn(p,'rt') as f:
        yield from csv.DictReader(f,delimiter='\t')
def write(p,rows):
    fn=gzip.open if str(p).endswith('.gz') else open
    with fn(p,'xt') as f:
        wr=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n');wr.writeheader();wr.writerows(rows)
def join(xs):return ';'.join(sorted(set(xs)-{''}))
B='ACGT'; comp=str.maketrans('ACGT','TGCA')
sites={r['rsid']:r for r in read('sites.tsv')}
seq={}
for name,s in zip(*[iter(Path('regions.fa').read_text().splitlines())]*2):seq[name[1:]]=s
panels=defaultdict(set);peaks=defaultdict(list);fps=defaultdict(list)
for r in read('chip_panel.tsv'):panels[r['cell']].add(r['target'])
for r in read('chip_region.tsv'):peaks[r['rsid'],r['target']].append((int(r['start0']),int(r['end0']),r['accession']))
for r in read('footprints_region.tsv'):fps[r['rsid']].append((int(r['start0']),int(r['end0'])))
reference=Path('jaspar.meme').resolve().parent
meta=defaultdict(set)
for r in read(reference/'ultimate_metadata_table_CORE.tsv'):meta[r['matrix_id']].add(r['species'])
public={};aliases=defaultdict(set)
for r in read('masterlist.tsv'):
    u=r['curated:uniprot_id']
    if not u.endswith('_HUMAN'):continue
    g=r['auto:gene_symbol'];public[u[:-6]]=g
    for a in re.split(r'[,;|\s]+',r['auto:gene_synonyms']):
        if a:aliases[a].add(g)
symbols=set(public.values())
def panel_names(cell,gene):
    return [t for t in panels[cell] if t==gene or (t not in symbols and aliases.get(t)=={gene})]
matrices={}
for lib in ['hoco','jaspar']:
    for b in Path(lib+'.meme').read_text().split('\nMOTIF ')[1:]:
        title,header,*lines=b.splitlines();m,*name=title.split()
        w=int(re.search(r'w=\s*(\d+)',header)[1]);n=float(re.search(r'nsites=\s*(\S+)',header)[1])
        nums=[list(map(float,line.split())) for line in lines[:w]]
        weights=[[math.log2(4*(n*v+.5)/(n*sum(row)+2)) for v in row] for row in nums]
        g=public[m.split('.')[0]] if lib=='hoco' else ' '.join(name)
        matrices[m]=(lib,w,g,weights,max(max(row)-min(row) for row in weights),sum(max(row) for row in weights))
# Original JASPAR scoring employed the count matrix, not rounded MEME probabilities.
for block in (reference/'JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt').read_text().split('>')[1:]:
    first,*lines=block.splitlines();m=first.split()[0]; counts={l[0]:[float(v) for v in re.findall(r'[\d.]+',l[1:])] for l in lines if l.strip()}
    rows=list(zip(*(counts[x] for x in B)));wt=[[math.log2(4*(v+.5)/(sum(row)+2)) for v in row] for row in rows]
    matrices[m]=(*matrices[m][:3],wt,max(max(r)-min(r) for r in wt),sum(max(r) for r in wt))
floor={}
for w in range(4,11):
    for h in read('four_complete.tsv.gz' if w==4 else f'floor{w}.tsv.gz'):
        m=h['motif_id'];p=float(h['p-value'])
        if m in matrices:floor[m]=min(p,floor.get(m,1))
assert set(floor)=={m for m,(l,w,*_) in matrices.items() if l=='jaspar' and w<=10}
write('jaspar_profile_floors.tsv',[dict(profile=m,TF=matrices[m][2],width=matrices[m][1],minimum_FIMO_P=p,threshold_attainable=p<=1e-5,
    species=join(meta[m]),n_words=4**matrices[m][1]) for m,p in sorted(floor.items())])
def calls(lib,stage):
    grouped=defaultdict(dict)
    for h in read(f'{lib}.{stage}.tsv.gz'):
        if not h['sequence_name']:continue
        v,al=h['sequence_name'].split('_')
        offset=1001 if stage=='regions' else 41
        # inclusive genomic coordinates relative to variant base
        a,b=int(h['start'])-offset,int(h['stop'])-offset
        if stage=='central' and not a<=0<=b:continue
        grouped[v,h['motif_id'],a,b,h['strand']][al]=float(h['p-value'])
    return grouped
direct=[];near=[];short=[]
for lib in ['hoco','jaspar']:
    center=calls(lib,'central');region=calls(lib,'regions')
    for key,pvalues in {**center,**region}.items():
        v,m,a,b,strand=key; s=sites[v];cell=s['cell'];p=int(s['pos'])
        cross=a<=0<=b; strict=key in region
        if not strict and (m not in floor or floor[m]<=1e-5):continue
        if cross:pvalues=center.get(key,pvalues)
        lib,w,g,weights,maxrange,consensus=matrices[m]
        if w!=b-a+1:raise ValueError(m)
        lo=p+a-1;hi=p+b
        fp_a,fp_b=map(int,s['footprint0'].split('-'))
        inside=fp_a<=lo and hi<=fp_b
        cover=lo<fp_b and hi>fp_a
        location='contained' if inside else 'boundary' if cover else 'outside'
        names=panel_names(cell,g) if lib=='hoco' else [g] if g in panels[cell] else []
        match=[(t,f) for t in names for x,y,f in peaks[v,t] if x<=lo and hi<=y]
        dat=dict(rsid=v,cell=cell,chrom=s['chrom'],library=lib,profile=m,TF=g,species='human_TF_mapping' if lib=='hoco' else join(meta[m]),
            start1=lo+1,end1=hi,strand=strand,snp_spanning=cross,distance_bp=0 if cross else min(abs(a),abs(b)),
            target_footprint=location,any_raw_FP_contains=any(x<=lo and hi<=y for x,y in fps[v]),REF_FIMO_P=pvalues.get('REF',''),ALT_FIMO_P=pvalues.get('ALT',''),
            cognate_ChIP_assayed=bool(names),cognate_ChIP=join(t for t,f in match),ChIP_files=join(f for t,f in match))
        if not cross:
            assert set(pvalues)=={'REF','ALT'} and pvalues['REF']==pvalues['ALT']
            near.append(dat);continue
        scores=[];strings=[]
        for al in ['REF','ALT']:
            st=seq[v+'_'+al][1000+a:1001+b]
            if strand=='-':st=st.translate(comp)[::-1]
            scores.append(sum(row[B.index(c)] for row,c in zip(weights,st)));strings.append(st)
        change=scores[1]-scores[0];mod=change/maxrange; strength=max(scores)/consensus
        dat.update(REF_seq=strings[0],ALT_seq=strings[1],delta_bits=change,normalized_delta=mod,better_over_consensus=strength,
                   passes_delta_strength=abs(mod)>=.1 and strength>=.5)
        if strict:direct.append(dat)
        elif inside and dat['passes_delta_strength'] and min(pvalues.values())<=floor[m]*1.000001:
            short.append(dict(**dat,profile_minimum_FIMO_P=floor[m]))
write('spanning_FIMO_hits.tsv',direct);write('nearby_FIMO_hits.tsv.gz',near)
if short:write('short_at_floor_exploratory.tsv',short)
print('direct,nearby,short',len(direct),len(near),len(short))
