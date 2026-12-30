"""Extract coding alternatives, motif-independent CRE links and the unmodified fit rows."""
import csv
import gzip
import re
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

D=Path(__file__).resolve().parent
ROOT=D.parent

def dump(name, rows, header=None):
    with (D/name).open('x') as f:
        w=csv.DictWriter(f,header or list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

sites=list(csv.DictReader((D/'raw_sites.tsv').open(),delimiter='\t'))
ids={r['id'] for r in sites}
by_chrom=defaultdict(list)
cells=defaultdict(set)
for r in sites:cells[r['id']].add(r['cell'])
for v in ids:
    c,p,_,_=v.split('_')
    by_chrom['chr'+c].append((int(p)-1,v))
for regions in by_chrom.values():regions.sort()

def overlaps(chrom,a,b):
    v=by_chrom[chrom]
    return (key for _,key in v[bisect_left(v,(a,'')):bisect_left(v,(b,''))])

features=defaultdict(set)
gtf=ROOT.parents[1]/'databases/gencode/v49_hg38/gencode.v49.annotation.gtf'
with gtf.open() as f:
    for line in f:
        if line.startswith('#'):continue
        c,_,feat,a,b,_,_,_,attrs=line.split('\t',8)
        if feat not in ('CDS','UTR','exon','start_codon','stop_codon'):continue
        for v in overlaps(c,int(a)-1,int(b)):
            name=re.search(r'gene_name "([^"]+)"',attrs)
            features[v,feat].add(name[1] if name else '?')
dump('transcript_scope.tsv',[dict(id=v,**{g:';'.join(sorted(features[v,g])) for g in ('CDS','UTR','exon','start_codon','stop_codon')}) for v in sorted(ids)])
links=[]
for cell,acc in [('HepG2','ENCFF775WBY'),('GM12878','ENCFF978BWG'),('K562','ENCFF976OKL')]:
    with gzip.open(ROOT/f'foodie_three_cell_20261020/resources_v2/input/{acc}.bed.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            for v in overlaps(r['#chr'],int(r['start']),int(r['end'])):
                if cell in cells[v]:
                    links.append(dict(id=v,cell=cell,file=acc,gene=r['TargetGene'],gene_id=r['TargetGeneEnsemblID'],score=r['Score'],
                                      chr=r['#chr'],start0=r['start'],end0=r['end'],tss=r['TargetGeneTSS']))
dump('direct_links.tsv',links)
with gzip.open(ROOT/'foodie82_finemap_cells_20261120/collection/finemap_footprint_hits.tsv.gz','rt') as f:
    fits=[r for r in csv.DictReader(f,delimiter='\t') if float(r['finemap_pip'])>=.5]
assert {r['variant_key'].replace(':','_').replace('>','_') for r in fits}==ids
dump('original_fits.tsv',fits)
