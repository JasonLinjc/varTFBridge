"""Keep only clusters supported by a single exact-matched cell in the legacy track."""
import csv
import gzip
import subprocess
import sys
from pathlib import Path
out=Path(sys.argv[1]);src=Path(__file__).resolve().parents[2]/'data/TF_ChIP'
mapping={'A673':'A673','HCT116':'HCT116','MCF-7':'MCF7','PC-3':'PC-3','Panc1':'PANC-1'}
bed=out/'legacy_query.bed'
with bed.open('w') as f:
    for r in csv.DictReader((out/'footprints.tsv').open(),delimiter='\t'):
        if r['cell'] in mapping.values():
            print(*(r[k] for k in ('chrom','start','end','id','cell')),sep='\t',file=f)
p=subprocess.Popen(['bedtools','intersect','-a',str(src/'encRegTfbsClusteredWithCells.hg38.bed.gz'),'-b',str(bed),'-wa','-wb'],stdout=subprocess.PIPE,text=True)
hits=set()
for line in p.stdout:
    chrom,start,end,tf,score,cells,_,s,e,k,cell=line.rstrip().split('\t')
    if {mapping.get(c) for c in cells.split(',')}=={cell}:
        hits.add((k,cell,s,e,chrom,start,end,tf,'legacy_cluster','UCSC_cluster_'+cell,'single_cell_legacy_cluster'))
assert p.wait()==0
with (out/'legacy_pairs.tsv').open('w') as f:
    print((out/'peak_pairs.tsv').open().readline().strip(),file=f)
    for r in sorted(hits):print(*r,sep='\t',file=f)
with gzip.open(src/'encRegTfbsClusteredInputs.txt.gz','rt') as inp,(out/'legacy_assays.tsv').open('w') as f:
    print('cell\tTF\texperiment\tfile',file=f)
    for line in inp:
        file,_,tf,_,cell,exp,_=line.rstrip().split('\t')
        if cell in mapping:print(mapping[cell],tf,exp,file,sep='\t',file=f)
print(len(hits))
