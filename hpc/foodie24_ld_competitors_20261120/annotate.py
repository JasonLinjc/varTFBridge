"""Uniform SNP-spanning JASPAR scan, direct DNase-only links and coding alternatives."""
from bisect import bisect_left
from collections import defaultdict
import csv,gzip,sys,subprocess,re
from pathlib import Path
import numpy as np
from extract import read,write
D=Path(__file__).resolve().parent
R=D.parent
prior=R/'rs13066793_rs548069293_liver_followup_20261113'
sys.path.insert(0,str(prior))
from helpers import chr_sequence
from run_motif_perturbation_pilot import load_pwms

sites=read(D/'variant_cells.tsv');vs={r['key']:r for r in sites}
fp=defaultdict(list);chip=defaultdict(set);links=defaultdict(set);features=defaultdict(set)
for r in read(D/'footprints.tsv'):fp[r['key'],r['cell']].append((int(r['start0']),int(r['end0'])))
for r in read(D/'peaks.tsv'):chip[r['key'],r['cell']].add(r['TF'])
db=R.parents[1]/'TFBS_calling_benchmarking/JASPAR2026'
prefix='JASPAR2026_CORE_vertebrates_non-redundant_pfms'
pfm=db/(prefix+'_jaspar.txt')
names=dict(l[1:].split(maxsplit=1) for l in pfm.read_text().splitlines() if l.startswith('>'))
pwms=load_pwms(pfm,names);pad=max(len(x) for x in pwms.values())-1
keys=sorted(vs);seqs={}
with (D/'alleles.fa').open('x') as f:
    for j,v in enumerate(keys):
        r=vs[v];i=int(r['pos'])-1
        if r['seq_QC']!='True':continue
        s=chr_sequence(r['chrom'],i-pad,i+pad+1)
        assert s[pad]==r['ref']
        if set(s)-set('ACGT'):continue
        seqs[v]=s
        print(f'>{j}_R',s,f'>{j}_A',s[:pad]+r['alt']+s[pad+1:],sep='\n',file=f)
with (D/'fimo.tsv').open('x') as f:
    subprocess.run(['bash',str(prior/'fimo_container.sh'),'--text','--thresh','0.0000101',str(db/(prefix+'_meme.txt')),str(D/'alleles.fa')],check=True,stdout=f)
calls=defaultdict(dict);hits=defaultdict(list)
for r in read(D/'fimo.tsv'):
    if not r.get('sequence_name') or float(r['p-value'])>1e-5:continue
    j,al=r['sequence_name'].split('_');a,b=int(r['start'])-1,int(r['stop'])
    if a<=pad<b:calls[keys[int(j)],a,b,r['strand'],r['motif_id']][al]=r['p-value']
for (v,a,b,strand,m),p in calls.items():
    mat=pwms[m] if strand=='+' else pwms[m][::-1,::-1]
    s=seqs[v][a:b];idx=pad-a
    before=sum(mat[k,'ACGT'.index(c)] for k,c in enumerate(s))
    delta=mat[idx,'ACGT'.index(vs[v]['alt'])]-mat[idx,'ACGT'.index(vs[v]['ref'])]
    modulation=delta/np.ptp(mat,axis=1).max()
    if abs(modulation)<.1 or max(before,before+delta)<.5*mat.max(axis=1).sum():continue
    left=int(vs[v]['pos'])-1-pad
    hits[v].append(dict(TF=names[m],profile=m,start0=left+a,end0=left+b,strand=strand,delta_bits=delta,modulation=modulation,REF_P=p.get('R'),ALT_P=p.get('A')))
pos=defaultdict(list)
for v,r in vs.items():pos[r['chrom']].append((int(r['pos'])-1,v))
for arr in pos.values():arr.sort()
def overlap(c,a,b):
    arr=pos[c]
    return [v for _,v in arr[bisect_left(arr,(a,'')):bisect_left(arr,(b,''))]]
for c,acc in [('HepG2','ENCFF775WBY'),('K562','ENCFF976OKL'),('GM12878','ENCFF978BWG')]:
    with gzip.open(R/f'foodie_three_cell_20261020/resources_v2/input/{acc}.bed.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            for v in overlap(r['#chr'],int(r['start']),int(r['end'])):
                links[v,c].add((r['TargetGene'],r['TargetGeneEnsemblID'],float(r['Score']),acc,r['start'],r['end']))
with (R.parents[1]/'databases/gencode/v49_hg38/gencode.v49.annotation.gtf').open() as f:
    for line in f:
        if line.startswith('#'):continue
        c,_,feat,a,b,_,_,_,attr=line.split('\t',8)
        if feat not in ('CDS','UTR','start_codon','stop_codon'):continue
        for v in overlap(c,int(a)-1,int(b)):
            features[v,'UTR' if feat=='UTR' else 'CDS'].add(re.search(r'gene_name "([^"]+)"',attr)[1])
def join(items):return ';'.join(sorted(set(items)))
rows=[];motifs=[];genes=[]
for r in sites:
    v,c=r['key'],r['cell'];p=fp[v,c]
    raw=set();edge=set();outside=set()
    for h in hits[v]:
        scope='raw' if any(a<=h['start0'] and h['end0']<=b for a,b in p) else 'boundary' if p else 'outside'
        {'raw':raw,'boundary':edge,'outside':outside}[scope].add(h['TF'])
        motifs.append(dict(key=v,cell=c,scope=scope,**h))
    for name,gid,score,acc,a,b in sorted(links[v,c]):genes.append(dict(key=v,cell=c,gene=name,gene_id=gid,score=score,accession=acc,start0=a,end0=b))
    rows.append(dict(**r,raw_FP=bool(p),FP_interval=join(f'{a}-{b}' for a,b in p),chip_n=len(chip[v,c]),chip_targets=join(chip[v,c]),motif_assessed=v in seqs,
        raw_motif_TFs=join(raw),boundary_motif_TFs=join(edge),outside_motif_TFs=join(outside),motif_and_cognate_ChIP=join(t for t in raw if t in chip[v,c]),
        direct_genes=join(x[0] for x in links[v,c]),CDS_genes=join(features[v,'CDS']),UTR_genes=join(features[v,'UTR'])))
write(D/'annotation.tsv',rows)
if motifs:write(D/'strict_motif_sites.tsv',motifs)
if genes:write(D/'direct_gene_links.tsv',genes)
print(len(rows),len(seqs),len(motifs))
