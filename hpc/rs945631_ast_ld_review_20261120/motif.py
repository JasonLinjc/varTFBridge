"""Matched SNP-spanning REF and ALT PWM scores, independent of footprint overlap."""
import csv
import gzip
import sys
import subprocess
from pathlib import Path
import numpy as np

out=Path(__file__).resolve().parent
root=out.parent
prev=root/'rs13066793_rs548069293_liver_followup_20261113'
sys.path.insert(0,str(prev))
from helpers import chr_sequence
from run_motif_perturbation_pilot import load_pwms
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
variants={x['rsid']:x for x in read(out/'genetics.tsv')}
fp={r['rsid']:(int(r['start0']),int(r['end0'])) for r in read(out/'footprints.tsv')}
db=root.parents[1]/'TFBS_calling_benchmarking/JASPAR2026'
base='JASPAR2026_CORE_vertebrates_non-redundant_pfms'
pfm=db/(base+'_jaspar.txt')
names=dict(line[1:].split(maxsplit=1) for line in pfm.read_text().splitlines() if line.startswith('>'))
pwms=load_pwms(pfm,names)
padd=max(len(x) for x in pwms.values())-1
refs={}
with (out/'alleles.fa').open('x') as f:
    for v,r in variants.items():
        i=int(r['pos'])-1
        seq=chr_sequence(r['chrom'],i-padd,i+padd+1)
        assert seq[padd]==r['ref']
        refs[v]=seq
        print('>'+v+'_R',seq,'>'+v+'_A',seq[:padd]+r['alt']+seq[padd+1:],sep='\n',file=f)
with (out/'fimo.tsv').open('x') as f:
    subprocess.run(['bash',str(prev/'fimo_container.sh'),'--text','--thresh','0.01',str(db/(base+'_meme.txt')),str(out/'alleles.fa')],check=True,stdout=f)
hits={}
for r in read(out/'fimo.tsv'):
    if not r.get('sequence_name'):continue
    v,al=r['sequence_name'].split('_');a,b=int(r['start'])-1,int(r['stop'])
    if a<=padd<b:
        hits.setdefault((v,a,b,r['strand'],r['motif_id']),{})[al]=float(r['p-value'])
cols='rsid TF profile strand start0 end0 scope ref_bits alt_bits delta_bits modulation ref_P alt_P min_P pass_strict'.split()
with (out/'motif_hits.tsv').open('x') as f:
    w=csv.DictWriter(f,cols,delimiter='\t',lineterminator='\n');w.writeheader()
    for (v,a,b,strand,m),p in sorted(hits.items()):
        pos=int(variants[v]['pos'])-1
        start,end=pos-padd+a,pos-padd+b
        mat=pwms[m] if strand=='+' else pwms[m][::-1,::-1]
        seq=refs[v][a:b]
        before=sum(mat[j,'ACGT'.index(c)] for j,c in enumerate(seq))
        idx=padd-a
        delta=mat[idx,'ACGT'.index(variants[v]['alt'])]-mat[idx,'ACGT'.index(variants[v]['ref'])]
        modulation=delta/np.ptp(mat,axis=1).max()
        if abs(modulation)<.1 or max(before,before+delta)<.5*mat.max(axis=1).sum():continue
        pv=min(p.values())
        scope='outside_raw_FP' if v not in fp else 'raw' if fp[v][0]<=start and end<=fp[v][1] else 'cross_boundary'
        w.writerow(dict(rsid=v,TF=names[m],profile=m,strand=strand,start0=start,end0=end,scope=scope,
                     ref_bits=before,alt_bits=before+delta,delta_bits=delta,modulation=modulation,
                     ref_P=p.get('R'),alt_P=p.get('A'),min_P=pv,pass_strict=pv<=1e-5))
with gzip.open(root/'foodie_three_cell_20261020/resources_v2/input/ENCFF775WBY.bed.gz','rt') as f,(out/'direct_links.tsv').open('x') as g:
    w=csv.writer(g,delimiter='\t'); w.writerow(['rsid','gene','id','score','start0','end0'])
    for r in csv.DictReader(f,delimiter='\t'):
        if r['#chr']!='chr1':continue
        for v,s in variants.items():
            if int(r['start'])<=int(s['pos'])-1<int(r['end']):
                w.writerow([v,r['TargetGene'],r['TargetGeneEnsemblID'],r['Score'],r['start'],r['end']])
print('profiles',len(names),'flank_bp',padd)
