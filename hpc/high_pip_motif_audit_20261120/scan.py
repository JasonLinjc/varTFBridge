"""Rescore fixed SNP-spanning sites called by FIMO in either allele."""
import csv
import hashlib
import json
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

D = Path(__file__).resolve().parent
ROOT = D.parent
prior = ROOT / "rs13066793_rs548069293_liver_followup_20261113"
sys.path.insert(0, str(prior))
from helpers import chr_sequence
from run_motif_perturbation_pilot import load_pwms

def read(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")

def write(name, rows, fields=None):
    with (D/name).open("x") as f:
        w=csv.DictWriter(f, fields or list(rows[0]), delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

sites=list(read(D/'raw_sites.tsv'))
db=ROOT.parents[1]/'TFBS_calling_benchmarking/JASPAR2026'
prefix='JASPAR2026_CORE_vertebrates_non-redundant_pfms'
pfm=db/(prefix+'_jaspar.txt')
meme=db/(prefix+'_meme.txt')
names=dict(line[1:].split(maxsplit=1) for line in pfm.read_text().splitlines() if line.startswith('>'))
matrices=load_pwms(pfm,names)
sequences={}
with (D/'alleles.fa').open('x') as f:
    for j,r in enumerate(sites):
        chrom,pos,ref,alt=r['id'].split('_')
        pos=int(pos)-1
        a,b=int(r['start0']),int(r['end0'])
        left=a-10
        seq=chr_sequence(r['chrom'],left,b+10)
        assert a<=pos<b and seq[pos-left]==ref and set(seq)<=set('ACGT')
        sequences[j]=(seq,pos-left,ref,alt)
        print(f'>{j}_R',seq,f'>{j}_A',seq[:pos-left]+alt+seq[pos-left+1:],sep='\n',file=f)
with (D/'strict_fimo.tsv').open('x') as f:
    subprocess.run(['bash',str(prior/'fimo_container.sh'),'--text','--thresh','0.0000101',str(meme),str(D/'alleles.fa')],check=True,stdout=f)
calls=defaultdict(dict)
for r in read(D/'strict_fimo.tsv'):
    if not r.get('sequence_name') or float(r['p-value'])>1e-5:continue
    j,allele=r['sequence_name'].split('_')
    k=(int(r['start'])-1,int(r['stop']),r['motif_id'],r['strand'])
    calls[int(j)].setdefault(k,{})[allele]=r['p-value']
out=[];hits=[]
for j,s in enumerate(sites):
    seq,i,ref,alt=sequences[j]
    whole=set(); spanning=set(); raw=set(); edge=set()
    for (a,b,profile,strand),p in calls[j].items():
        inside=a>=10 and b<=len(seq)-10
        if inside and 'R' in p:whole.add(profile)
        if not a<=i<b:continue
        if inside:spanning.add(profile)
        pwm=matrices[profile]
        m=pwm if strand=='+' else pwm[::-1,::-1]
        codes=['ACGT'.index(c) for c in seq[a:b]]
        before=m[np.arange(len(m)),codes].sum()
        delta=m[i-a,'ACGT'.index(alt)]-m[i-a,'ACGT'.index(ref)]
        modulation=delta/np.ptp(pwm,axis=1).max()
        if abs(modulation)<.1 or max(before,before+delta)<.5*pwm.max(axis=1).sum():continue
        (raw if inside else edge).add(names[profile])
        start=int(s['start0'])-10
        hits.append(dict(**s,profile=profile,TF=names[profile],strand=strand,motif_start0=start+a,motif_end0=start+b,
                         fully_contained=inside,delta_bits=delta,modulation=modulation,ref_p_if_pass=p.get('R'),alt_p_if_pass=p.get('A')))
    out.append(dict(**s,raw_REF_motif_profiles=len(whole),raw_SNP_spanning_profiles_either_allele=len(spanning),
                    raw_effect_TFs=';'.join(sorted(raw)),boundary_effect_TFs=';'.join(sorted(edge)),
                    status='raw_effect' if raw else 'boundary_only' if edge else 'no_strict_effect'))
write('site_scores.tsv',out)
write('strict_effects.tsv',hits)
print('checked',len(sites),'footprints',len(names),'profiles',len(hits),'hits',flush=True)
(D/'profile_hashes.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [pfm,meme,D/'raw_sites.tsv',D/'alleles.fa']},indent=2))
