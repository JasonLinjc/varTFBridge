"""Prepare exact-allele regions and the frozen ChIP/FOODIE intervals within 1 kb."""
import csv
import subprocess
import sys
import tempfile
from pathlib import Path
root=Path(__file__).resolve().parents[2]
out=root/'reports/foodie23_hocomoco_jaspar_20261120'
proxy='--proxy' in sys.argv
if proxy:
    out=out/'proxy_check'
    out.mkdir(exist_ok=True)
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def save(name,head,rows):
    with (out/name).open('x') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(head);w.writerows(rows)
cand=read(root/'reports/foodie24_manuscript_selection_20261120/candidate_selection.tsv')
prior={(r['rsid'],r['cell']):r for r in read(root/'reports/foodie24_ld_competitors_20261120/annotation.tsv')}
sites=[prior[r['rsid'],r['cell']] for r in cand]
if proxy:
    sites=[prior['rs4783186','K562']]
else:
    assert len(sites)==24
co=[]
with (out/'regions.fa').open('x') as f,(out/'central.fa').open('x') as fc:
    for s in sites:
        p=int(s['pos']);c=s['chrom'];v=s['rsid']
        seq=''.join(subprocess.check_output(['samtools','faidx',str(root/'data/reference/hg38.fa'),f'{c}:{p-1000}-{p+1000}'],text=True).splitlines()[1:]).upper()
        assert seq[1000]==s['ref'] and set(seq)<=set('ACGT') and len(seq)==2001
        for al,b in [('REF',s['ref']),('ALT',s['alt'])]:
            hap=seq[:1000]+b+seq[1001:]
            print('>'+v+'_'+al,hap,sep='\n',file=f);print('>'+v+'_'+al,hap[960:1041],sep='\n',file=fc)
        co.append([v,c,p,s['ref'],s['alt'],s['cell'],s['key'],s['FP_interval']])
save('sites.tsv','rsid chrom pos ref alt cell key footprint0'.split(),co)
peaks=[];fps=[];assayed=[]
for cell in sorted({s['cell'] for s in sites}):
    chip=root/f'data/TF_ChIP/ENCODE_{cell}_TF_ChIP_current_20260907_GRCh38'
    for r in read(chip/'manifest.tsv'):assayed.append([cell,r['target'],r['experiment'],r['file_accession']])
    with tempfile.NamedTemporaryFile('w',suffix='.bed') as bed:
        for s in sites:
            if s['cell']==cell:
                p=int(s['pos']);print(s['chrom'],p-1001,p+1000,s['rsid'],sep='\t',file=bed)
        bed.flush()
        for path,dest in [(next(chip.glob('*.peaks.bed.gz')),peaks),(root/f'data/FOODIE_latest_260818/PanCell21_NDR_FP/footprints/{cell}_NDR_Called_Footprints.bed',fps)]:
            data=subprocess.check_output(['bedtools','intersect','-wa','-wb','-a',str(path),'-b',bed.name],text=True)
            for l in data.splitlines():
                a=l.split('\t');dest.append([a[-1],cell]+a[:7 if dest is peaks else 3])
save('chip_region.tsv','rsid cell chrom start0 end0 target experiment accession output'.split(),peaks)
save('footprints_region.tsv','rsid cell chrom start0 end0'.split(),fps)
save('chip_panel.tsv','cell target experiment accession'.split(),assayed)
