"""Reference CDS consequence audit, without inferring clinical pathogenicity."""
import json
from pathlib import Path
from collections import defaultdict
from pyfaidx import Fasta
from Bio.Seq import Seq
from gtf_features import gtf_record
from run_motif_perturbation_pilot import reverse_complement

R=Path('/__vartfbridge__/work/varTFBridge/rs207_pair_ai_constructs_20261102')
G=Path('/__vartfbridge__/shared/databases/gencode/v49_hg38/gencode.v49.annotation.gtf')
cds=defaultdict(list)
with G.open('rb') as f:
    for raw in f:
        if not raw.startswith(b'chr19\t') or b'\tCDS\t' not in raw or b'gene_name "KLF1"' not in raw:continue
        a=raw.decode().rstrip().split('\t');rec=gtf_record(a);rec['phase']=int(a[7]);cds[rec['transcript_id']].append(rec)
fa=Fasta('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa',as_raw=True,sequence_always_upper=True)
rows=[];pos=12885685
for tx,features in cds.items():
    if not any(f['start0']<=pos<f['end0'] for f in features):continue
    strand=features[0]['strand'];features.sort(key=lambda f:f['start0'],reverse=strand=='-')
    parts=[];index=None;offset=0
    for f in features:
        s=fa['chr19'][f['start0']:f['end0']]
        if strand=='-':s=reverse_complement(s)
        if f['start0']<=pos<f['end0']:index=offset+(pos-f['start0'] if strand=='+' else f['end0']-1-pos)
        offset+=len(s);parts.append(s)
    full=''.join(parts);phase=features[0]['phase'];full=full[phase:];index-=phase
    ref,alt=('A','G') if strand=='+' else ('T','C')
    assert full[index]==ref
    codon_start=index//3*3;old=full[codon_start:codon_start+3];new=old[:index%3]+alt+old[index%3+1:]
    a,b=str(Seq(old).translate()),str(Seq(new).translate())
    rows.append(dict(transcript=tx,strand=strand,tags=features[0]['tags'],CDS_length=len(full),first_phase=phase,
                     coding_position1=index+1,protein_position1=index//3+1,reference_codon=old,alternate_codon=new,
                     reference_aa=a,alternate_aa=b,consequence='synonymous_variant' if a==b else 'missense_variant' if b!='*' else 'stop_gained',
                     CDS_features=features))
assert rows
(R/'construct_audit/KLF1_coding_consequence.json').write_text(json.dumps(dict(variant='19:12885686:A>G',source=str(G),reference_only=True,transcripts=rows),indent=2)+'\n')
print(json.dumps([{k:v for k,v in r.items() if k!='CDS_features'} for r in rows]))
