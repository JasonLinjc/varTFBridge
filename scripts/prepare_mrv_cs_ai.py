"""Prepare the four MRV alleles for the frozen K562 six-readout scorers."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil

PROJECT = Path('/__vartfbridge__/work/varTFBridge')
ROOT = PROJECT/'cs_member_review_20261104'
OLD = PROJECT/'dnase4_same_ai_20261026'
FASTA = Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')
LOCUS = PROJECT.parent/'erythroid14_regenie_clump_finemap_hg38_20260919/traits/MRV/loci/MRVclump_chr14_22762071_23853870'
IDS = {'rs10133795','rs2295124','rs8004215','rs8022680'}


def main():
    for name in ['workflow','metadata','inputs','outputs']:
        (ROOT/name).mkdir()
    for name in ['score.py','run.sh','run_model.sh']:
        shutil.copy2(OLD/'workflow'/name,ROOT/'workflow'/name)
    shutil.copy2(OLD/'metadata/scorer.sha256',ROOT/'metadata/scorer.sha256')
    (ROOT/'models').symlink_to(OLD/'models',target_is_directory=True)
    with (LOCUS/'summary.tsv').open() as f:
        variants=[r for r in csv.DictReader(f,delimiter='\t') if r['rsid'] in IDS]
    assert len(variants)==4 and all(r['chromosome']=='14' for r in variants)
    idx=next(row.split() for row in Path(str(FASTA)+'.fai').read_text().splitlines() if row.startswith('chr14\t'))
    offset,bases,width=map(int,idx[2:5])
    records=[]
    with FASTA.open('rb') as f:
        for v in variants:
            pos=int(v['position'])
            start=pos-1-1057
            f.seek(offset+start//bases*width+start%bases)
            seq=f.read(2200).replace(b'\n',b'').replace(b'\r',b'')[:2114].decode().upper()
            ref=seq[1057]
            assert len(seq)==2114 and set(seq)<=set('ACGT') and ref in [v['allele1'],v['allele2']]
            alt=v['allele2'] if v['allele1']==ref else v['allele1']
            key=f"14:{pos}:{ref}>{alt}"
            def pair(length,shift):
                i=length//2+shift
                fragment=seq[1057-i:1057-i+length]
                assert fragment[i]==ref and len(fragment)==length
                edited=fragment[:i]+alt+fragment[i+1:]
                return dict(ref=fragment,alt=edited,offset=i,ref_sha256=hashlib.sha256(fragment.encode()).hexdigest(),alt_sha256=hashlib.sha256(edited.encode()).hexdigest())
            records.append(dict(candidate_key=key,edit_id=key+'__edit1',match_key=key,gwfm_ids=v['rsid'],interpretation='resolved',ref=ref,alt=alt,long=pair(2114,0),short={str(s):pair(200,s) for s in [0,-20,20]}))
    with gzip.open(ROOT/'inputs/sequences.json.gz','wt') as f:
        json.dump(records,f)
    print([(r['gwfm_ids'],r['match_key']) for r in records])


if __name__=='__main__':
    main()
