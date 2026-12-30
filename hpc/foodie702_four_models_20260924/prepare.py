#!/usr/bin/env python3
"""Freeze the 702 FOODIE candidates and reference-checked model inputs on HPC."""
import csv
import gzip
import hashlib
import json
import shutil
import sys
import tempfile
from pathlib import Path

import pandas as pd
import pysam

ROOT = Path(sys.argv[1])
SOURCE = ROOT.parent/'regenie_gtex_genomewide_20260921'
sys.path.insert(0, str(SOURCE/'workflow'))
from common import FASTA, normalize_variants, sha256


def pair(fasta, chrom, pos, ref, alt, length, shift=0):
    offset = length//2 + shift
    start = pos-1-offset
    seq = fasta.fetch('chr'+chrom, start, start+length+max(0,len(ref)-len(alt))).upper()
    assert seq[offset:offset+len(ref)] == ref
    reference = seq[:length]
    alternate = (seq[:offset]+alt+seq[offset+len(ref):])[:length]
    assert len(reference)==len(alternate)==length
    assert set(reference+alternate)<=set('ACGT'), (chrom,pos,'ambiguous context')
    return dict(ref=reference,alt=alternate,offset=offset,
                ref_sha256=hashlib.sha256(reference.encode()).hexdigest(),
                alt_sha256=hashlib.sha256(alternate.encode()).hexdigest())


def main():
    for directory in ['inputs','outputs','metadata','logs','models']:
        (ROOT/directory).mkdir(parents=True,exist_ok=True)
    source = SOURCE/'metadata/candidates.tsv'
    shutil.copy2(source,ROOT/'inputs/candidates.tsv')
    candidates=list(csv.DictReader(source.open(),delimiter='\t'))
    assert len(candidates)==702
    edits=[]
    for candidate in candidates:
        if candidate['match_key']:
            keys=[candidate['match_key']]
            interpretation='resolved'
        else:
            chrom,pos,alleles=candidate['variant_key'].split(':')
            a,b=alleles.split('/')
            frame=pd.DataFrame([dict(chrom=chrom,pos=int(pos),ref=r,alt=t) for r,t in [(a,b),(b,a)]])
            with tempfile.TemporaryDirectory(dir=ROOT/'inputs') as work:
                normalized,rejected=normalize_variants(frame,Path(work))
            assert len(rejected)==0 and len(normalized)==2
            keys=normalized.key.tolist()
            interpretation='alternative_edit_direction_unresolved'
        for i,key in enumerate(keys):
            chrom,pos,alleles=key.split(':')
            ref,alt=alleles.split('>')
            edits.append(dict(candidate_key=candidate['variant_key'],edit_id=candidate['variant_key']+f'__edit{i+1}',
                match_key=key,chrom=chrom,pos=int(pos),ref=ref,alt=alt,gwfm_ids=candidate['gwfm_ids'],
                interpretation=interpretation,foodie_id=candidate['foodie_id'],max_pip=candidate['max_pip']))
    assert len(edits)==703 and len({r['candidate_key'] for r in edits})==702
    fasta=pysam.FastaFile(str(FASTA))
    sequences=[]
    for row in edits:
        sequence=dict(row)
        sequence['long']=pair(fasta,row['chrom'],row['pos'],row['ref'],row['alt'],2114)
        sequence['short']={str(shift):pair(fasta,row['chrom'],row['pos'],row['ref'],row['alt'],200,shift)
                           for shift in [0,-20,20]}
        sequences.append(sequence)
    fasta.close()
    with gzip.open(ROOT/'inputs/sequences.json.gz','wt') as handle:
        json.dump(sequences,handle)
    with (ROOT/'inputs/edits.tsv').open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(edits[0]),delimiter='\t')
        writer.writeheader();writer.writerows(edits)
    manifest=dict(candidates=702,resolved_candidates=701,alternative_edit_candidates=1,edits=len(edits),
        source=str(source),source_sha256=sha256(source),reference=str(FASTA),
        sequences_sha256=sha256(ROOT/'inputs/sequences.json.gz'),
        short_context='200bp inserts; primary variant index100, sensitivity index80/120; fixed native model vector flanks',
        long_context='2114bp genomic sequences; REF anchor index1057; indels applied then right-trimmed/refilled to fixed length',
        orientation='Forward primary, reverse complement sensitivity; no inferred allele direction for ambiguous repeat',
        models=['chrombpnet','cherimoya','legnet','malinois'])
    (ROOT/'metadata/input_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(manifest,indent=2),flush=True)


if __name__=='__main__': main()
