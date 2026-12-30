#!/usr/bin/env python3
"""Shared, reference-validated variant normalization for the HPC scan."""
import hashlib
import json
import re
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import pysam.bcftools

FASTA = Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')
PYTHON = '/__vartfbridge__/shared/software/Miniconda3/bin/python'
RSCRIPT = '/__vartfbridge__/shared/software/Miniconda3/bin/Rscript'
TABIX = '/__vartfbridge__/shared/software/Miniconda3/bin/tabix'
SLURM = '/__vartfbridge__/slurm'
TRAITS = ['HC','HLDRC','HLSRP','HP','IRF','MCH','MCHC','MCV','MRV','MSCV','RBC','RBCDW','RC','RP']
TISSUES = ['Whole_Blood','Spleen']


def save_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, default=str)+'\n')


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(8*1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


@lru_cache(maxsize=2)
def chromosome_sequence(chrom):
    with pysam.FastaFile(str(FASTA)) as fasta:
        return np.frombuffer(fasta.fetch('chr'+str(chrom)).upper().encode(), dtype=np.uint8)


def normalize_variants(frame, work):
    """Normalize all rows, preserving aliases for later association-level QC."""
    frame = frame.copy().reset_index(drop=True)
    frame['chrom'] = frame.chrom.astype(str).str.removeprefix('chr').replace({'23':'X','24':'Y','26':'M','MT':'M'})
    frame['ref'] = frame.ref.str.upper()
    frame['alt'] = frame.alt.str.upper()
    sequence = frame.ref.str.fullmatch('[ACGT]+') & frame.alt.str.fullmatch('[ACGT]+') & frame.ref.ne(frame.alt)
    good = np.zeros(len(frame), dtype=bool)
    fasta = pysam.FastaFile(str(FASTA))
    for chrom, group in frame.loc[sequence].groupby('chrom', sort=False):
        if 'chr'+chrom not in fasta.references:
            continue
        snvs = group.loc[group.ref.str.len().eq(1) & group.alt.str.len().eq(1)]
        if len(snvs):
            bases = chromosome_sequence(chrom)
            positions = snvs.pos.to_numpy(dtype=np.int64)-1
            within = (positions >= 0) & (positions < len(bases))
            indices = snvs.index.to_numpy()[within]
            expected = np.frombuffer(''.join(snvs.ref.to_numpy()[within]).encode(), dtype=np.uint8)
            good[indices] = bases[positions[within]] == expected
        indels = group.loc[~group.index.isin(snvs.index)]
        for row in indels.itertuples():
            if row.pos > 0:
                good[row.Index] = fasta.fetch('chr'+chrom,int(row.pos)-1,int(row.pos)-1+len(row.ref)).upper() == row.ref
    rejected = frame.loc[~good].copy()
    valid = frame.loc[good].copy()
    valid['key'] = valid.chrom+':'+valid.pos.astype(str)+':'+valid.ref+'>'+valid.alt
    valid['normalized_pos'] = valid.pos.astype(np.int64)
    indels = valid.loc[valid.ref.str.len().ne(1) | valid.alt.str.len().ne(1)]
    if len(indels):
        work.mkdir(parents=True, exist_ok=True)
        vcf = work/'indels.vcf'
        with vcf.open('w') as handle:
            handle.write('##fileformat=VCFv4.2\n')
            for chrom in sorted(indels.chrom.unique()):
                handle.write(f'##contig=<ID=chr{chrom},length={fasta.get_reference_length("chr"+chrom)}>\n')
            handle.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
            for row in indels.itertuples():
                handle.write(f'chr{row.chrom}\t{row.pos}\t{row.Index}\t{row.ref}\t{row.alt}\t.\tPASS\t.\n')
        output = work/'indels.normalized.vcf'
        pysam.bcftools.norm('-f',str(FASTA),'-c','e','-Ov','-o',str(output),str(vcf),catch_stdout=False)
        with output.open() as handle:
            for line in handle:
                if line.startswith('#'):
                    continue
                x = line.rstrip().split('\t')
                index = int(x[2])
                valid.loc[index,'key'] = f'{x[0].removeprefix("chr")}:{x[1]}:{x[3]}>{x[4]}'
                valid.loc[index,'normalized_pos'] = int(x[1])
    fasta.close()
    return valid, rejected
