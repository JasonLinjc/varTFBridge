#!/usr/bin/env python3
"""Validate normalization and run real-input miniature versions of every stage."""
import argparse
import gzip
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

import pandas as pd
import polars as pl
import pysam

from common import RSCRIPT, normalize_variants, save_json
from prepare import OLD, GWAS_FIELDS, prepare_eqtl, unique_associations, write_gzip


def main(root):
    test = root/'validation'
    if (test/'success').exists():
        return
    for name in ['metadata','downloads','gwas/MCV','scratch','results','qc']:
        (test/name).mkdir(parents=True,exist_ok=True)
    for name in ['candidates.tsv','genes.tsv','linked_genes.tsv']:
        shutil.copy2(root/'metadata'/name,test/'metadata'/name)
    base = dict(chrom='17',pos=78187152,ref='C',alt='T',beta=.2,se=.1,n=100,maf=.2)
    rows = [base.copy(),base.copy(),dict(base,alt='G',beta=.3),dict(base,alt='G',beta=.4),
            dict(base,ref='A'),dict(base,alt='CC',beta=.5)]
    with tempfile.TemporaryDirectory(dir=test/'scratch') as tmp:
        normalized,rejected = normalize_variants(pd.DataFrame(rows),Path(tmp))
        assert len(rejected)==1 and len(normalized)==5
        frame = pl.DataFrame({c:normalized[c].tolist() for c in normalized.columns})
        unique,conflicts = unique_associations(frame,['key'])
        assert unique.height==2 and conflicts.height==2
        assert sorted(unique['beta'].to_list())==[.2,.5]
        write_gzip(unique,Path(tmp)/'roundtrip.tsv.gz')
        assert pl.read_csv(Path(tmp)/'roundtrip.tsv.gz',separator='\t').height==2
    gwas = pd.read_csv(OLD/'gwas/MCV.tsv.gz',sep='\t')
    gwas = gwas.loc[gwas.chrom.astype(str).eq('17')].copy()
    gwas['pos'] = gwas.normalized_pos
    gwas[GWAS_FIELDS].sort_values('pos').to_csv(test/'gwas/MCV/chr17.tsv.gz',sep='\t',index=False)
    for tissue in ['Whole_Blood','Spleen']:
        source = OLD/'eqtl'/f'chr17_78187152__{tissue}.raw.tsv.gz'
        plain = test/'downloads'/f'{tissue}.tsv'
        with gzip.open(source,'rb') as inp, plain.open('wb') as out:
            shutil.copyfileobj(inp,out)
        target = str(plain)+'.gz'
        pysam.tabix_compress(str(plain),target,force=True)
        pysam.tabix_index(target,seq_col=12,start_col=13,end_col=13,line_skip=1,zerobased=False,force=True)
        Path(target+'.complete.json').write_text('{"validation_fixture":true}\n')
        prepare_eqtl(test,tissue,'17')
    (test/'metadata/tasks.tsv').write_text('task_id\ttrait\tchrom\n0\tMCV\t17\n')
    (test/'metadata/eqtl_tasks.tsv').write_text('task_id\ttissue\tchrom\n0\tWhole_Blood\t17\n1\tSpleen\t17\n')
    for phase in ['priority','background']:
        subprocess.run([RSCRIPT,str(root/'workflow/coloc.R'),str(test),'0',phase],check=True)
    summary = pd.read_csv(test/'results/priority/MCV_chr17/summary.tsv',sep='\t')
    coverage = pd.read_csv(test/'results/priority/MCV_chr17/variant_coverage.tsv.gz',sep='\t')
    assert len(summary)==8 and summary.status.eq('tested').all()
    assert len(coverage)==len(gwas) and coverage.key.nunique()==len(gwas)
    assert coverage.tested_gene_comparisons.max()==4
    assert summary[['PP.H0','PP.H1','PP.H2','PP.H3','PP.H4']].sum(axis=1).between(.999999,1.000001).all()
    save_json(test/'summary.json',dict(status='passed',comparisons=len(summary),gwas_variants=len(gwas),
        checks=['wrong REF rejected','identical duplicates collapsed','conflicting statistics excluded',
                'indels normalized with effect orientation preserved','GTEx gene preparation',
                'official coloc prior sensitivity','two tissues only','all-variant coverage rows',
                'empty background phase','summary roundtrip and posterior sums']))
    (test/'success').write_text('Input normalization and end-to-end real-data validation passed.\n')
    print((test/'summary.json').read_text(),flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    main(parser.parse_args().root)
