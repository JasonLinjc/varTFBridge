#!/usr/bin/env python3
"""Check complete 702 coverage accounting and phase merging on the real-data fixture."""
import argparse
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

from collect import main as collect
from common import RSCRIPT, normalize_variants, save_json


def main(root):
    test = root/'validation'
    assert (test/'success').exists()
    fixture = pd.read_csv(test/'gwas/MCV/chr17.tsv.gz',sep='\t')
    save_json(test/'gwas/MCV/qc.json',dict(trait='MCV',source='validation fixture only',counts={'fixture_rows':len(fixture)}))
    candidates = pd.read_csv(root/'metadata/candidates.tsv',sep='\t',dtype={'chrom':str})
    with tempfile.TemporaryDirectory(dir=root/'scratch',prefix='candidate_audit_') as tmp:
        normalized,rejected = normalize_variants(candidates,Path(tmp))
    rejected.to_csv(test/'candidate_reference_rejected.tsv',sep='\t',index=False)
    print(f'Candidate reference audit: {len(normalized)} valid, {len(rejected)} rejected',flush=True)
    assert len(normalized)+len(rejected)==702
    assert rejected.match_key.fillna('').eq('').all()
    assert rejected.allele_match_status.eq('unresolved_alleles').all()
    different = normalized.loc[normalized.match_key.ne(normalized.key)]
    different.to_csv(test/'candidate_normalization_differences.tsv',sep='\t',index=False)
    assert len(different)==0, 'Candidate IDs need normalization before scoring'
    candidates.to_csv(test/'metadata/candidates.tsv',sep='\t',index=False)
    for phase in ['priority','background']:
        (test/'results'/phase/'MCV_chr17/success').unlink(missing_ok=True)
        subprocess.run([RSCRIPT,str(root/'workflow/coloc.R'),str(test),'0',phase],check=True)
    collect(test,'priority')
    collect(test,'all')
    covered = pd.read_csv(test/'reports/all/foodie702_coverage.tsv',sep='\t')
    variants = pd.read_csv(test/'reports/all/all_variant_coverage/MCV_chr17.tsv.gz',sep='\t')
    assert len(covered)==702 and covered.variant_key.nunique()==702
    assert len(variants)==len(fixture)
    assert variants.key.nunique()==len(fixture)
    assert variants.tested_gene_comparisons.max()==4
    save_json(test/'collection_validation.json',dict(status='passed',foodie_candidates_ref_and_normalization_verified=len(normalized),
        explicitly_unresolved_candidates=len(rejected),
        foodie_rows_accounted=702,variant_rows_accounted=len(variants),checks=[
            'candidate keys match reference-normalized keys','missing candidate coverage retained',
            'empty background phase supported','phase coverage merged without duplicate variant rows']))
    print((test/'collection_validation.json').read_text(),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    main(p.parse_args().root)
