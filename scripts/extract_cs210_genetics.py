"""Extract original FINEMAP/GCTB fields for the fixed 210-key universe on HPC."""
import argparse
import json
from pathlib import Path

import pandas as pd

B = Path('/__vartfbridge__/work')
TRAITS = ['HC','HP','RBC','MCH','MCHC','MCV','RBCDW','MSCV','MRV','IRF','RC','RP','HLDRC','HLSRP']


def extract(root, index):
    trait = TRAITS[index]
    universe = pd.read_csv(root/'inputs/variants.tsv', sep='\t')
    keys = set(universe.variant_key)
    source = B/'finemap_gctb_foodie_ai_20261010/panel/traits'/trait/'finemap_gctb_all.tsv.gz'
    frames = []
    for frame in pd.read_csv(source, sep='\t', dtype=str, keep_default_na=False, chunksize=100000):
        selected = frame.loc[frame.variant_key.isin(keys)].copy()
        if len(selected):
            frames.append(selected)
    result = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=frame.columns)
    result.to_csv(root/f'evidence/genetics_{trait}.tsv.gz', sep='\t', index=False)
    (root/f'metadata/genetics_{trait}.json').write_text(json.dumps(dict(trait=trait, source=str(source),
        rows=len(result), found_keys=result.variant_key.nunique(), missing_keys=len(keys-set(result.variant_key)),
        original_columns_preserved=True, missing_PIP_not_imputed=True), indent=2)+'\n')
    print(trait, len(result), result.variant_key.nunique(), flush=True)


def assemble(root):
    paths = [root/f'evidence/genetics_{t}.tsv.gz' for t in TRAITS]
    frames = [pd.read_csv(p, sep='\t', dtype=str, keep_default_na=False) for p in paths]
    allrows = pd.concat(frames, ignore_index=True)
    allrows.to_csv(root/'evidence/all14_original_genetics.tsv.gz',sep='\t',index=False)
    scope = pd.read_csv(root/'small/all_210_evidence.tsv',sep='\t',keep_default_na=False)
    assert scope.variant_key.is_unique and len(scope)==210
    prior = pd.read_csv(root/'evidence/original_member_genetics.tsv.gz',sep='\t',dtype=str,keep_default_na=False)
    lookup = allrows.rename(columns={'locus_id':'locus','variant_key':'key'})
    exact = prior.merge(lookup, on=['trait','locus','rsid','key'], how='left',
                        suffixes=('_CS',''),validate='many_to_one',indicator=True)
    assert exact['_merge'].eq('both').all()
    a = pd.to_numeric(exact.pip); b = pd.to_numeric(exact.finemap_pip)
    assert (abs(a-b)<1e-12).all()
    exact = exact.drop(columns='_merge').merge(scope,left_on='key',right_on='variant_key',
            suffixes=('_genetic',''),validate='many_to_one')
    exact.to_csv(root/'evidence/full_member_evidence.tsv.gz',sep='\t',index=False)
    # Leave stability and GCTB warning fields intact; this is a shortlist for review.
    selected = exact.loc[exact.supported_chain].copy()
    selected.to_csv(root/'small/supported_chain_trait_review.tsv',sep='\t',index=False)
    reports = [json.loads((root/f'metadata/genetics_{t}.json').read_text()) for t in TRAITS]
    pd.DataFrame(reports).to_csv(root/'small/genetic_coverage.tsv',sep='\t',index=False)
    receipt=dict(status='complete',traits=14,variants=210,genetic_rows=len(allrows),
        exact_CS_rows=len(exact),original_CS_PIPs_roundtrip_equal=True,
        missing_PIP_not_imputed=True,GCTB_PIPs_not_substituted_for_FINEMAP=True,
        missing_measurements='Absent trait-variant records remain absent, not zero; see coverage',
        global_GCTB_convergence='Retain original trait QC reports as well as per-variant flags; MRV global NumSnp2 Rhat warning remains applicable')
    (root/'small/GENETICS_COMPLETE.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--index',type=int)
    args=p.parse_args()
    if args.index is None:
        assemble(args.root)
    else:
        extract(args.root,args.index)
