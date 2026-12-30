"""Extract existing coloc evidence on HPC; no statistical refit."""
from pathlib import Path
import json
import hashlib
import pandas as pd

BASE = Path('/__vartfbridge__/work/varTFBridge')
OUT = BASE / 'four_locus_binding_targets_20261022'
KEYS = ['17:78187152:C>T', '10:24569461:A>G', '12:131949846:G>T', '5:72848178:C>T']


def main():
    OUT.mkdir(exist_ok=False)
    receipts, rows = {}, []
    for trait in ['MCH', 'MCV', 'RBCDW']:
        for chrom in [5, 10, 12, 17]:
            folder = BASE / 'regenie_gtex_genomewide_20260921/results/priority' / f'{trait}_chr{chrom}'
            cp, sp = folder / 'foodie_candidates.tsv.gz', folder / 'summary.tsv'
            for p in [cp, sp]:
                receipts[str(p)] = hashlib.sha256(p.read_bytes()).hexdigest()
            c = pd.read_csv(cp, sep='\t', low_memory=False)
            c = c.loc[c.variant_key.isin(KEYS)]
            s = pd.read_csv(sp, sep='\t', low_memory=False)
            assert not s.comparison_id.duplicated().any()
            if len(c):
                rows.append(c.merge(s, on='comparison_id', validate='many_to_one'))
    result = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    result.to_csv(OUT/'existing_genomewide_coloc.tsv', sep='\t', index=False)
    old = BASE/'regenie_gtex_coloc_20260921/results/ranked_candidate_comparisons.tsv'
    receipts[str(old)] = hashlib.sha256(old.read_bytes()).hexdigest()
    d = pd.read_csv(old,sep='\t',low_memory=False)
    d.loc[d.variant.eq('rs144204502') & d.trait.isin(['MCH','MCV','RBCDW'])].to_csv(
        OUT/'TK1_AFMID_dual_window_coloc.tsv',sep='\t',index=False)
    (OUT/'provenance.json').write_text(json.dumps(dict(inputs_sha256=receipts,
        mode='Existing v8 coloc only; no new refit',new_refit=False),indent=2))
    print('Existing genomewide rows:',len(result))
    if len(result):
        print(result[['gwfm_ids','gene','trait','tissue','PP.H4','H4_conservative','candidate_is_top']].to_string(index=False))


if __name__ == '__main__':
    main()
