"""Recheck entire current CREs against existing K562 CRISPR tests."""
import pandas as pd
from pathlib import Path

b = Path('/__vartfbridge__/work/varTFBridge')
d = pd.read_csv(b/'foodie_chain_rescreen_20261021/results/all_chains_preserved_with_review.tsv.gz',sep='\t',low_memory=False)
d = d.loc[d.evidence_tier.str.startswith('A_')].drop_duplicates(['variant_key','element_id','target_gene_symbol'])
t = pd.read_csv(b/'crispr_coloc_chain_review_20260921/input/EPCrisprBenchmark_ensemble_data_GRCh38.tsv.gz',sep='\t')
rows=[]
for r in d.itertuples():
    a=t.loc[t.CellType.eq('K562')&t.chrom.eq(r.chrom)&t.measuredGeneSymbol.eq(r.target_gene_symbol)
            &t.chromStart.lt(r.element_end)&t.chromEnd.gt(r.element_start)]
    v=a.loc[a.ValidConnection]
    p=v.loc[v.Regulated]
    rows.append(dict(rsid=r.rsid,gene=r.target_gene_symbol,element_id=r.element_id,
        overlapping_CRE_tests=len(a),valid_tests=len(v),positive=len(p),
        powered_negative=int((~v.Regulated & v.PowerAtEffectSize20.ge(.8)).sum()),
        datasets=';'.join(sorted(set(a.Dataset)))))
out=b/'four_locus_binding_targets_20261022/whole_CRE_CRISPR_audit.tsv'
assert not out.exists()
pd.DataFrame(rows).to_csv(out,sep='\t',index=False)
print(pd.DataFrame(rows).to_string(index=False))
