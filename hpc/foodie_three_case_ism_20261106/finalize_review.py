"""Small additive three-case evidence overlay; preserve all source fields."""
import hashlib
import json
from pathlib import Path
import pandas as pd

B=Path('/__vartfbridge__/work/varTFBridge')
R=B/'foodie_three_case_ism_20261106'
V=R/'review_v2_20261106'
OUT=R/'release_20261106'
SOURCE=B/'foodie210_gpn_alphagenome_20261106/release/all210_preserved_evidence_overlay.tsv'


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    assert json.loads((V/'REVIEW_VALIDATION.json').read_text())['status']=='complete'
    before=sha(SOURCE)
    source=pd.read_csv(SOURCE,sep='\t',dtype=str,keep_default_na=False)
    rsids=['rs10133795','rs144204502','rs187500777']
    selected=source[source.rsid.isin(rsids)].copy()
    assert len(selected)==3 and selected.variant_key.is_unique
    assertions={
        'rs10133795':dict(TF='GATA/TAL1 family; HMBOX1 competing prediction',
                         motif='ALT gains motif-localized sensitivity',
                         genes='HOMEZ favored among expressed alternatives; RNF212B and SLC7A8 retained',
                         limitation='No unique TF assignment or experimentally established TF-to-HOMEZ mediation'),
        'rs144204502':dict(TF='E2F/TFDP family; E2F6 has no matched AlphaGenome track',
                          motif='REF E2F8/TFDP1 motif-localized sensitivity collapses on ALT background',
                          genes='Both TK1 and AFMID decrease; shared promoter unresolved',
                          limitation='Cannot uniquely assign TK1 or infer E2F8-mediated activation'),
        'rs187500777':dict(TF='AP-1/JUN; MAFK/BACH1/ATF3 competing related motifs',
                          motif='REF AP-1 motif-localized sensitivity collapses on ALT background',
                          genes='HK1 favored; nearby expressed alternative promoter strongly decreases',
                          limitation='HKDC1/TACR2 retained; COL13A1 RNA and some TSS unassessable in fixed window'),
    }
    expr=pd.read_csv(V/'all_competing_gene_RNA.tsv',sep='\t')
    cage=pd.read_csv(V/'all_CAGE_promoters.tsv',sep='\t')
    additions=[]
    for row in selected.to_dict('records'):
        rid=row['rsid']; interpretation=assertions[rid]
        e=expr[expr.rsid.eq(rid)&expr.track_strand.ne('.')]
        c=cage[cage.rsid.eq(rid)&cage.has_MANE]
        add=dict(variant_key=row['variant_key'],ISM_run_id=R.name,ISM_compute_QC='passed',
                 ISM_TF_interpretation=interpretation['TF'],ISM_motif_interpretation=interpretation['motif'],
                 ISM_gene_interpretation=interpretation['genes'],ISM_unresolved=interpretation['limitation'],
                 ISM_genetic_QC_override=False,ISM_new_experimental_validation=False,
                 ISM_descriptive_only=True,ISM_orientation='central forward only',
                 expression_orientation='three forward shifts; no RC')
        add['expression_RNA_stranded_effects']=json.dumps([
            dict(gene=x.gene,track=x.track_name,effect=None if pd.isna(x.effect) else float(x.effect),
                 minimum=None if pd.isna(x.effect_min) else float(x.effect_min),
                 maximum=None if pd.isna(x.effect_max) else float(x.effect_max),full_contexts=int(x.contexts_full))
            for x in e.itertuples()],ensure_ascii=False)
        add['expression_MANE_CAGE_effects']=json.dumps([
            dict(gene=x.gene,tss0=int(x.tss0),effect=None if pd.isna(x.effect) else float(x.effect),
                 stable=bool(x.direction_stable)) for x in c.itertuples()],ensure_ascii=False)
        additions.append(add)
    new=pd.DataFrame(additions)
    assert set(new.columns).intersection(selected.columns)=={'variant_key'}
    overlay=selected.merge(new,on='variant_key',validate='one_to_one',sort=False)
    OUT.mkdir(exist_ok=False)
    overlay.to_csv(OUT/'three_cases_preserved_evidence_overlay.tsv',sep='\t',index=False)
    reloaded=pd.read_csv(OUT/'three_cases_preserved_evidence_overlay.tsv',sep='\t',dtype=str,keep_default_na=False)
    assert reloaded[selected.columns].equals(selected.reset_index(drop=True))
    assert sha(SOURCE)==before
    check=dict(status='passed',source_rows=len(source),preserved_case_rows=len(selected),
               preserved_columns=len(selected.columns),new_columns=len(new.columns)-1,
               source=str(SOURCE),source_sha256_before=before,source_sha256_after=sha(SOURCE),
               all_original_case_values_equal=True,genetic_QC_overwritten=False,
               review_sources={str(p):sha(p) for p in V.iterdir() if p.is_file()})
    (OUT/'PRESERVATION_VALIDATION.json').write_text(json.dumps(check,indent=2)+'\n')
    print(json.dumps({k:v for k,v in check.items() if k!='review_sources'}))


if __name__=='__main__':
    main()
