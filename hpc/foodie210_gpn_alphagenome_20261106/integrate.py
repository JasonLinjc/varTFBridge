"""Add frozen GPN-Star and genuine K562 AlphaGenome REF/ALT evidence."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

B = Path('/__vartfbridge__/work/varTFBridge')
ROOT = B / 'foodie210_gpn_alphagenome_20261106'
ARCHIVE = B / 'annotation_archive_20260919'
KEY = ['chrom', 'pos', 'ref', 'alt']
MODELS = ['P', 'M', 'V']
CSKEY = ['trait', 'locus', 'k', 'cs']
SOURCES = []

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for block in iter(lambda: f.read(8388608), b''):
            h.update(block)
    return h.hexdigest()

def source(p):
    p = Path(p)
    SOURCES.append(dict(path=str(p), bytes=p.stat().st_size, sha256=sha(p)))
    return p

def read(p):
    return pd.read_csv(source(p), sep='\t', dtype=str, keep_default_na=False)

def save_json(p, data):
    Path(p).write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')

def write(d, name):
    d.to_csv(ROOT / name, sep='\t', index=False)

def keys(d):
    return d.chrom.astype(str) + ':' + d.pos.astype(str) + ':' + d.ref + '>' + d.alt

def splitkey(k):
    c, p, a = k.split(':'); r, a = a.split('>')
    return c, int(p), r, a

def pct(values, x):
    values = np.sort(np.asarray(values, float))
    if not len(values) or not np.isfinite(x):
        return np.nan
    return float((np.searchsorted(values,x,'left') + np.searchsorted(values,x,'right')) / (2*len(values)))

def main():
    for folder in ['small', 'evidence', 'metadata']:
        (ROOT / folder).mkdir(exist_ok=False)
    original = read(B/'foodie210_evidence_tiers_20261106/small/all210_preserved_evidence_tiers.tsv')
    reps = read(B/'foodie210_evidence_tiers_20261106/small/representative_cases.tsv')
    assert len(original)==210 and original.variant_key.is_unique
    sets = read(B/'cs_member_review_20261104/sets_with_anchor_groups.tsv.gz')
    assert not sets.duplicated(CSKEY).any()
    members = pd.concat([read(p) for p in sorted((B/'cs_member_review_20261104/traits').glob('*/members.tsv.gz'))],ignore_index=True)
    assert members.trait.nunique()==14
    # Only fully basic-QC eligible multi-member credible sets. Retain each original member field.
    bg = members.merge(sets[CSKEY+['LD_group','physical_group']],on=CSKEY,how='inner',validate='many_to_one')
    assert bg.qc.eq('True').all()
    assert not bg.duplicated(CSKEY+['key']).any()
    allkeys = sorted(set(bg.key) | set(original.variant_key))
    union = pd.DataFrame([splitkey(k) for k in allkeys],columns=KEY)
    union['variant_key'] = allkeys
    union['is_SNV'] = union.ref.str.fullmatch('[ACGT]') & union.alt.str.fullmatch('[ACGT]')
    # Revalidate actual reference (including full indel REF), without flipping alleles.
    fasta = Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')
    idx={}
    for line in Path(str(fasta)+'.fai').read_text().splitlines():
        n,l,o,b,w=line.split()[:5];idx[n]=tuple(map(int,(l,o,b,w)))
    flags=[]
    with fasta.open('rb') as f:
        for r in union.itertuples(index=False):
            length,off,bases,width=idx['chr'+r.chrom]; start=r.pos-1
            pos=off+(start//bases)*width+start%bases
            f.seek(pos); seq=f.read(len(r.ref)+len(r.ref)//bases+2).replace(b'\n',b'').replace(b'\r',b'')[:len(r.ref)].decode().upper()
            flags.append(seq==r.ref)
    union['gpn_reference_match'] = flags
    assert all(flags)
    gp=ARCHIVE/'erythroid14_gpn_atlas_20260912_full/gpn_complete/variant_annotations.parquet'
    src=source(gp)
    expected=json.loads((ROOT/'code/expected_gpn_archive.json').read_text())[0]
    assert SOURCES[-1]['sha256']==expected['sha256']
    version=json.loads(source(gp.parent/'complete.json').read_text())
    want=set(allkeys); chunks=[]
    for batch in pq.ParquetFile(gp).iter_batches(batch_size=250000):
        d=batch.to_pandas();d['variant_key']=keys(d);chunks.append(d.loc[d.variant_key.isin(want)])
    scores=pd.concat(chunks,ignore_index=True)
    assert scores.variant_key.is_unique
    union=union.merge(scores.drop(columns=KEY),on='variant_key',how='left',validate='one_to_one')
    for m in MODELS:
        status=f'gpn_{m}_status'
        union[status]=union[status].fillna('not_in_frozen_common_SNV_annotation')
        union.loc[~union.is_SNV,status]='not_applicable_non_SNV'
    union['gpn_revision']=version['revision']
    union['gpn_source']=str(gp)
    union['gpn_interpretation']='evolutionary_sequence_evidence_not_cell_specific_not_TF_identity_not_expression_direction'
    bg=bg.merge(union.drop(columns=KEY+['is_SNV']).rename(columns={'variant_key':'key'}),on='key',how='left',validate='many_to_one')
    # Non-FP members are comparison alternatives, not experimentally negative controls.
    bg_unique=bg.drop_duplicates('key').copy()
    fpkeys=set(bg.loc[bg.fp.ne(''),'key'])
    bg_unique['comparison_group']=np.where(bg_unique.key.isin(fpkeys),'raw_FOODIE_FP_member','non_FP_CS_member')
    bg_unique['LD_groups']=bg_unique.key.map(bg.groupby('key').LD_group.agg(lambda x:';'.join(sorted(set(x)))))
    union=union.set_index('variant_key',drop=False)
    nonfp=bg_unique.loc[~bg_unique.key.isin(fpkeys)]
    for m in MODELS:
        s=f'gpn_{m}_abs_llr_calibrated';ref=np.sort(nonfp[s].dropna().to_numpy())
        vals=union[s].to_numpy()
        union[f'gpn_{m}_nonFP_CS_percentile']=np.where(np.isfinite(vals),(np.searchsorted(ref,vals,'left')+np.searchsorted(ref,vals,'right'))/(2*len(ref)),np.nan)
        # Separate calibrated absolute score: never abs(llr_calibrated).
    new=original.merge(union.drop(columns=KEY+['is_SNV']).reset_index(drop=True),on='variant_key',how='left',validate='one_to_one')
    write(bg,'evidence/CS_members_GPN_overlay.tsv.gz')
    write(bg_unique,'evidence/unique_CS_background_GPN.tsv.gz')
    # Within-CS rank and counts provide locus-local, descriptive comparisons.
    local=[]
    candidates=set(original.variant_key)
    for ident,group in bg.groupby(CSKEY,sort=False):
        chosen=group[group.key.isin(candidates)]
        if chosen.empty:continue
        other=group[~group.key.isin(fpkeys)]
        for r in chosen.to_dict('records'):
            for m in MODELS:
                col=f'gpn_{m}_abs_llr_calibrated';v=r[col];vals=other[col].dropna().to_numpy()
                local.append(dict(zip(CSKEY,ident),variant_key=r['key'],LD_group=r['LD_group'],model=m,score=v,nonFP_measured_n=len(vals),nonFP_total_n=len(other),within_CS_percentile=pct(vals,v),interpretation='descriptive_not_pvalue;LD_correlated_alternatives'))
    write(pd.DataFrame(local),'evidence/candidate_within_CS_GPN_comparison.tsv.gz')
    summary=[]
    for label,d in [('all210',new),('all_QC_CS_unique',bg_unique),('nonFP_CS_unique',nonfp)]:
        for m in MODELS:
            summary.append(dict(universe=label,model=m,total=len(d),measured=int(d[f'gpn_{m}_status'].eq('matched').sum()),status_counts=json.dumps(d[f'gpn_{m}_status'].value_counts().to_dict())))
    write(pd.DataFrame(summary),'small/GPN_coverage.tsv')
    tiers=[]
    for tier,d in new.groupby('current_tier'):
        for m in MODELS:
            s=d[f'gpn_{m}_abs_llr_calibrated'].dropna()
            tiers.append(dict(tier=tier,model=m,n=len(d),measured=len(s),median=s.median(),above_neutral=int((s>0).sum()),nonFP_percentile_ge095=int((d[f'gpn_{m}_nonFP_CS_percentile']>=.95).sum())))
    write(pd.DataFrame(tiers),'small/GPN_by_frozen_tier.tsv')
    write(new,'small/all210_GPN_overlay.tsv')
    preserved=new[original.columns].equals(original)
    assert preserved
    save_json(ROOT/'metadata/GPN_validation.json',dict(candidate_rows=210,original_columns=len(original.columns),preserved=preserved,unique_CS_variants=len(bg_unique),CS_member_rows=len(bg),eligible_CS=len(sets),LD_groups=sets.LD_group.nunique(),nonFP_unique=len(nonfp),gpn_revision=version['revision'],FASTA=str(fasta),all_REF_match=True,source_SHA256_match=True,missing_imputed=False,old_tiers_modified=False))
    save_json(ROOT/'metadata/SOURCE_MANIFEST.json',SOURCES)
    print('GPN complete',len(bg_unique),flush=True)
    # Extract original REF and ALT predictions. No Atlas AVI substituted.
    alpha_roots=['erythroid14_significant_local_alphagenome_20260914','erythroid14_gwfm_missing_local_alphagenome_20260920','erythroid14_gwfm_missing_opentargets7_local_alphagenome_20260920','erythroid14_gwfm_held45_dual_local_alphagenome_20260920','erythroid14_gwfm_missing_rs84_local_alphagenome_20260920']
    scored={}; controls=[]; candidate_long=[]; duplicates=[]
    for name in alpha_roots:
        root=B/name;manifest=json.loads(source(root/'manifest.json').read_text());digest=sha(root/'manifest.json'); tracks=json.loads(source(root/'tracks.json').read_text())
        gate=json.loads(source(root/'gate.json').read_text());assert gate['passed'] and gate['manifest_sha256']==digest
        assert all(t['ontology_curie']=='EFO:0002067' for t in tracks)
        v=np.load(source(root/'variants.npz'));ks=np.array([f'{c}:{p}:{r}>{a}' for c,p,r,a in zip(v['chrom'],v['pos'],v['ref'],v['alt'])]);wanted=np.isin(ks,list(want));found=0
        for shard in range(manifest['n_shards']):
            sd=root/'shards'/f'{shard:03d}';receipt=json.loads((sd/'complete.json').read_text())
            assert receipt['manifest_sha256']==digest
            lo=len(ks)*shard//manifest['n_shards'];hi=len(ks)*(shard+1)//manifest['n_shards']
            for number,start in enumerate(range(lo,hi,manifest['batch_size'])):
                end=min(start+manifest['batch_size'],hi)
                if not wanted[start:end].any():continue
                path=sd/f'batch_{number:04d}.npz';source(path)
                recorded=receipt['files']
                if isinstance(recorded,dict) and path.name in recorded:
                    item=recorded[path.name];expected_hash=item if isinstance(item,str) else item.get('sha256')
                    if expected_hash: assert sha(path)==expected_hash
                z=np.load(path);assert str(z['manifest_sha256'])==digest
                assert np.array_equal(z['indices'],np.arange(start,end))
                score,rs,alts=(z[x] for x in ['score','ref_sum','alt_sum'])
                assert np.isfinite(score).all() and (rs>=0).all() and (alts>=0).all()
                error=float(np.max(np.abs((np.log2(1+alts)-np.log2(1+rs))-score)))
                assert error<2e-5
                controls.append(dict(source=str(path),arithmetic_max_error=error))
                for j,idx in enumerate(z['indices']):
                    key=ks[idx]
                    if key not in want:continue
                    if key in scored:
                        duplicates.append(dict(variant_key=key,source=name,max_difference=float(np.max(np.abs(scored[key]['array']-score[j])))))
                        continue
                    row=dict(variant_key=key,AG_status='cached_K562_REF_ALT_single_context',AG_source=str(path),AG_checkpoint_sha256=manifest['checkpoint_sha256'],AG_context_bp=manifest['context_bp'],AG_orientation=manifest['orientation'],AG_formula=manifest['score'],AG_context_robustness='not_tested',array=score[j].copy())
                    for i,t in enumerate(tracks):
                        if t['scorer'] in ['ATAC','DNASE']:
                            row['AG_'+t['scorer']]=float(score[j,i])
                        if key in candidates:
                            candidate_long.append(dict(variant_key=key,scorer=t['scorer'],track_index=t['track_index'],track_name=t['name'],cell='K562',ontology=t['ontology_curie'],REF_sum=float(rs[j,i]),ALT_sum=float(alts[j,i]),effect=float(score[j,i]),source=str(path)))
                    scored[key]=row;found+=1
        print('AlphaGenome extracted',name,found,flush=True)
    a=pd.DataFrame([{k:v for k,v in r.items() if k!='array'} for r in scored.values()])
    write(a,'evidence/AlphaGenome_all_CS_and_candidates.tsv.gz')
    write(pd.DataFrame(candidate_long),'evidence/AlphaGenome_candidate_tracks.tsv.gz')
    write(pd.DataFrame(duplicates),'small/AlphaGenome_duplicate_source_comparison.tsv')
    new=new.merge(a,on='variant_key',how='left',validate='one_to_one')
    new['AG_status']=new.AG_status.fillna('not_in_checked_REF_ALT_caches')
    for assay in ['ATAC','DNASE']:
        new[f'AG_vs_Chorus_{assay}_direction']=np.where(new['AG_'+assay].isna(),'unmeasured',np.where(np.sign(new['AG_'+assay])==np.sign(pd.to_numeric(new[assay+'_primary_effect'],errors='coerce')),'same','different_or_Chorus_missing'))
    write(new,'small/all210_GPN_AlphaGenome_overlay.tsv')
    assert new[original.columns].equals(original)
    write(reps.merge(new.drop(columns=[c for c in new.columns if c in reps.columns and c!='variant_key']),on='variant_key',validate='one_to_one'),'small/five_cases_GPN_AlphaGenome.tsv')
    write(new.loc[new.AG_status.eq('not_in_checked_REF_ALT_caches'),['variant_key','rsid','is_SNV','current_all_motif_TF_competitors']],'small/AlphaGenome_missing_candidates.tsv')
    save_json(ROOT/'metadata/ALPHA_validation.json',dict(cached_candidate_coverage=int(new.AG_status.ne('not_in_checked_REF_ALT_caches').sum()),total_candidates=210,scored_CS_and_candidates=len(a),batch_arithmetic_max_error=max(x['arithmetic_max_error'] for x in controls),all_original_columns_preserved=True,context_robustness='not_tested',new_inference=False,Atlas_used_as_cell_specific_AI=False))
    save_json(ROOT/'metadata/SOURCE_MANIFEST.json',SOURCES)
    save_json(ROOT/'metadata/COMPLETE.json',dict(status='integration_complete_new_inference_pending_for_missing_candidates',sources=len(SOURCES)))
    print('Integration complete',flush=True)

if __name__=='__main__':main()
