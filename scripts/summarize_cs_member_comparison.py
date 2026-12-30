"""Summarize comparable K562 predictions and multi-member sets on the HPC."""
import csv
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd

from audit_multimember_cs_panel import PROJ, ROOT, PROJECTION, read
sys.path.insert(0,str(PROJ/'dnase4_same_ai_20261026/workflow'))
from collect_dnase4_ai import summarize_contexts, sha


def pilot():
    old=PROJ/'foodie702_four_models_20260924'
    frozen=json.loads((old/'metadata/summary.json').read_text())['models']
    frames=[]
    for model in ['chrombpnet','cherimoya','legnet','malinois']:
        assert (ROOT/'outputs'/f'{model}.success').is_file()
        p=ROOT/'outputs'/f'{model}.tsv.gz'
        meta=json.loads((ROOT/'metadata'/f'{model}.json').read_text())
        assert meta['output_sha256']==sha(p) and meta['input_sha256']==sha(ROOT/'inputs/sequences.json.gz')
        orig={x['assay']:x for x in frozen[model]['provenance']}
        assert all(x['model_sha256']==orig[x['assay']]['model_sha256'] for x in meta['provenance'])
        f=pd.read_csv(p,sep='\t')
        assert f.status.eq('ok').all() and np.isfinite(f.effect).all()
        assert not f.duplicated(['edit_id','assay','orientation','shift']).any()
        for _,g in f.groupby(['edit_id','assay']):
            assert set(zip(g.orientation,g['shift']))=={(o,s) for o in ['forward','reverse'] for s in ([0] if model in ['chrombpnet','cherimoya'] else [-20,0,20])}
        frames.append(f)
    contexts=pd.concat(frames)
    primary=summarize_contexts(contexts)
    assert len(primary)==24 and len(contexts)==80
    old_scores=pd.read_csv(old/'outputs/primary_edit_scores.tsv.gz',sep='\t')
    sentinel=old_scores.loc[old_scores.match_key.eq('14:23280407:A>T')].merge(primary,on=['match_key','model','assay'],suffixes=('_old','_new'),validate='one_to_one')
    assert len(sentinel)==6
    for col in ['effect','reverse_effect','ref_prediction','alt_prediction']:
        np.testing.assert_allclose(sentinel[col+'_old'],sentinel[col+'_new'],atol=1e-5,rtol=1e-4)
    primary.to_csv(ROOT/'small/four_member_AI.tsv',sep='\t',index=False)
    main=pd.read_csv(ROOT/'small/four_member_evidence.tsv',sep='\t',keep_default_na=False)
    counts=[]
    for rs,g in primary.groupby('gwfm_ids'):
        robust=g[g.legacy_robust]
        counts.append(dict(rsid=rs,AI_assays=len(g),robust_gain=int(robust.direction.eq('gain').sum()),
                           robust_loss=int(robust.direction.eq('loss').sum()),all_context_stable=int(g.all_context_sign_stable.sum())))
    final=main.merge(pd.DataFrame(counts),on='rsid',validate='one_to_one')
    final.to_csv(ROOT/'small/four_member_comparison.tsv',sep='\t',index=False)
    print(final[['rsid','robust_gain','robust_loss']].to_string(index=False))


def panel():
    folders=sorted(p.parent for p in (ROOT/'traits').glob('*/complete.json'))
    assert len(folders)==14
    allsets=pd.concat([pd.read_csv(d/'sets.tsv.gz',sep='\t') for d in folders],ignore_index=True)
    members=pd.concat([pd.read_csv(d/'members.tsv.gz',sep='\t',keep_default_na=False) for d in folders],ignore_index=True)
    audit=pd.concat([pd.read_csv(d/'loci.tsv',sep='\t').assign(trait=d.name) for d in folders],ignore_index=True)
    assert not allsets.duplicated(['trait','locus','k','cs']).any()
    assert len(members)==allsets.n.sum() and len(audit)==len(list(read(PROJECTION/'input_audit/locus_artifact_qc.tsv')))
    sel=allsets[allsets.all_member_qc].copy()
    sel['any_fp']=sel.n_fp.gt(0)
    sel['one_fp']=sel.n_fp.eq(1)
    sel['one_fp_chain_ai']=sel.one_fp & sel.n_chain_ai.eq(1)
    sel['one_fp_chain_ai_chip']=sel.one_fp & sel.n_chain_ai_chip.eq(1)
    sel['any_chain_ai_chip']=sel.n_chain_ai_chip.gt(0)
    metrics=['any_fp','one_fp','one_fp_chain_ai','one_fp_chain_ai_chip','any_chain_ai_chip']
    records=[]
    for name in [d.name for d in folders]+['ALL']:
        f=sel if name=='ALL' else sel[sel.trait.eq(name)]
        a=audit if name=='ALL' else audit[audit.trait.eq(name)]
        s=allsets if name=='ALL' else allsets[allsets.trait.eq(name)]
        rec=dict(trait=name,all_trait_loci=len(a),saturation_excluded=int(a.status.eq('saturation_or_unknown').sum()),
                 no_reported_CS=int(a.status.eq('no_reported_CS').sum()),multi_sets_before_member_qc=len(s),
                 sets_all_members_pass=len(f),trait_loci_with_passing_multiset=len(f[['trait','locus']].drop_duplicates()),
                 **{key:int(f[key].sum()) for key in metrics})
        records.append(rec)
    pd.DataFrame(records).to_csv(ROOT/'small/panel_by_trait.tsv',sep='\t',index=False)
    sel.to_csv(ROOT/'fully_qc_multisets.tsv.gz',sep='\t',index=False)
    # Group physically overlapping clumped analysis windows across traits. A
    # separate restricted denominator uses membership in validated LD groups.
    intervals=sel[['locus']].drop_duplicates().copy()
    intervals[['chrom','start','end']]=intervals.locus.str.extract(r'chr(\d+)_(\d+)_(\d+)$').astype(int)
    mapping={}; group=0; prev_chrom=None; right=-1
    for row in intervals.sort_values(['chrom','start','end']).itertuples():
        if row.chrom!=prev_chrom or row.start>right:
            group+=1;right=row.end;prev_chrom=row.chrom
        else:right=max(right,row.end)
        mapping[row.locus]=group
    geo=sel.assign(physical_cluster=sel.locus.map(mapping)).groupby('physical_cluster')[metrics].max()
    units={}
    for chrom in range(1,23):
        p=PROJ/f'foodie_genomewide_background_20261021/ld/chr{chrom}/variant_units.tsv.gz'
        units.update({r['variant_key']:r['unit_r2_0.1'] for r in read(p)})
    mk=['trait','locus','k','cs']
    m=members.merge(sel[mk],on=mk,validate='many_to_one')
    m['unit']=m.key.map(units).fillna('')
    unitmap=m.groupby(mk).unit.agg(lambda s:s.iloc[0] if s.iloc[0] and s.nunique()==1 else '').rename('LD_unit')
    subset=sel.merge(unitmap,on=mk,validate='one_to_one')
    complete=subset[subset.LD_unit.ne('')]
    ld=complete.groupby('LD_unit')[metrics].max()
    fpkeys=set(m.loc[m.fp.ne(''),'key'])
    scopes={r['variant_key']:r for r in read(PROJ/'k562_noncoding_scope_audit_20261102/attempt2/all_K562_variant_scope.tsv')}
    report=dict(panel=records[-1],qc_member_records=len(m),unique_member_keys=m.key.nunique(),
                direct_fp_unique_keys=len(fpkeys),direct_fp_with_existing_scope_audit=sum(k in scopes for k in fpkeys),
                direct_fp_with_multifamily_AI=sum(scopes.get(k,{}).get('ai_status')=='multifamily_direction_concordant' for k in fpkeys),
                ordinary_sets=int(sel.scope.eq('ordinary').sum()),oversized_sets=int(sel.scope.eq('oversized').sum()),
                overlapping_window_clusters=len(geo),clusters_with={key:int(geo[key].sum()) for key in metrics},
                sets_fully_mapped_to_single_ld_unit=len(complete),eligible_ld_units=len(ld),
                ld_units_with={key:int(ld[key].sum()) for key in metrics})
    (ROOT/'small/panel_summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report))


if __name__=='__main__':
    {'panel':panel,'pilot':pilot}[sys.argv[1]]()
