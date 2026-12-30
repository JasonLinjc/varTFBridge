"""Read existing frozen model outputs only; never perform model inference."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from prepare_v2 import B,R,OLD,sha

E=R/'evidence';S=R/'summary'
x=pd.read_csv(E/'seed.tsv.gz',sep='\t');want=set(x.key)
roots=['erythroid14_significant_local_alphagenome_20260914','erythroid14_gwfm_missing_local_alphagenome_20260920',
    'erythroid14_gwfm_missing_opentargets7_local_alphagenome_20260920','erythroid14_gwfm_held45_dual_local_alphagenome_20260920',
    'erythroid14_gwfm_missing_rs84_local_alphagenome_20260920']
frozen=json.loads((B/'manuscript_next_audit_20261109/summary/cache_manifest_audit.json').read_text())
digests={r['source']:r['sha256'] for r in frozen}
scored={};sources=[]
for name in roots:
    root=B/name;p=root/'manifest.json';digest=sha(p)
    assert digest==digests[str(p)],'Frozen cache manifest changed'
    mf=json.loads(p.read_text());gate=json.loads((root/'gate.json').read_text());tracks=json.loads((root/'tracks.json').read_text())
    assert gate['passed'] and gate['manifest_sha256']==digest
    assert mf['orientation']=='forward' and mf['context_bp']==1048576
    assert mf['checkpoint_sha256']=='8c1cde573ba9f462e8aa91fd9c6e13ea6bd004857c429932d6c64db386e13595'
    track_idx={s:[i for i,t in enumerate(tracks) if t['scorer']==s and t['ontology_curie']=='EFO:0002067'] for s in ['ATAC','DNASE']}
    assert all(len(v)==1 for v in track_idx.values())
    assert all(mf['scorers'][s]['width_bp']==501 for s in track_idx)
    v=np.load(root/'variants.npz');ks=np.array([f'{c}:{p}:{r}>{a}' for c,p,r,a in zip(v['chrom'],v['pos'],v['ref'],v['alt'])])
    indices=np.flatnonzero(np.isin(ks,list(want-set(scored))))
    for shard in range(mf['n_shards']):
        lo=len(ks)*shard//mf['n_shards'];hi=len(ks)*(shard+1)//mf['n_shards']
        ids=indices[(indices>=lo)&(indices<hi)]
        if not len(ids):continue
        sd=root/'shards'/f'{shard:03d}';receipt=json.loads((sd/'complete.json').read_text())
        assert receipt['manifest_sha256']==digest
        for number in sorted(set(((ids-lo)//mf['batch_size']).tolist())):
            start=lo+number*mf['batch_size'];end=min(start+mf['batch_size'],hi)
            path=sd/f'batch_{number:04d}.npz';h=sha(path)
            rec=receipt['files'];item=rec.get(path.name) if isinstance(rec,dict) else None
            expected=item if isinstance(item,str) else (item.get('sha256') if isinstance(item,dict) else None)
            if expected:assert h==expected
            z=np.load(path);assert str(z['manifest_sha256'])==digest and np.array_equal(z['indices'],np.arange(start,end))
            for i,ix in enumerate(z['indices']):
                key=ks[ix]
                if key not in want or key in scored:continue
                row=dict(key=key,AG_source=str(path),AG_context_bp=1048576,AG_orientation='forward',AG_checkpoint_sha256=mf['checkpoint_sha256'])
                for s,js in track_idx.items():
                    j=js[0];value=float(z['score'][i,j]);ref=float(z['ref_sum'][i,j]);alt=float(z['alt_sum'][i,j])
                    assert np.isfinite([value,ref,alt]).all() and ref>=0 and alt>=0
                    assert abs(np.log2(1+alt)-np.log2(1+ref)-value)<2e-5
                    row['AG_'+s]=value
                scored[key]=row
            sources.append(dict(path=str(path),sha256=h,receipt_checksum_available=bool(expected)))
    print('cache source',name,'cumulative',len(scored),flush=True)
a=pd.DataFrame(scored.values());assert a.key.is_unique
a.to_csv(E/'existing_cached_AI.tsv.gz',sep='\t',index=False)
old=pd.read_csv(OLD/'evidence/comparison_variants.tsv.gz',sep='\t')
joined=old.merge(a,on='key',how='left',suffixes=('_old','_new'),validate='one_to_one')
assert joined.AG_ATAC_old.notna().equals(joined.AG_ATAC_new.notna())
for col in ['AG_ATAC','AG_DNASE']:
    assert np.allclose(joined[col+'_old'],joined[col+'_new'],rtol=0,atol=1e-7,equal_nan=True)
(S/'CACHE_AI_VALIDATION.json').write_text(json.dumps(dict(status='complete',scored_n=len(a),requested_n=len(x),
    original_cache_values_and_coverage_preserved=True,new_AI_inference=False,
    scope='same five frozen caches, source selection biases retained; no newly predicted scores',sources=sources),indent=2)+'\n')
