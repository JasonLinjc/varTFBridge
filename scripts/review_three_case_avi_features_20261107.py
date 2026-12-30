"""Read three Atlas records; retain attribution and track provenance separately."""
import argparse
import hashlib
import importlib.metadata
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from alphagenome.atlas import atlas
from alphagenome.data import genome

CASES = {'rs10133795':'chr14:23280407:A>T',
         'rs144204502':'chr17:78187152:C>T',
         'rs187500777':'chr10:69315762:A>G'}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--key-file', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    client = atlas.create(a.key_file.read_text().strip(), timeout=45)
    catalog = client.scorer_metadata()
    desired = ['AVI_SCORE','AVI_SCORE_FEATURE_IMPORTANCE','AVI_SCORE_MODEL_FEATURES',
               'ATAC','DNASE','CHIP_TF','CHIP_HISTONE','CAGE','PROCAP','RNA_SEQ',
               'SPLICE_SITES','SPLICE_SITE_USAGE','SPLICE_JUNCTIONS',
               'POLYADENYLATION','CONTACT_MAPS']
    scorers = [s for s in desired if s in catalog]
    manifest = dict(retrieved_at_utc=datetime.now(timezone.utc).isoformat(),
                    route='Atlas precomputed API lookup, not new inference or Chorus',
                    sdk_source=importlib.metadata.distribution('alphagenome').read_text('direct_url.json'),
                    server_dataset_version='not exposed by pinned client',
                    requested_scorers=scorers, missing_scorers=sorted(set(desired)-set(scorers)),
                    script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    old_results_or_QC_modified=False)
    (a.out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    for rs, key in CASES.items():
        result = client.query_variant(genome.Variant.from_str(key), requested_scorers=scorers)
        record = dict(rsid=rs, variant=key, scorers={})
        for name, data in result.items():
            x = np.asarray(data.X)
            obs = data.obs.astype(str).to_dict('records')
            var = data.var.astype(str).to_dict('records')
            info = dict(shape=list(x.shape), is_signed=catalog[name].is_signed,
                        nonfinite=int((~np.isfinite(x)).sum()))
            if not x.size:
                info['measurement_status'] = 'empty_endpoint_not_zero'
                record['scorers'][name] = info
                continue
            assert 'variant' in data.obs, (rs,name,x.shape,list(data.obs.columns))
            assert all(str(v)==key for v in data.obs['variant']), (rs,name,'allele mismatch')
            if name.startswith('AVI_'):
                info.update(values=x.tolist(), obs=obs, tracks=var)
                if 'quantiles' in data.layers:
                    info['quantiles']=np.asarray(data.layers['quantiles']).tolist()
            elif x.size and np.isfinite(x).any():
                # Track maxima are molecular score summaries, not SHAP attributions.
                def hits(columns, n=5):
                    if not columns: return []
                    sub=x[:,columns]
                    order=np.argsort(np.where(np.isfinite(sub),np.abs(sub),-np.inf).ravel())[::-1][:n]
                    out=[]
                    for flat in order:
                        i,j=np.unravel_index(flat,sub.shape);j=columns[j]
                        if not np.isfinite(x[i,j]):continue
                        out.append(dict(value=float(x[i,j]),track_index=str(data.var.index[j]),
                                        observation=obs[i],track=var[j]))
                    return out
                info['global_top_abs']=hits(list(range(x.shape[1])))
                cols=[j for j,r in enumerate(var) if r.get('ontology_curie')=='EFO:0002067'
                      or r.get('biosample_name','').lower()=='k562']
                info['K562_track_count']=len(cols)
                info['K562_top_abs']=hits(cols)
                # Small three-variant lookup only; preserve arrays for exact audit.
                np.savez_compressed(a.out/f'{rs}_{name}.npz',scores=x,
                                    obs_json=json.dumps(obs),tracks_json=json.dumps(var))
            record['scorers'][name]=info
        (a.out/f'{rs}.json').write_text(json.dumps(record,indent=2)+'\n')
        print(rs, 'returned',len(result),'scorers',flush=True)


if __name__=='__main__':
    main()
