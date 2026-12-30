"""Audit and summarize saved three-variant Atlas queries without new inference."""
from pathlib import Path
import hashlib
import json
import math

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'reports/three_case_AVI_20261107'
LIVE = OUT / 'live_features_v2'
cached = json.loads((OUT/'cached_feature_importance.json').read_text())
cached = {f"chr{r['chrom']}:{r['pos']}:{r['ref']}>{r['alt']}":r for r in cached}
bulk = pd.read_csv(OUT/'three_case_AVI.tsv',sep='\t').set_index('rsid')
rows, checks, tracks = [], [], []
records = []
for rs in ['rs10133795','rs144204502','rs187500777']:
    d = json.loads((LIVE/f'{rs}.json').read_text()); records.append(d)
    s=d['scorers']; fi=s['AVI_SCORE_FEATURE_IMPORTANCE']; mf=s['AVI_SCORE_MODEL_FEATURES']
    names=[r['name'] for r in fi['tracks']]
    assert len(names)==len(set(names))==18
    assert names==[r['name'] for r in mf['tracks']]
    values=fi['values'][0]; model=mf['values'][0]
    raw=s['AVI_SCORE']['values'][0][0]
    residual=raw-sum(values)
    if d['variant'] in cached:
        old=cached[d['variant']]
        cached_delta=max(abs(a-b) for a,b in zip(values,old['atlas_avi_feature_importance']))
        assert cached_delta==0
    else: cached_delta=None
    assert abs(raw-float(bulk.loc[rs,'avi_raw']))<0.0005
    merged=sum(abs(s[n]['global_top_abs'][0]['value'])*scale for n,scale in
               [('SPLICE_SITES',1),('SPLICE_SITE_USAGE',1),('SPLICE_JUNCTIONS',.2)])
    assert abs(merged-model[names.index('MERGED_SPLICING')])<1e-6
    for name,value,input_value in zip(names,values,model):
        scorer=name.removeprefix('MAX_ABS_')
        observed=None
        if scorer in s and s[scorer].get('global_top_abs'):
            observed=abs(s[scorer]['global_top_abs'][0]['value'])
        match=None if observed is None else abs(observed-input_value)<1e-6
        rows.append(dict(rsid=rs,variant=d['variant'],feature=name,attribution=value,
                         model_input=input_value if math.isfinite(input_value) else None,
                         queried_global_abs_max=observed,input_max_reproduced=match,
                         status='reported_attribution_not_expression_direction'))
    checks.append(dict(rsid=rs,raw=raw,bulk_raw=float(bulk.loc[rs,'avi_raw']),
                       attribution_sum=sum(values),raw_minus_attribution_sum=residual,
                       cached_attribution_max_difference=cached_delta,
                       merged_splicing_reconstruction=merged,
                       merged_splicing_matches=True))
    for name,score in s.items():
        if name.startswith('AVI_'):continue
        for scope,key in [('all_tracks','global_top_abs'),('K562','K562_top_abs')]:
            for rank,hit in enumerate(score.get(key,[]),1):
                tracks.append(dict(rsid=rs,scorer=name,scope=scope,rank_abs=rank,
                                   score=hit['value'],track_index=hit['track_index'],
                                   track_name=hit['track'].get('name'),
                                   biosample=hit['track'].get('biosample_name'),
                                   gene=hit['observation'].get('gene_name'),
                                   observation_json=json.dumps(hit['observation']),
                                   metadata_json=json.dumps(hit['track']),
                                   is_signed=score['is_signed']))
pd.DataFrame(rows).to_csv(OUT/'feature_attributions.tsv',sep='\t',index=False)
pd.DataFrame(tracks).to_csv(OUT/'track_maxima.tsv',sep='\t',index=False)
pd.DataFrame(checks).to_csv(OUT/'arithmetic_audit.tsv',sep='\t',index=False)
frame=pd.DataFrame(rows)
bad=frame[frame.input_max_reproduced.eq(False)].to_dict('records')
validation=dict(compute_status='completed_3_variants_18_features_each',
                scientific_status='usable_descriptive_attributions_with_provenance_warnings',
                original_bulk_score_table_sha256=hashlib.sha256((OUT/'three_case_AVI.tsv').read_bytes()).hexdigest(),
                two_cached_attribution_vectors_reproduced_exactly=True,
                exact_attribution_sum_reconstruction=False,
                unexplained_raw_minus_attribution_sum={x['rsid']:x['raw_minus_attribution_sum'] for x in checks},
                molecular_input_maxima_not_reproduced=bad,
                warning='Do not normalize attribution to percentages or claim all molecular maxima resolve AVI feature provenance.',
                old_PIP_or_QC_modified=False,
                source_files_sha256={str(f.relative_to(ROOT)):hashlib.sha256(f.read_bytes()).hexdigest()
                                     for f in LIVE.glob('*.json')})
(OUT/'FEATURE_VALIDATION.json').write_text(json.dumps(validation,indent=2,allow_nan=False)+'\n')

labels={'MERGED_SPLICING':'Merged splicing','MAX_ABS_ATAC':'ATAC','MAX_ABS_CONTACT_MAPS':'Contact maps',
        'MAX_ABS_DNASE':'DNase','MAX_ABS_CHIP_TF':'TF ChIP','MAX_ABS_CHIP_HISTONE':'Histone ChIP',
        'MAX_ABS_CAGE':'CAGE','MAX_ABS_PROCAP':'PRO-cap','MAX_ABS_RNA_SEQ':'RNA-seq',
        'MAX_ABS_POLYADENYLATION':'Polyadenylation','CACTUS_241_WAY':'Cactus conservation',
        'PHASTCONS_470_WAY':'PhastCons conservation'}
order=list(labels)
plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','pdf.fonttype':42})
fig,axes=plt.subplots(1,3,figsize=(13,6),sharex=True,sharey=True)
for ax,d in zip(axes,records):
    f=frame[frame.rsid.eq(d['rsid'])].set_index('feature')
    vals=f.loc[order,'attribution'].to_numpy()
    ax.barh(np.arange(len(order)),vals,color=['#31688e' if v>=0 else '#c76135' for v in vals])
    ax.axvline(0,color='#6b7280',lw=.7)
    ax.set_title(d['rsid'],fontsize=12,weight='bold')
    ax.set_xlim(-.05,.40)
    ax.set_yticks(np.arange(len(order)),[labels[k] for k in order])
    ax.spines[['top','right']].set_visible(False)
    ax.set_xlabel('Reported feature attribution')
    ax.grid(axis='x',alpha=.15);ax.set_axisbelow(True)
axes[0].invert_yaxis()
fig.suptitle('AVI feature contributions differ across the three FOODIE candidates',fontsize=14,weight='bold')
fig.subplots_adjust(left=.17,right=.98,top=.87,bottom=.20,wspace=.12)
fig.text(.02,.07,'TF ChIP attribution is not TF-binding direction. Six zero-attribution features are retained in the source table.\n'
         'Reported contributions do not exactly sum to the raw score; no percentage normalization or exact decomposition is claimed.',fontsize=10)
for ext in ['svg','pdf','png']:fig.savefig(OUT/f'AVI_feature_contributions.{ext}',dpi=150)
print(json.dumps({'cases':3,'feature_rows':len(rows),'track_rows':len(tracks),'input_max_mismatches':len(bad)}))
