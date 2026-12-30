"""Add promoter/transcript interpretation without changing frozen evidence."""
import hashlib
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
os.environ.setdefault('MPLCONFIGDIR', '/tmp/foodie_matplotlib_config')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'reports/three_case_promoter_integration_20261109'
OUT = OUT / 'v2'
OUT.mkdir(exist_ok=False)
BASE = ROOT / 'reports/foodie_three_case_expression_ism_20261106'
OLD = ROOT / 'reports/three_case_evidence_figures_20261106/v2'
source = BASE / 'review_20261106_2332/primary_readouts_with_edit_stability.tsv'
f = pd.read_csv(source, sep='\t')
e = pd.DataFrame(json.loads((BASE / 'inputs/endpoints.json').read_text()))
assert e.endpoint_id.is_unique
cases = {x['rsid']: x for x in json.loads((BASE / 'inputs/cases.json').read_text())}
meta = json.loads((BASE / 'inputs/manifest.json').read_text())
t = pd.read_csv(BASE / 'inputs/transcripts.tsv', sep='\t')
t['stable_id'] = t.stable_transcript_id.fillna(t.transcript_id.str.split('.').str[0])
assert not t.stable_id.dropna().duplicated().any()
tx = t.set_index('stable_id')
selected = ['CAGE:HOMEZ:23286131:-','CAGE:RNF212B:23237935:+',
            'CAGE:TK1:78187051:-','CAGE:AFMID:78187361:+',
            'CAGE:HK1:69315784:+','CAGE:HK1:69318846:+']
# Full endpoint rows preserve all competitors and missing values.
joined = f.merge(e.drop(columns=['rsid','gene','scorer','strand']), on='endpoint_id', how='left', validate='many_to_one')
assert len(joined)==len(f) and joined.gene_id.notna().all()
joined.to_csv(OUT / 'all_endpoint_evidence.tsv', sep='\t', index=False)
bridge, ledger = [], []
api = pd.read_csv(ROOT/'reports/two_case_splicing_20261107/analysis/expression.tsv.gz',sep='\t')
for endpoint in selected:
    ep=e[e.endpoint_id.eq(endpoint)].iloc[0]
    rs=ep.rsid; case=cases[rs]
    p=f[f.endpoint_id.eq(endpoint)]
    motif=p[p.group.eq('motif_span')].iloc[0]; flank=p[p.group.eq('flank')].iloc[0]
    assert len(p)==2 and motif.contexts==flank.contexts==3
    mapped=[]
    for tid in ep.transcript_ids.split(';'):
        stable=tid.split('.')[0]
        q=tx.loc[stable] if stable in tx.index else None
        old_tss=q.tss0 if q is not None else np.nan
        state=('not_quantified' if q is None else 'old_TSS_missing_annotation_bridge' if pd.isna(old_tss)
               else 'TSS_changed' if int(old_tss)!=int(ep.tss0) else 'TSS_coordinate_agrees')
        b=dict(rsid=rs,gene=ep.gene,endpoint_id=endpoint,current_transcript=tid,
            current_tss0=int(ep.tss0),measured_transcript_rep1=None if q is None else q.rep1_transcript_id,
            measured_transcript_rep2=None if q is None else q.rep2_transcript_id,
            old_tss0=old_tss,bridge_status=state,
            rep1_TPM=None if q is None else q.rep1_TPM,rep2_TPM=None if q is None else q.rep2_TPM,
            caveat='Transcript abundance is not a direct measurement of TSS initiation or allele-specific expression')
        bridge.append(b)
        if q is not None and (pd.notna(q.rep1_TPM) or pd.notna(q.rep2_TPM)):mapped.append(b)
    rna=f[f.rsid.eq(rs)&f.gene.eq(ep.gene)&f.scorer.eq('RNA_SEQ')&f.group.eq('motif_span')]
    assert len(rna)==2
    # Direct API comparison is allowed only for the exact same CAGE interval/strand.
    a=api[api.rsid.eq(rs)&api.gene.eq(ep.gene)&api['head'].eq('CAGE')&api.endpoint.isin(ep.transcript_ids.split(';'))]
    a=a.drop_duplicates(['shift','REF','ALT'])
    sign=1 if motif.baseline_min>0 else -1 if motif.baseline_max<0 else 0
    locus=int(case['pos'])-1
    distance=(locus-int(ep.tss0))*(1 if ep.strand=='+' else -1)
    ledger.append(dict(rsid=rs,variant_key=case['variant_key'],gene=ep.gene,
        endpoint_id=endpoint,transcript_ids=ep.transcript_ids,chrom=ep.chrom,tss1=int(ep.tss0)+1,strand=ep.strand,
        SNP_relative_to_TSS_transcription_bp=distance,CAGE_window_start0=ep.intervals[0][0],CAGE_window_end0=ep.intervals[0][1],
        footprint_id=case['footprint_id'],fp_start0=case['fp_start0'],fp_end0=case['fp_end0'],
        motif_edit_families=';'.join(meta['motifs'][rs]),competing_TFs=case['usable_TFs'],
        local_CAGE_original_sign=sign,motif_attenuation_min=motif.fraction_min,motif_attenuation_max=motif.fraction_max,
        flank_attenuation_min=flank.fraction_min,flank_attenuation_max=flank.fraction_max,
        motif_edits_stable_across_shifts=int(motif.stable_attenuators),motif_edits_total=int(motif.intended_edits),
        RNA_motif_attenuation_min=rna.fraction_min.min(),RNA_motif_attenuation_max=rna.fraction_max.max(),
        RNA_endpoint_is_transcript_specific=False,
        quantified_transcripts=len(mapped),intended_transcripts=len(ep.transcript_ids.split(';')),TPM_sum_is_partial=len(mapped)<len(ep.transcript_ids.split(';')),mapped_TPM_rep1=sum(x['rep1_TPM'] for x in mapped if pd.notna(x['rep1_TPM'])) if any(pd.notna(x['rep1_TPM']) for x in mapped) else None,
        mapped_TPM_rep2=sum(x['rep2_TPM'] for x in mapped if pd.notna(x['rep2_TPM'])) if any(pd.notna(x['rep2_TPM']) for x in mapped) else None,
        mapping_states=';'.join(sorted(set(x['bridge_status'] for x in bridge if x['endpoint_id']==endpoint))),
        api_same_CAGE_endpoint_available=len(a)==3,
        api_CAGE_ALT_REF_min=a.ratio_ALT_REF.min() if len(a)==3 else None,
        api_CAGE_ALT_REF_max=a.ratio_ALT_REF.max() if len(a)==3 else None,
        api_direction_agrees=bool(np.all(np.sign(a.ALT-a.REF)==sign)) if len(a)==3 and sign else None,
        splice_under_motif_edit='not_predicted',
        conclusion_scope='motif edits tested CAGE at this TSS and gene exon-union RNA; edited isoform/splicing not directly tested'))
ledger=pd.DataFrame(ledger)
ledger.to_csv(OUT/'promoter_transcript_ledger.tsv',sep='\t',index=False)
pd.DataFrame(bridge).to_csv(OUT/'transcript_expression_bridges.tsv',sep='\t',index=False)
# Record overlapping CAGE windows explicitly, including opposite-strand promoters.
overlap=[]
for i,a in ledger.iterrows():
    for k,b in ledger.iterrows():
        if k<=i or a.rsid!=b.rsid:continue
        width=max(0,min(a.CAGE_window_end0,b.CAGE_window_end0)-max(a.CAGE_window_start0,b.CAGE_window_start0))
        if width:overlap.append(dict(endpoint_a=a.endpoint_id,endpoint_b=b.endpoint_id,overlap_bp=width,same_strand=a.strand==b.strand,
            caveat='Shared sequence context; opposite-strand tracks are distinct but not independent biological validation'))
pd.DataFrame(overlap).to_csv(OUT/'CAGE_window_overlaps.tsv',sep='\t',index=False)

interpretations={
 'rs10133795':('GATA/TAL1-related motif-region dependence at HOMEZ and RNF212B predicted promoters',
    'HOMEZ transcript abundance maps by stable IDs; older TSS annotation missing. RNF212B selected promoter TPM zero in available mapped transcripts. Neither unique target nor TF resolved.',
    'not_assessed'),
 'rs144204502':('E2F/TFDP-related sequence dependence at opposing TK1 and AFMID promoters',
    'Both targets respond; opposite-strand CAGE windows overlap 191 bp. Small cryptic donor usage increase lacks gained junction support. Independent splice mechanism weak.',
    'expression_linked_junction_change_favored'),
 'rs187500777':('AP-1-related motif dependence at an expressed alternative HK1 promoter',
    'Exact alternative TSS matches the splice audit. Alternative first-exon/junction redistribution is predicted for focal REF/ALT, but not yet directly tested under motif edits. Other targets and TFs retained.',
    'promoter_associated_transcript_redistribution_favored')}
original=pd.read_csv(OLD/'original_evidence_preserved.tsv',sep='\t',dtype=str,keep_default_na=False)
assert original.rsid.is_unique and set(original.rsid)==set(cases)
overlay=original.copy()
for col,idx in [('promoter_20261109_interpretation',0),('promoter_20261109_limitations',1),('splice_20261109_interpretation',2)]:
    overlay[col]=overlay.rsid.map(lambda rs:interpretations[rs][idx])
overlay['local_splice_20261109_status']='recovery_submitted_not_collected'
overlay.to_csv(OUT/'three_cases_preserved_evidence_overlay.tsv',sep='\t',index=False)
reread=pd.read_csv(OUT/'three_cases_preserved_evidence_overlay.tsv',sep='\t',dtype=str,keep_default_na=False)
assert reread[original.columns].equals(original)

fig,ax=plt.subplots(figsize=(10,5.5))
for i,r in ledger.iterrows():
    for offset,prefix,color in [(-.12,'motif','#265e96'),(.12,'flank','#999999')]:
        lo=r[prefix+'_attenuation_min']*100;hi=r[prefix+'_attenuation_max']*100
        ax.plot([lo,hi],[i+offset]*2,color=color,lw=3)
        ax.plot((lo+hi)/2,i+offset,'o',color=color,label=prefix if i==0 else None)
ax.set_yticks(range(len(ledger)),[f"{r.rsid} · {r.gene}\nTSS {r.tss1:,} ({r.strand})" for _,r in ledger.iterrows()])
ax.invert_yaxis();ax.axvline(0,color='black',lw=.7);ax.legend(frameon=False,loc='lower right')
ax.set_xlabel('Attenuation of predicted allelic CAGE contrast (%)')
ax.set_title('Motif edits connect to specific promoter windows',loc='left',fontweight='bold')
ax.spines[['top','right']].set_visible(False)
fig.text(.02,.015,'Ranges: three forward input shifts; not confidence intervals or expression-reduction percentages.\nOne frozen local AlphaGenome checkpoint; no direct isoform/splicing prediction under motif edits.',fontsize=9)
fig.tight_layout(rect=(0,.08,1,1))
for ext in ['png','pdf','svg']:fig.savefig(OUT/f'promoter_motif_comparison.{ext}',dpi=170)
plt.close(fig)
# Freeze input hashes and verify historical checksums rather than relying on filenames.
oldval=json.loads((OLD/'VALIDATION.json').read_text())
for path,digest in oldval['source_sha256'].items():assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==digest,path
inputs=[source,BASE/'inputs/endpoints.json',BASE/'inputs/transcripts.tsv',BASE/'inputs/cases.json',BASE/'inputs/manifest.json',OLD/'original_evidence_preserved.tsv']
validation=dict(status='passed',old_columns_preserved=len(original.columns),old_rows_preserved=len(original),
    historical_hashes_unchanged=len(oldval['source_sha256']),all_endpoint_rows=len(joined),selected_promoters=len(ledger),
    all_competitor_genes=int(joined[['rsid','gene']].drop_duplicates().shape[0]),
    sources={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
    new_model_inference_for_ledger=False,genetic_QC_overridden=False,
    limitations='No motif-edit splice/isoform readout; shared checkpoint; no reverse complement or biological validation')
(OUT/'VALIDATION.json').write_text(json.dumps(validation,indent=2)+'\n')
print(ledger[['rsid','gene','tss1','mapping_states','mapped_TPM_rep1','mapped_TPM_rep2','api_same_CAGE_endpoint_available','api_direction_agrees']].to_string(index=False))
print(json.dumps({k:v for k,v in validation.items() if k!='sources'}))
