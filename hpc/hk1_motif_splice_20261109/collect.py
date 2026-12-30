"""Collect paired HK1 motif perturbations with explicit denominators and controls."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from prepare import ROOT, PREV, sha


def read(p):return json.loads(Path(p).read_text())

def main():
    out=ROOT/'collected';out.mkdir(exist_ok=False)
    inp=ROOT/'inputs';m=read(inp/'manifest.json');tasks=read(inp/'hk1_tasks.json')
    status=[]
    for task in tasks:
        f=ROOT/'predictions'/str(task['task_id'])/'receipt.json'
        r=read(f) if f.exists() else {'status':'missing'}
        status.append(dict(task=task['task_id'],shift=task['shift'],background=task['background'],status=r['status']))
    (out/'task_status.json').write_text(json.dumps(status,indent=2)+'\n')
    if not all(r['status']=='complete' for r in status):
        (out/'VALIDATION.json').write_text(json.dumps(dict(status='incomplete',tasks=status,missing_not_zero=True),indent=2)+'\n')
        return
    ep=read(inp/'rna_endpoints.json');sitepos=np.load(inp/'site_positions0.npy');edges=read(inp/'annotated_edges.json')
    allrows=[];sourcehash={}
    def extract(task):
        d=ROOT/'predictions'/str(task['task_id']);rec=read(d/'receipt.json')
        sourcehash[str(d/'receipt.json')]=sha(d/'receipt.json')
        z=np.load(d/'predictions.npz');mut=pd.read_csv(d/'mutations.tsv',sep='\t')
        assert len(mut)==87 and not mut.duplicated(['pos0','to_base']).any()
        selected=read(d/'selected_sites0.json');mask=np.load(d/'valid_junction_mask.npy')
        values=[];descriptions=[]
        for i,e in enumerate(ep):
            for k,track in enumerate(['polyA','totalRNA']):
                descriptions.append(dict(endpoint=e['id'],readout='RNA_sum',track=track,transform='log2_1plus'))
                values.append(np.concatenate([[z['baseline_rna'][i,k]],z['mutant_rna'][:,i,k]]))
        for donor,label in [(69316013,'alt_first_donor'),(69319009,'mane_first_donor'),(69343826,'shared_first_acceptor')]:
            idx=selected.index(donor)
            for k,track in enumerate(['polyA','totalRNA']):
                descriptions.append(dict(endpoint=label,readout='site_usage',track=track,transform='identity'))
                values.append(np.concatenate([[z['baseline_usage'][idx,k]],z['mutant_usage'][:,idx,k]]))
        junction=np.concatenate([z['baseline_junction'][None,...],z['mutant_junction']],axis=0)
        signal=np.where(mask[None,:,:,None],junction,0)
        for start,end in edges:
            donor=start-1;acceptor=end
            di=np.flatnonzero(sitepos[0]==donor);ai=np.flatnonzero(sitepos[1]==acceptor)
            assert len(di)==len(ai)==1,(start,end)
            di,ai=int(di[0]),int(ai[0])
            label='alt_first_junction' if (start,end)==(69316014,69343826) else 'mane_first_junction' if (start,end)==(69319010,69343826) else f'annotated_junction_{start}_{end}'
            for k,track in enumerate(['polyA','totalRNA']):
                num=signal[:,di,ai,k]
                for readout,v,transform in [('junction_count',num,'log2_1plus'),
                    ('same_donor_share',np.divide(num,signal[:,di,:,k].sum(1),out=np.full(88,np.nan),where=signal[:,di,:,k].sum(1)>0),'identity'),
                    ('same_acceptor_share',np.divide(num,signal[:,:,ai,k].sum(1),out=np.full(88,np.nan),where=signal[:,:,ai,k].sum(1)>0),'identity')]:
                    descriptions.append(dict(endpoint=label,readout=readout,track=track,transform=transform));values.append(v)
        # Reuse exact sequence-matched CAGE predictions; do not count as new inference.
        prior=PREV/'predictions'/str(task['source_task_id']);pz=np.load(prior/'predictions.npz')
        pm=pd.read_csv(prior/'mutations.tsv',sep='\t');pt=pd.read_csv(prior/'endpoints.tsv',sep='\t')
        assert np.array_equal(mut.sequence_sha256.to_numpy(),pm.sequence_sha256.to_numpy())
        for endpoint,label in [('CAGE:HK1:69315784:+','alt_promoter_CAGE'),('CAGE:HK1:69318846:+','mane_promoter_CAGE')]:
            ix=pt.index[(pt.endpoint_id==endpoint)&(pt.track_index==150)].tolist();assert len(ix)==1
            descriptions.append(dict(endpoint=label,readout='CAGE_sum_reused',track='CAGE',transform='log2_1plus'))
            values.append(np.concatenate([[pz['baseline_sum'][ix[0]]],pz['mutant_sum'][:,ix[0]]]))
        return mut,descriptions,np.stack(values,axis=1)
    for shift in [-128,0,128]:
        ref=next(t for t in tasks if t['shift']==shift and t['background']=='REF')
        alt=next(t for t in tasks if t['shift']==shift and t['background']=='ALT')
        mr,desc,r=extract(ref);ma,adesc,a=extract(alt)
        assert desc==adesc and mr[['pos0','to_base','group']].equals(ma[['pos0','to_base','group']])
        for k,d in enumerate(desc):
            rr=r[:,k];aa=a[:,k]
            fr=np.log2(1+rr) if d['transform']=='log2_1plus' else rr
            fa=np.log2(1+aa) if d['transform']=='log2_1plus' else aa
            d0=fa[0]-fr[0];dm=fa[1:]-fr[1:]
            interaction=(fa[1:]-fa[0])-(fr[1:]-fr[0])
            assert np.allclose(interaction,dm-d0,atol=1e-12,equal_nan=True)
            for i,row in enumerate(mr.to_dict('records')):
                allrows.append(dict(shift=shift,pos0=row['pos0'],to_base=row['to_base'],group=row['group'],side=row['side'],**d,
                    baseline_REF=rr[0],baseline_ALT=aa[0],mutant_REF=rr[i+1],mutant_ALT=aa[i+1],
                    baseline_contrast=d0,edited_contrast=dm[i],interaction=interaction[i],
                    absolute_attenuation=abs(d0)-abs(dm[i]),
                    fractional_attenuation=(abs(d0)-abs(dm[i]))/abs(d0) if abs(d0)>1e-5 else np.nan,
                    weak_baseline=abs(d0)<=1e-5))
    frame=pd.DataFrame(allrows);assert not frame.duplicated(['shift','pos0','to_base','endpoint','readout','track']).any()
    frame.to_csv(out/'per_edit_effects.tsv.gz',sep='\t',index=False)
    keys=['shift','endpoint','readout','track','transform','group']
    summary=frame.groupby(keys,dropna=False).agg(edits=('pos0','size'),baseline_contrast=('baseline_contrast','first'),
        baseline_REF=('baseline_REF','first'),baseline_ALT=('baseline_ALT','first'),
        mean_absolute_attenuation=('absolute_attenuation','mean'),mean_fractional_attenuation=('fractional_attenuation','mean'),
        mean_REF_signal=('mutant_REF','mean'),mean_ALT_signal=('mutant_ALT','mean'),weak_baseline=('weak_baseline','first')).reset_index()
    summary.to_csv(out/'all_endpoint_summary.tsv.gz',sep='\t',index=False)
    primary=['alt_first_exon','mane_first_exon','shared_exon_union','HK1_gene_exon_union','alt_first_donor','mane_first_donor',
             'shared_first_acceptor','alt_first_junction','mane_first_junction','alt_promoter_CAGE','mane_promoter_CAGE']
    summary[summary.endpoint.isin(primary)].to_csv(out/'primary_summary.tsv',sep='\t',index=False)
    # Explicit TSS-intersecting flank sensitivity; no post hoc dropping from primary set.
    flank=frame[frame.group.eq('flank')].copy()
    flank['flank_class']=np.where(flank.pos0.ge(69315784),'TSS_or_first_exon','upstream_of_TSS')
    flank.groupby(['shift','endpoint','readout','track','flank_class'],dropna=False).agg(
        edits=('pos0','size'),mean_absolute_attenuation=('absolute_attenuation','mean'),
        mean_fractional_attenuation=('fractional_attenuation','mean')).reset_index().to_csv(out/'flank_TSS_sensitivity.tsv.gz',sep='\t',index=False)
    validation=dict(status='complete',tasks=6,mutant_contexts=522,paired_edit_contexts=261,endpoint_rows=len(frame),
        sequence_match_to_prior_CAGE_verified=True,paired_effect_identity_verified=True,controls='all task receipts complete with repeated/identity/reciprocal checks',
        original_QC_modified=False,source_sha256=sourcehash,relative_shares='descriptive within frozen basis; not validated PSI',
        direction='ALT minus REF; count endpoints log2(1+signal), probabilities and shares untransformed',
        caveat='same model outputs, not independent biological validation; motif regions overlap multiple TF motifs; flank includes TSS')
    (out/'VALIDATION.json').write_text(json.dumps(validation,indent=2)+'\n')
    print(json.dumps({k:v for k,v in validation.items() if k!='source_sha256'}))

if __name__=='__main__':main()
