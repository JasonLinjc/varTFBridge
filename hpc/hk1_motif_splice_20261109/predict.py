"""HK1 conditional motif ISM: targeted RNA, splice sites and fixed-basis junctions."""
import argparse
import hashlib
import json
import os
import sys
import time
import traceback
from pathlib import Path
import numpy as np
import pandas as pd
from prepare import ROOT, PREV, SPLICE, OLD, prepare, sha
sys.path.insert(0,str(OLD))
import predict_significant_local as old

def read(p):return json.loads(Path(p).read_text())
def seqsha(s):return hashlib.sha256(s.encode()).hexdigest()
def logdiff(a,b):return float(np.max(np.abs(np.log2(1+a)-np.log2(1+b))))

def main(args):
    if args.mode=='gate' and not (ROOT/'inputs').exists():prepare()
    inp=ROOT/'inputs';m=read(inp/'manifest.json')
    for name,digest in m['files'].items():assert sha(inp/name)==digest,name
    if args.mode=='production':assert read(ROOT/'gate/receipt.json')['status']=='passed'
    out=ROOT/'gate' if args.mode=='gate' else ROOT/'predictions'/str(args.task)
    out.mkdir(parents=True,exist_ok=False)
    receipt=dict(status='running',job_id=os.environ.get('SLURM_JOB_ID'),task=args.task,mode=args.mode,
                 manifest_sha256=sha(inp/'manifest.json'),script_sha256=sha(__file__),route=m['route'])
    begin=time.time()
    try:
        tasks=read(inp/'hk1_tasks.json');pos=pd.read_csv(inp/'hk1_positions.tsv',sep='\t',keep_default_na=False)
        endpoints=read(inp/'rna_endpoints.json');sitepos=np.load(inp/'site_positions0.npy')
        frozen=read(OLD/'manifest.json');p=old.Predictor(frozen,read(OLD/'tracks.json'));torch=p.torch
        assert frozen['checkpoint_sha256']==m['checkpoint_sha256']
        for f,digest in m['baseline_hashes'].items():assert sha(f)==digest
        # Check metadata identities instead of borrowing indices across heads.
        catalog=read(frozen['metadata'])
        for head,ids in [('RNA_SEQ',m['RNA_tracks']),('SPLICE_SITE_USAGE',m['usage_tracks'])]:
            tracks=[r for r in catalog if r['output_type']==head and r['local_index'] in ids]
            assert len(tracks)==2 and all(r['cell_type']=='K562' and r['strand']=='+' for r in tracks),(head,tracks)
        assert p.model.splice_sites_junction_head._num_tissues==367
        # Junction catalog is absent; frozen source uses positive then negative 367-tissue blocks.
        # Same K562 tissue ordering was checked against official API in the focal-variant audit.
        receipt['junction_track_provenance']='usage catalog ordering + frozen junction head 367-tissue blocks; catalog has no standalone junction records'
        sequences=read(inp/'sequences.json')
        endpoints_for_old=read(inp/'endpoints.json')
        orig=next(e for e in endpoints_for_old if e['rsid']=='rs187500777' and e['endpoint_id']=='RNA_SEQ:HK1')
        assert orig['intervals']==next(e['intervals'] for e in endpoints if e['id']=='HK1_gene_exon_union')
        donors=sitepos[0];acceptors=sitepos[1]
        valid=(donors[:,None]>=69269983)&(acceptors[None,:]<69403496)&(donors[:,None]<acceptors[None,:])&(acceptors[None,:]>=69269983)
        assert valid.any()
        selected_sites=sorted(set(int(x) for x in np.concatenate([donors,acceptors]) if x>=0))
        np.save(out/'valid_junction_mask.npy',valid)
        (out/'selected_sites0.json').write_text(json.dumps(selected_sites))
        receipt.update(checkpoint_sha256=frozen['checkpoint_sha256'],hardware=p.stats(),numerical_diagnostics=[])

        def sequence(task):
            start=old.interval_start(69315762)+task['shift'];ref=old.padded_sequence(p.fasta,'chr10',start)
            focal=69315761-start;assert ref[focal]=='A'
            seq=ref if task['background']=='REF' else ref[:focal]+'G'+ref[focal+1:]
            assert seqsha(seq)==sequences[task['source_task_id']]['sequence_sha256']
            return start,seq

        def predict(seq,start):
            fixed=np.where(sitepos>=0,sitepos-start,-1)
            fixed_t=torch.from_numpy(fixed).unsqueeze(0).cuda()
            x=torch.from_numpy(p.lut[np.frombuffer(seq.encode(),dtype=np.uint8)]).unsqueeze(0).cuda()
            with torch.inference_mode():
                sp=p.model.predict(x,organism_index=0,heads=('splice_sites','splice_site_usage','splice_junctions'),resolutions=(1,),channels_last=True,splice_site_positions=fixed_t)
                lo,hi=69269983-start,69403496-start
                probs=sp['splice_sites']['probs'][0,lo:hi].float()
                assert probs.shape==(hi-lo,5) and torch.isfinite(probs).all() and (probs>=0).all() and (probs<=1).all()
                sumerr=float((probs.double().sum(-1)-1).abs().max().cpu())
                assert sumerr<=m['probability_tolerance'],('rounded probability sum',sumerr)
                idx=torch.tensor([q-start for q in selected_sites],device='cuda')
                sites=sp['splice_sites']['probs'][0,idx,:2].float().cpu().numpy()
                usage=sp['splice_site_usage']['predictions'][0,idx][:,m['usage_tracks']].float().cpu().numpy()
                junction=sp['splice_junctions']['pred_counts'][0][...,m['junction_tracks']].float().cpu().numpy()
                assert junction.shape==(sitepos.shape[1],sitepos.shape[1],2)
                assert np.isfinite(usage).all() and (usage>=0).all() and (usage<=1).all()
                assert np.isfinite(junction).all() and (junction>=0).all()
                del sp,probs,idx,fixed_t
                rna=p.model.predict(x,organism_index=0,heads=('rna_seq',),resolutions=(1,),channels_last=True)['rna_seq'][1]
                vals=[]
                for ep in endpoints:
                    assert all(start<=a<b<=start+old.LENGTH for a,b in ep['intervals'])
                    vals.append([sum(float(rna[0,a-start:b-start,k].float().sum().cpu()) for a,b in ep['intervals']) for k in m['RNA_tracks']])
                rna_sum=np.array(vals)
                assert np.isfinite(rna_sum).all() and (rna_sum>=0).all()
                del rna,x
            return dict(sites=sites,usage=usage,junction=junction,rna=rna_sum),sumerr

        def compare(a,b):return max(logdiff(a[k],b[k]) for k in a)
        def baseline_checks(task,start,seq,base):
            repeat,err=predict(seq,start)
            repeat_error=compare(base,repeat);assert repeat_error<=m['repeat_max_logdiff'],repeat_error
            oldnp=np.load(SPLICE/f"shift_{task['shift']:+d}.npz")
            indices=np.array(selected_sites)-int(oldnp['start0'])
            historical_usage_error=float(np.max(np.abs(base['usage']-oldnp[task['background']+'_usage'][indices,:2])))
            assert historical_usage_error<=m['historical_usage_max_abs'],historical_usage_error
            prior=PREV/'predictions'/str(task['source_task_id'])
            tab=pd.read_csv(prior/'endpoints.tsv',sep='\t');priornp=np.load(prior/'predictions.npz')
            row=next(i for i,e in enumerate(endpoints) if e['id']=='HK1_gene_exon_union')
            errors=[]
            for k,track in enumerate(m['RNA_tracks']):
                index=tab.index[(tab.endpoint_id=='RNA_SEQ:HK1')&(tab.track_index==track)].tolist();assert len(index)==1
                errors.append(logdiff(np.array(base['rna'][row,k]),np.array(priornp['baseline_sum'][index[0]])))
            assert max(errors)<=2e-5,errors
            return dict(repeat_max_logdiff=repeat_error,historical_usage_max_abs=historical_usage_error,historical_gene_RNA_max_logdiff=max(errors))

        def controls(task):
            start,seq=sequence(task);base,err=predict(seq,start)
            checks=baseline_checks(task,start,seq,base)
            opposite=next(t for t in tasks if t['shift']==task['shift'] and t['background']!=task['background'])
            _,other=sequence(opposite);focal=69315761-start
            swapped=seq[:focal]+other[focal]+seq[focal+1:];assert swapped==other
            swap,er=predict(swapped,start);checks['reciprocal_sequence_exact']=True
            # Validate reciprocal output against frozen usage and RNA baselines too.
            checks['reciprocal_baseline']=baseline_checks(opposite,start,other,swap)
            for group in ['motif_span','flank']:
                position=int(pos[pos.group.eq(group)].iloc[0].pos0);i=position-start
                identity=seq[:i]+seq[i]+seq[i+1:];assert identity==seq
                same,er=predict(identity,start);d=compare(base,same)
                assert d<=m['repeat_max_logdiff'];checks[group+'_identity_max_logdiff']=d
            return start,seq,base,checks

        def save_arrays(path,baseline,mutants):
            values={'baseline_'+k:v for k,v in baseline.items()}
            if mutants:
                values.update({'mutant_'+k:np.stack([r[k] for r in mutants]) for k in baseline})
            old.atomic_npz(path,**values)

        if args.mode=='gate':
            task=next(t for t in tasks if t['shift']==0 and t['background']=='REF')
            start,seq,base,checks=controls(task)
            for group in ['motif_span','flank']:
                row=pos[pos.group.eq(group)].iloc[0];idx=int(row.pos0)-start;to=next(b for b in 'ACGT' if b!=seq[idx])
                val,err=predict(seq[:idx]+to+seq[idx+1:],start)
                receipt['numerical_diagnostics'].append(dict(group=group,sum_error=err))
            save_arrays(out/'baseline.npz',base,[])
            receipt.update(status='passed',controls=checks)
        else:
            task=tasks[args.task];start,seq,base,checks=controls(task)
            prior_dir=PREV/'predictions'/str(task['source_task_id'])
            prior_mut=pd.read_csv(prior_dir/'mutations.tsv',sep='\t').set_index(['pos0','to_base'])
            assert prior_mut.index.is_unique
            records=[];mutants=[]
            for row in pos.to_dict('records'):
                idx=int(row['pos0'])-start;assert seq[idx]==row['reference_base'] and row['pos0']!=69315761
                for to in 'ACGT':
                    if to==seq[idx]:continue
                    edited=seq[:idx]+to+seq[idx+1:];h=seqsha(edited)
                    assert h==prior_mut.loc[(row['pos0'],to),'sequence_sha256']
                    val,err=predict(edited,start);mutants.append(val)
                    records.append(dict(**row,to_base=to,background=task['background'],shift=task['shift'],sequence_sha256=h,probability_sum_error=err))
                save_arrays(out/'predictions.npz',base,mutants)
                pd.DataFrame(records).to_csv(out/'mutations.tsv',sep='\t',index=False)
                print(task['task_id'],len(records),'/87',flush=True)
            assert len(records)==87
            receipt.update(status='complete',controls=checks,mutants=len(records),task_definition=task,baseline_sequence_sha256=seqsha(seq))
        receipt['seconds']=time.time()-begin
        (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    except Exception as exc:
        receipt.update(status='failed',error=repr(exc),traceback=traceback.format_exc(),seconds=time.time()-begin)
        (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
        raise

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--mode',choices=['gate','production'],required=True);ap.add_argument('--task',type=int,default=0)
    main(ap.parse_args())
