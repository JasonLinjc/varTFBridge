"""Expression-endpoint ISM on frozen motif/flank positions and allele backgrounds."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import traceback

import numpy as np
import pandas as pd

B=Path('/__vartfbridge__/work/varTFBridge')
SOURCE=B/'foodie_three_case_ism_20261106'
OLD=B/'erythroid14_gwfm_missing_local_alphagenome_20260920'
sys.path.insert(0,str(OLD))
import predict_significant_local as old


def read(path):
    return json.loads(path.read_text())


def sequence_hash(seq):
    return hashlib.sha256(seq.encode()).hexdigest()


def max_logdiff(a,b):
    assert np.array_equal(np.isnan(a),np.isnan(b))
    good=np.isfinite(a)&np.isfinite(b)
    assert good.any()
    return float(np.max(np.abs(np.log2(1+a[good])-np.log2(1+b[good]))))


def main(args):
    root=args.root; inputs=root/'inputs'
    manifest=read(inputs/'manifest.json')
    for name,digest in manifest['files'].items():
        assert old.sha(inputs/name)==digest,name
    if args.mode=='production':
        assert read(root/'gate/receipt.json')['status']=='passed'
    out=root/'gate' if args.mode=='gate' else root/'predictions'/str(args.task)
    out.mkdir(parents=True,exist_ok=False)
    receipt=dict(status='running',job_id=os.environ.get('SLURM_JOB_ID'),task=args.task,mode=args.mode,
                 script_sha256=old.sha(__file__),manifest_sha256=old.sha(inputs/'manifest.json'),
                 route=manifest['route'])
    begin=time.time()
    try:
        cases=read(inputs/'cases.json'); tracks=read(inputs/'expression_tracks.json')
        endpoints=read(inputs/'endpoints.json')
        positions=pd.read_csv(inputs/'positions.tsv',sep='\t',keep_default_na=False)
        tasks=read(inputs/'tasks.json');seqmeta=read(inputs/'sequences.json')
        frozen=read(OLD/'manifest.json')
        p=old.Predictor(frozen,read(OLD/'tracks.json'))
        old.check_resources(frozen,tracks)
        torch=p.torch
        for scorer,head in [('CAGE','cage'),('RNA_SEQ','rna_seq')]:
            ids=[t['track_index'] for t in tracks if t['scorer']==scorer]
            buffers=[b for n,b in p.model.heads[head].named_buffers() if 'track_means' in n]
            assert buffers
            for buf in buffers:
                assert torch.isfinite(buf[0,ids]).all() and (buf[0,ids]>0).all()
        receipt.update(checkpoint_sha256=frozen['checkpoint_sha256'],source_runner_sha256=old.sha(OLD/'predict_significant_local.py'))
        print('loaded',p.stats(),flush=True)

        def prepare(task):
            case=cases[task['case_index']]
            start=old.interval_start(case['pos'])+task['shift']
            seq=old.padded_sequence(p.fasta,case['chrom'],start)
            focal=case['pos']-1-start
            assert seq[focal]==case['ref']
            if task['background']=='ALT':
                seq=seq[:focal]+case['alt']+seq[focal+1:]
            assert sequence_hash(seq)==seqmeta[task['task_id']]['sequence_sha256']
            rows=[]
            for scorer in ['CAGE','RNA_SEQ']:
                for e in endpoints:
                    if e['rsid']!=case['rsid'] or e['scorer']!=scorer:
                        continue
                    total=sum(b-a for a,b in e['intervals'])
                    covered=sum(max(0,min(b,start+old.LENGTH)-max(a,start)) for a,b in e['intervals'])
                    for t in tracks:
                        if t['scorer']==scorer and t['strand'] in (e['strand'],'.'):
                            rows.append(dict(**e,track_index=t['track_index'],track_name=t['name'],
                                             track_strand=t['strand'],total_bp=total,covered_bp=covered,
                                             coverage_status='full' if total==covered else 'partial_or_outside'))
            return case,start,seq,rows

        def predict(seq,start,rows):
            result=np.full(len(rows),np.nan,dtype=np.float64)
            for scorer,head in [('CAGE','cage'),('RNA_SEQ','rna_seq')]:
                x=torch.from_numpy(p.lut[np.frombuffer(seq.encode(),dtype=np.uint8)]).unsqueeze(0).cuda()
                with torch.inference_mode():
                    pred=p.model.predict(x,organism_index=0,heads=(head,),resolutions=(1,),channels_last=True)
                    for i,row in enumerate(rows):
                        if row['scorer']!=scorer or row['coverage_status']!='full':
                            continue
                        pieces=[pred[head][1][0,a-start:b-start,row['track_index']].float() for a,b in row['intervals']]
                        assert all(torch.isfinite(y).all() and (y>=0).all() for y in pieces)
                        result[i]=float(torch.stack([y.sum() for y in pieces]).sum().cpu())
                    del pred,x
            assert all(np.isfinite(result[i])==(r['coverage_status']=='full') for i,r in enumerate(rows))
            return result

        def historical(task,rows,background=None):
            df=pd.read_csv(SOURCE/'expression'/str(task['case_index'])/'expression.tsv.gz',sep='\t')
            bg=background or task['background']
            df=df[df.background.eq(bg)&df['shift'].eq(task['shift'])].set_index(['endpoint_id','track_index'])
            assert df.index.is_unique and len(df)==len(rows)
            return np.array([df.loc[(r['endpoint_id'],r['track_index']),'signal_sum'] for r in rows])

        def controls(task,case,start,seq,rows,baseline):
            repeat=predict(seq,start,rows)
            assert np.array_equal(repeat,baseline,equal_nan=True)
            focal=case['pos']-1-start
            opposite='ALT' if task['background']=='REF' else 'REF'
            base=case['alt'] if opposite=='ALT' else case['ref']
            swapped=seq[:focal]+base+seq[focal+1:]
            swap=predict(swapped,start,rows)
            swap_error=max_logdiff(swap,historical(task,rows,opposite))
            base_error=max_logdiff(baseline,historical(task,rows))
            assert max(base_error,swap_error)<=2e-5
            identities=[]
            for group in ['motif_span','flank']:
                pos=int(positions[positions.rsid.eq(case['rsid'])&positions.group.eq(group)].iloc[0].pos0)
                idx=pos-start
                identity=seq[:idx]+seq[idx]+seq[idx+1:]
                assert identity==seq
                ident=predict(identity,start,rows)
                assert np.array_equal(ident,baseline,equal_nan=True)
                identities.append(dict(group=group,pos0=pos,sequence_sha256=sequence_hash(identity),max_logdiff=0.))
            return dict(historical_baseline_max_logdiff=base_error,reciprocal_swap_max_logdiff=swap_error,
                        duplicate_baseline_max_logdiff=0.,identity_edits=identities),swap

        if args.mode=='gate':
            control_rows=[]
            for ci in range(3):
                task=next(t for t in tasks if t['case_index']==ci and t['shift']==0 and t['background']=='REF')
                case,start,seq,rows=prepare(task)
                baseline=predict(seq,start,rows)
                checks,swap=controls(task,case,start,seq,rows,baseline)
                # Smoke-test a real non-focal edit in both classes, without
                # interpreting nonzero responses as validation of biology.
                for group in ['motif_span','flank']:
                    pos=int(positions[positions.rsid.eq(case['rsid'])&positions.group.eq(group)].iloc[0].pos0)
                    idx=pos-start; base=next(b for b in 'ACGT' if b!=seq[idx])
                    val=predict(seq[:idx]+base+seq[idx+1:],start,rows)
                    assert np.array_equal(np.isnan(val),np.isnan(baseline))
                control_rows.append(dict(rsid=case['rsid'],**checks))
            receipt.update(status='passed',controls=control_rows)
        else:
            task=tasks[args.task];case,start,seq,rows=prepare(task)
            pd.DataFrame(rows).to_csv(out/'endpoints.tsv',sep='\t',index=False)
            baseline=predict(seq,start,rows)
            checks,swap=controls(task,case,start,seq,rows,baseline)
            records=[];values=[]
            selected=positions[positions.rsid.eq(case['rsid'])]
            for position in selected.to_dict('records'):
                pos=position['pos0'];idx=pos-start
                assert pos!=case['pos']-1 and seq[idx]==position['reference_base']
                for base in 'ACGT':
                    if base==seq[idx]:
                        continue
                    mutant=seq[:idx]+base+seq[idx+1:]
                    val=predict(mutant,start,rows)
                    records.append(dict(**position,from_base=seq[idx],to_base=base,
                                        background=task['background'],shift=task['shift'],
                                        sequence_sha256=sequence_hash(mutant)))
                    values.append(val)
                old.atomic_npz(out/'predictions.npz',baseline_sum=baseline,reciprocal_swap_sum=swap,
                               mutant_sum=np.stack(values))
                pd.DataFrame(records).to_csv(out/'mutations.tsv',sep='\t',index=False)
                if len(records)%30==0:
                    print(case['rsid'],task['background'],task['shift'],len(records),'/',task['expected_mutants'],flush=True)
            assert len(records)==task['expected_mutants']
            receipt.update(status='complete',task_definition=task,controls=checks,
                           mutations=len(records),endpoint_tracks=len(rows),
                           baseline_sequence_sha256=sequence_hash(seq),input_start0=start)
        receipt.update(elapsed_seconds=time.time()-begin,hardware=p.stats())
    except Exception as exc:
        receipt.update(status='failed',error=repr(exc),traceback=traceback.format_exc())
        raise
    finally:
        (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True)
    p.add_argument('--mode',choices=['gate','production'],required=True)
    p.add_argument('--task',type=int,default=0)
    main(p.parse_args())
