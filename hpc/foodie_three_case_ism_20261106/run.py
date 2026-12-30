"""Direct AlphaGenome inference; versioned REF/ALT ISM and expression outputs."""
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

B = Path('/__vartfbridge__/work/varTFBridge')
OLD = B/'erythroid14_gwfm_missing_local_alphagenome_20260920'
sys.path.insert(0, str(OLD))
import predict_significant_local as old


def read(path):
    return json.loads(path.read_text())


def digest(seq):
    return hashlib.sha256(seq.encode()).hexdigest()


def main(args):
    root = args.root
    inputs = root/'inputs'
    manifest = read(inputs/'manifest.json')
    for name, value in manifest['files'].items():
        assert old.sha(inputs/name) == value, name
    if args.mode != 'smoke':
        assert read(root/'smoke/0/receipt.json')['status'] == 'passed'
    out = root/args.mode/str(args.task)
    out.mkdir(parents=True, exist_ok=False)
    receipt = dict(status='running', mode=args.mode, task=args.task,
                   job_id=os.environ.get('SLURM_JOB_ID'),
                   input_manifest_sha256=old.sha(inputs/'manifest.json'),
                   script_sha256=old.sha(__file__), route=manifest['route'],
                   source_runner_sha256=old.sha(OLD/'predict_significant_local.py'))
    begin = time.time()
    try:
        cases = read(inputs/'cases.json')
        tracks = read(inputs/'chrom_tracks.json')
        expression_tracks = read(inputs/'expression_tracks.json')
        frozen = read(OLD/'manifest.json')
        p = old.Predictor(frozen, read(OLD/'tracks.json'))
        old.check_resources(frozen, expression_tracks)
        torch = p.torch
        for scorer, head in [('CAGE','cage'), ('RNA_SEQ','rna_seq')]:
            ids = [t['track_index'] for t in expression_tracks if t['scorer']==scorer]
            buffers = [b for n,b in p.model.heads[head].named_buffers() if 'track_means' in n]
            assert buffers
            for buf in buffers:
                assert torch.isfinite(buf[0,ids]).all() and (buf[0,ids]>0).all()
        receipt['checkpoint_sha256'] = frozen['checkpoint_sha256']
        print('model loaded', p.stats(), flush=True)

        def sequence(case, background, shift=0):
            start = old.interval_start(case['pos'])+shift
            seq = old.padded_sequence(p.fasta, case['chrom'], start)
            i = case['pos']-1-start
            assert seq[i] == case['ref']
            if background == 'ALT':
                seq = seq[:i]+case['alt']+seq[i+1:]
            return seq, start

        def chrom_sum(seq, start, pos):
            x = torch.from_numpy(p.lut[np.frombuffer(seq.encode(),dtype=np.uint8)]).unsqueeze(0).cuda()
            values = []
            with torch.inference_mode():
                pred = p.model.predict(x, organism_index=0, heads=('atac','dnase','chip_tf'),
                                       resolutions=(1,128), channels_last=True)
                for scorer in ['ATAC','DNASE','CHIP_TF']:
                    head,res,width = old.SCORERS[scorer]
                    lo,hi = old.bounds(pos-1-start,res,width)
                    ids = [t['track_index'] for t in tracks if t['scorer']==scorer]
                    y = pred[head][res][0,lo:hi,:][:,ids].float()
                    assert torch.isfinite(y).all() and (y>=0).all()
                    values.append(y.sum(0).cpu().numpy())
                del pred,x
            return np.concatenate(values)

        def expression(seq, start, case):
            endpoints = [e for e in read(inputs/'endpoints.json') if e['rsid']==case['rsid']]
            rows = []
            # Separate heads keep GPU memory bounded; all strands and competing
            # targets are frozen before inference. No effect-based TSS selection.
            for scorer,head in [('CAGE','cage'),('RNA_SEQ','rna_seq')]:
                x = torch.from_numpy(p.lut[np.frombuffer(seq.encode(),dtype=np.uint8)]).unsqueeze(0).cuda()
                with torch.inference_mode():
                    pred = p.model.predict(x,organism_index=0,heads=(head,),resolutions=(1,),channels_last=True)
                    for e in endpoints:
                        if e['scorer']!=scorer:
                            continue
                        intervals = e['intervals']
                        total_bp = sum(b-a for a,b in intervals)
                        covered_bp = sum(max(0,min(b,start+old.LENGTH)-max(a,start)) for a,b in intervals)
                        for t in expression_tracks:
                            if t['scorer']!=scorer or t['strand'] not in (e['strand'],'.'):
                                continue
                            row = dict(**e, track_index=t['track_index'], track_name=t['name'],
                                       track_strand=t['strand'], total_bp=total_bp, covered_bp=covered_bp,
                                       coverage_status='full' if covered_bp==total_bp else 'partial_or_outside',
                                       unstranded_supplement=t['strand']=='.', signal_sum=float('nan'))
                            if covered_bp==total_bp:
                                parts = [pred[head][1][0,a-start:b-start,t['track_index']].float() for a,b in intervals]
                                assert all(torch.isfinite(y).all() and (y>=0).all() for y in parts)
                                row['signal_sum'] = float(torch.stack([y.sum() for y in parts]).sum().cpu())
                            rows.append(row)
                    del pred,x
            return rows

        if args.mode=='smoke':
            maxdiff = 0.
            for case in cases:
                seq,start = sequence(case,'REF')
                alt,_ = sequence(case,'ALT')
                refsum = chrom_sum(seq,start,case['pos'])
                altsum = chrom_sum(alt,start,case['pos'])
                difference = np.log2(1+altsum)-np.log2(1+refsum)
                prior = list((B/'foodie210_gpn_alphagenome_20261106/fresh_predictions').glob('*/'+case['rsid']+'.npz'))
                assert len(prior)==1
                previous = np.load(prior[0])
                idx = np.where((previous['shifts']==0)&(~previous['reverse']))[0]
                assert len(idx)==1
                delta = float(np.max(np.abs(difference-previous['scores'][idx[0],:len(tracks)])))
                maxdiff = max(maxdiff,delta)
                assert delta <= 2e-5, (case['rsid'],delta)
                np.savez_compressed(out/(case['rsid']+'.npz'),ref_sum=refsum,alt_sum=altsum,scores=difference)
                if case['rsid']=='rs144204502':
                    repeated = chrom_sum(seq,start,case['pos'])
                    assert np.array_equal(repeated,refsum)
                    erows = expression(seq,start,case)
                    erows2 = expression(seq,start,case)
                    assert [r['signal_sum'] for r in erows]==[r['signal_sum'] for r in erows2]
                    pd.DataFrame(erows).to_csv(out/'expression_ref.tsv',sep='\t',index=False)
            receipt.update(status='passed',central_previous_max_abs_difference=maxdiff,
                           chromatin_REF_REF_max_abs=0.,expression_REF_REF_max_abs=0.)

        elif args.mode=='ism':
            case = cases[args.task//2]
            bg = ['REF','ALT'][args.task%2]
            seq,start = sequence(case,bg)
            baseline = chrom_sum(seq,start,case['pos'])
            records, values = [], []
            for pos0 in range(case['scan_start0'],case['scan_end0']):
                index = pos0-start
                for base in 'ACGT':
                    if base == seq[index]:
                        continue
                    mutant = seq[:index]+base+seq[index+1:]
                    signal = chrom_sum(mutant,start,case['pos'])
                    values.append(signal)
                    records.append(dict(rsid=case['rsid'],background=bg,pos0=pos0,
                                        from_base=seq[index],to_base=base,
                                        focal_base=pos0==case['pos']-1,
                                        in_footprint=case['fp_start0']<=pos0<case['fp_end0'],
                                        sequence_sha256=digest(mutant)))
                # Atomic, indexed partial output supports audit/recovery, without
                # silently treating an unfinished task as complete.
                old.atomic_npz(out/'predictions.npz',baseline_sum=baseline,
                               mutant_sum=np.stack(values))
                pd.DataFrame(records).to_csv(out/'mutants.tsv',sep='\t',index=False)
                if (pos0-case['scan_start0'])%10==0:
                    print(case['rsid'],bg,len(records),flush=True)
            assert len(records)==case['expected_mutants_per_background']
            receipt.update(status='complete',rsid=case['rsid'],background=bg,mutants=len(records),
                           input_start0=start,baseline_sequence_sha256=digest(seq))

        elif args.mode=='expression':
            case = cases[args.task]
            records = []
            for shift in [-128,0,128]:
                for bg in ['REF','ALT']:
                    seq,start = sequence(case,bg,shift)
                    rows = expression(seq,start,case)
                    for row in rows:
                        row.update(background=bg,shift=shift,input_start0=start,
                                   sequence_sha256=digest(seq))
                    records.extend(rows)
                    print(case['rsid'],shift,bg,flush=True)
                    pd.DataFrame(records).to_csv(out/'expression.tsv.gz',sep='\t',index=False)
            receipt.update(status='complete',rsid=case['rsid'],rows=len(records),context_pairs=3)
        receipt.update(hardware=p.stats(),elapsed_seconds=time.time()-begin)
    except Exception as exc:
        receipt.update(status='failed',error=repr(exc),traceback=traceback.format_exc())
        raise
    finally:
        (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--mode',choices=['smoke','ism','expression'],required=True)
    parser.add_argument('--task',type=int,default=0)
    main(parser.parse_args())
