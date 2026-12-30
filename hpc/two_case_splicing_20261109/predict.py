"""Matched REF/ALT splice predictions using a frozen local AlphaGenome model."""
import argparse,collections,hashlib,json,os,sys,time
from pathlib import Path
import numpy as np

B=Path('/__vartfbridge__/work/varTFBridge')
OLD=B/'erythroid14_gwfm_missing_local_alphagenome_20260920'
sys.path.insert(0,str(OLD))
import predict_significant_local as old
CASES=[dict(rsid='rs144204502',chrom='chr17',pos=78187152,ref='C',alt='T',
            lo=78171779,hi=78208703,genes=['TK1','AFMID']),
       dict(rsid='rs187500777',chrom='chr10',pos=69315762,ref='A',alt='G',
            lo=69268983,hi=69404496,genes=['HK1'])]


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('--case',type=int,required=True)
    a=ap.parse_args();root=a.root;c=CASES[a.case];out=root/'predictions'/c['rsid'];out.mkdir(parents=True,exist_ok=False)
    frozen=json.loads((OLD/'manifest.json').read_text());p=old.Predictor(frozen,json.loads((OLD/'tracks.json').read_text()));torch=p.torch
    ann=json.loads((root/'reference/gencode49_three_genes.json').read_text())
    rows=[x for x in ann if x.get('gene_name') in c['genes']]
    ex=collections.defaultdict(list)
    for r in rows:
        if r['feature']=='exon':ex[r['transcript_id']].append(r)
    annotated=[set() for _ in range(4)];edges=[]
    for tid,es in ex.items():
        es.sort(key=lambda r:r['start0']);strand=es[0]['strand']
        for left,right in zip(es,es[1:]):
            if strand=='+':donor,acceptor=left['end0']-1,right['start0'];di,ai=0,1
            else:donor,acceptor=right['start0'],left['end0']-1;di,ai=2,3
            annotated[di].add(donor);annotated[ai].add(acceptor)
            edges.append(dict(transcript_id=tid,gene=es[0]['gene_name'],strand=strand,
                              start0=left['end0'],end0=right['start0'],donor_position0=donor,acceptor_position0=acceptor))
    (out/'annotated_junctions.json').write_text(json.dumps(edges))
    track_ids=[139,140,506,507]
    meta=json.loads(Path(frozen['metadata']).read_text())
    track_meta=[r for r in meta if r['output_type']=='SPLICE_SITE_USAGE' and r['local_index'] in track_ids]
    assert len(track_meta)==4 and all(r['cell_type']=='K562' for r in track_meta)
    track_meta.sort(key=lambda r:r['local_index'])
    (out/'track_metadata.json').write_text(json.dumps(track_meta,indent=2))
    receipt=dict(rsid=c['rsid'],case=c,job_id=os.environ.get('SLURM_JOB_ID'),checkpoint_sha256=frozen['checkpoint_sha256'],
                 route='direct AlphaGenome PyTorch; separate exploratory splice-head branch',annotation='GENCODE v49',
                 annotation_sha256=old.sha(root/'reference/gencode49_three_genes.json'),
                 old_QC_modified=False,previous_failed_job='redacted',
                 recovery='BF16-rounded probabilities: preserve raw outputs; precision-bounded sum checks and FP32-logit softmax diagnostic',
                 numeric_checks=[],shifts=[],metadata_coverage='K562 polyA and total RNA, both strands')
    for shift in [-128,0,128]:
        start=old.interval_start(c['pos'])+shift;ref=old.padded_sequence(p.fasta,c['chrom'],start)
        focal=c['pos']-1-start;assert ref[focal]==c['ref'];alt=ref[:focal]+c['alt']+ref[focal+1:]
        seqs={'REF':ref,'ALT':alt};sites={};usage={};low,high=c['lo']-start,c['hi']-start
        for bg,seq in seqs.items():
            x=torch.from_numpy(p.lut[np.frombuffer(seq.encode(),dtype=np.uint8)]).unsqueeze(0).cuda()
            with torch.inference_mode():
                pred=p.model.predict(x,organism_index=0,heads=('splice_sites','splice_site_usage'),resolutions=(1,),channels_last=True)
                sites[bg]=pred['splice_sites']['probs'][0,low:high].cpu().numpy()
                usage[bg]=pred['splice_site_usage']['predictions'][0,low:high,track_ids].cpu().numpy()
                assert usage[bg].shape==(high-low,4),usage[bg].shape
                assert np.isfinite(sites[bg]).all() and np.isfinite(usage[bg]).all()
                assert sites[bg].shape == (high-low, 5), sites[bg].shape
                assert (sites[bg]>=0).all() and (sites[bg]<=1).all()
                # BF16 round-to-nearest relative error is bounded by 2**-8.
                # Output casting to FP32 does not restore lost precision.
                sum_error=float(np.max(np.abs(sites[bg].sum(axis=1,dtype=np.float64)-1)))
                logits=pred['splice_sites']['logits'][0,low:high].float()
                fp32=torch.softmax(logits,dim=-1).cpu().numpy()
                fp32_sum_error=float(np.max(np.abs(fp32.sum(axis=1,dtype=np.float64)-1)))
                quant_error=float(np.max(np.abs(fp32-sites[bg])))
                diag=dict(shift=shift,background=bg,sum_error=sum_error,
                          fp32_sum_error=fp32_sum_error,max_difference_from_fp32_softmax=quant_error,
                          precision_tolerance=2**-8+1e-6)
                receipt['numeric_checks'].append(diag)
                (out/'numeric_diagnostics.json').write_text(json.dumps(receipt['numeric_checks'],indent=2))
                assert sum_error<=2**-8+1e-6,diag
                assert fp32_sum_error<1e-6 and quant_error<=2**-8+1e-6,diag
                del logits,fp32
                assert (usage[bg]>=0).all() and (usage[bg]<=1).all()
                del pred,x
        positions=[]
        for cls in range(4):
            predicted=np.flatnonzero(np.maximum(sites['REF'][:,cls],sites['ALT'][:,cls])>=.1)+c['lo']
            positions.append(sorted(set(predicted.tolist())|annotated[cls]))
        width=max(map(len,positions));assert width<=512,('no silent site truncation',width)
        fixed=np.full((4,width),-1,dtype=np.int64)
        for cls,vals in enumerate(positions):fixed[cls,:len(vals)]=np.array(vals)-start
        fixed_t=torch.from_numpy(fixed).unsqueeze(0).cuda()
        junctions={}
        for bg,seq in seqs.items():
            x=torch.from_numpy(p.lut[np.frombuffer(seq.encode(),dtype=np.uint8)]).unsqueeze(0).cuda()
            with torch.inference_mode():
                pred=p.model.predict(x,organism_index=0,heads=('splice_junctions',),resolutions=(1,),channels_last=True,splice_site_positions=fixed_t)
                counts=pred['splice_junctions']['pred_counts'];assert counts.shape[-1]==734,counts.shape
                junctions[bg]=counts[0,:,:,track_ids].cpu().numpy()
                assert junctions[bg].shape==(width,width,4)
                assert np.isfinite(junctions[bg]).all() and (junctions[bg]>=0).all()
                del pred,x
        np.savez_compressed(out/f'shift_{shift:+d}.npz',start0=c['lo'],end0=c['hi'],
                            REF_sites=sites['REF'],ALT_sites=sites['ALT'],REF_usage=usage['REF'],ALT_usage=usage['ALT'],
                            site_positions0=np.where(fixed>=0,fixed+start,-1),
                            REF_junctions=junctions['REF'],ALT_junctions=junctions['ALT'])
        control=None
        if shift==0:
            x=torch.from_numpy(p.lut[np.frombuffer(ref.encode(),dtype=np.uint8)]).unsqueeze(0).cuda()
            with torch.inference_mode():
                test=p.model.predict(x,organism_index=0,heads=('splice_sites','splice_site_usage'),resolutions=(1,),channels_last=True)
                ds=float(np.max(np.abs(test['splice_sites']['probs'][0,low:high].cpu().numpy()-sites['REF'])))
                du=float(np.max(np.abs(test['splice_site_usage']['predictions'][0,low:high,track_ids].cpu().numpy()-usage['REF'])))
                assert max(ds,du)<1e-6,(ds,du)
                control=dict(repeated_REF_site_maxdiff=ds,repeated_REF_usage_maxdiff=du)
                del test,x
        receipt['shifts'].append(dict(shift=shift,input_start0=start,site_counts=list(map(len,positions)),
                                     REF_sequence_sha256=hashlib.sha256(ref.encode()).hexdigest(),
                                     ALT_sequence_sha256=hashlib.sha256(alt.encode()).hexdigest(),repeat_control=control))
        print(c['rsid'],shift,'complete',width,flush=True)
    receipt['status']='complete';(out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')


if __name__=='__main__':main()
