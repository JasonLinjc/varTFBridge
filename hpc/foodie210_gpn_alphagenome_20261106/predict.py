"""Versioned AlphaGenome inference using the previously validated local backend.

Chorus main was checked but cannot import in this Python 3.12 environment
(missing pysam; existing Chorus pysam binary targets Python 3.10). No shared
environment changes. This is explicitly direct AlphaGenome, not a Chorus call.
"""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import time
import traceback
import numpy as np
import pandas as pd

B=Path('/__vartfbridge__/work/varTFBridge')
R=B/'foodie210_gpn_alphagenome_20261106'
OLD=B/'erythroid14_gwfm_missing_local_alphagenome_20260920'
sys.path.insert(0,str(OLD))
import predict_significant_local as old
MODE=sys.argv[1]
SHARD=int(sys.argv[2]) if len(sys.argv)>2 else 0
OUT=R/('smoke' if MODE=='smoke' else 'fresh_predictions')/str(SHARD)
OUT.mkdir(parents=True,exist_ok=False)
manifest=json.loads((OLD/'manifest.json').read_text())
tracks=json.loads((OLD/'tracks.json').read_text())
rows=pd.read_csv(B/'foodie210_evidence_tiers_20261106/small/all210_preserved_evidence_tiers.tsv',sep='\t',dtype=str,keep_default_na=False)
reps={'rs144204502','rs10133795','rs187500777','rs34651','rs529511141'}
receipt=dict(route='direct AlphaGenome PyTorch; not Chorus invocation',reason='Chorus import in existing AlphaGenome environment fails: missing pysam; retain validated local backend',upstream_chorus_main_checked='7f0698e2631097dc835772f8c61723fa394e6948',source_runner=str(OLD/'predict_significant_local.py'),source_runner_sha256=old.sha(OLD/'predict_significant_local.py'),source_manifest_sha256=old.sha(OLD/'manifest.json'),input_sha256=old.sha(B/'foodie210_evidence_tiers_20261106/small/all210_preserved_evidence_tiers.tsv'),job_id=os.environ.get('SLURM_JOB_ID'),checkpoint_sha256=manifest['checkpoint_sha256'],cell='K562',ontology='EFO:0002067',context_bp=old.LENGTH,shifts_bp=[-128,0,128],orientation='forward for 210; forward and RC for five cases',score='log2(1+ALT_sum)-log2(1+REF_sum)',indel_rule='fixed anchor-centered allele windows; distal sequence trimmed/extended to same input length; not homologous-base profile subtraction',status='running')
start_time=time.time()
try:
    if MODE=='smoke': rows=rows[rows.rsid.eq('rs144204502')]
    else:
        assert json.loads((R/'smoke/0/receipt.json').read_text())['status']=='passed'
        rows=rows.iloc[SHARD::4]
    p=old.Predictor(manifest,tracks)
    print('loaded',p.stats(),flush=True)
    torch=p.torch
    complement=str.maketrans('ACGTN','TGCAN')
    def run(v,shift,reverse,identical=False):
        s=old.interval_start(v['pos'])+shift;offset=v['pos']-1-s
        extra=max(0,len(v['ref'])-len(v['alt']))
        seq=old.padded_sequence(p.fasta,'chr'+v['chrom'],s,old.LENGTH+extra)
        assert seq[offset:offset+len(v['ref'])]==v['ref']
        ref=seq[:old.LENGTH]
        alt=(seq[:offset]+v['alt']+seq[offset+len(v['ref']):])[:old.LENGTH]
        if identical: alt=ref
        assert len(ref)==len(alt)==old.LENGTH
        sums=[];hashes=[]
        for allele in [ref,alt]:
            if reverse:allele=allele.translate(complement)[::-1]
            hashes.append(hashlib.sha256(allele.encode()).hexdigest())
            x=torch.from_numpy(p.lut[np.frombuffer(allele.encode(),dtype=np.uint8)]).unsqueeze(0).cuda()
            parts=[]
            with torch.inference_mode():
                pred=p.model.predict(x,organism_index=0,heads=tuple(s[0] for s in old.SCORERS.values()),resolutions=(1,128),channels_last=True)
                for scorer,(head,res,width) in old.SCORERS.items():
                    lo,hi=old.bounds(offset,res,width)
                    if reverse:lo,hi=old.LENGTH//res-hi,old.LENGTH//res-lo
                    a=pred[head][res][0,lo:hi,:][:,p.indices[scorer]].float()
                    assert torch.isfinite(a).all() and (a>=0).all()
                    parts.append(a.sum(0).cpu().numpy())
                del pred,x
            sums.append(np.concatenate(parts))
        rs,alts=sums
        return np.log2(1+alts)-np.log2(1+rs),rs,alts,hashes,s
    complete=[];sequence_records=[]
    for row in rows.to_dict('records'):
        c,pos,a=row['variant_key'].split(':');ref,alt=a.split('>');v=dict(chrom=c,pos=int(pos),ref=ref,alt=alt)
        contexts=[(0,False)] if MODE=='smoke' else [(s,rc) for rc in ([False,True] if row['rsid'] in reps else [False]) for s in [-128,0,128]]
        scores=[];refs=[];alts=[]
        for shift,rc in contexts:
            sc,rs,aa,hh,st=run(v,shift,rc)
            scores.append(sc);refs.append(rs);alts.append(aa)
            sequence_records.append(dict(variant_key=row['variant_key'],rsid=row['rsid'],shift=shift,orientation='RC' if rc else 'forward',input_start0=st,REF_sequence_sha256=hh[0],ALT_sequence_sha256=hh[1]))
        if MODE=='smoke':
            sc0,*_=run(v,0,False,identical=True);assert np.max(np.abs(sc0))==0
            # Independent comparison with original validated scorer for same variant/sequence.
            legacy=old.Predictor.predict(p,v)[0]
            diff=float(np.max(np.abs(legacy-scores[0])));assert diff<=2e-5
            receipt.update(REF_REF_max_abs=float(np.max(np.abs(sc0))),original_scorer_max_abs=diff)
        path=OUT/(row['rsid']+'.npz')
        np.savez_compressed(path,scores=np.stack(scores),ref_sum=np.stack(refs),alt_sum=np.stack(alts),shifts=np.array([x[0] for x in contexts]),reverse=np.array([x[1] for x in contexts]),variant_key=np.array(row['variant_key']))
        complete.append(dict(variant_key=row['variant_key'],rsid=row['rsid'],path=str(path),sha256=old.sha(path),contexts=len(contexts)))
        pd.DataFrame(complete).to_csv(OUT/'completed.tsv',sep='\t',index=False)
        print(len(complete),'/',len(rows),row['rsid'],flush=True)
    pd.DataFrame(sequence_records).to_csv(OUT/'sequence_manifest.tsv',sep='\t',index=False)
    receipt.update(status='passed' if MODE=='smoke' else 'complete',variants=len(complete),contexts=sum(x['contexts'] for x in complete),elapsed_seconds=time.time()-start_time,hardware=p.stats())
except Exception as exc:
    receipt.update(status='failed',error=repr(exc),traceback=traceback.format_exc());raise
finally:
    (OUT/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
