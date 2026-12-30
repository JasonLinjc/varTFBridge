"""Bounded K562 splice/expression follow-up; save only candidate-region slices."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import time
import numpy as np
from alphagenome.data import genome
from alphagenome.models import dna_client, dna_model

CASES = [dict(rsid='rs144204502',chrom='chr17',pos=78187152,ref='C',alt='T',
              crop_start=78171779,crop_end=78208703,genes=['TK1','AFMID']),
         dict(rsid='rs187500777',chrom='chr10',pos=69315762,ref='A',alt='G',
              crop_start=69268983,crop_end=69404496,genes=['HK1'])]
HEADS=['SPLICE_SITES','SPLICE_SITE_USAGE','SPLICE_JUNCTIONS','RNA_SEQ','CAGE']


def main():
    p=argparse.ArgumentParser();p.add_argument('--key-file',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    if os.environ.get('HTTPS_PROXY') and not os.environ.get('grpc_proxy'):
        os.environ['grpc_proxy']=os.environ['HTTPS_PROXY']
    manifest=dict(cases=CASES,shifts=[-128,0,128],context_bp=1048576,ontology='EFO:0002067',
                  route='Official AlphaGenome model API, separate from historical direct PyTorch',
                  model_version='ALL_FOLDS',orientation='forward',checkpoint_hash='not exposed by server',
                  intended_use='distinguish expression-linked junction signal from relative splice-site usage',
                  outputs=HEADS,old_results_or_QC_modified=False,
                  script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (a.out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    key=a.key_file.read_text().strip()
    def task(item):
        c,shift=item;t=time.time();dest=a.out/f"{c['rsid']}_{shift:+d}";dest.mkdir()
        client=dna_client.create(key,model_version=dna_model.ModelVersion.ALL_FOLDS,timeout=45)
        start=((c['pos']-1)//128)*128+64-1048576//2+shift
        interval=genome.Interval(c['chrom'],start,start+1048576)
        variant=genome.Variant(c['chrom'],c['pos'],c['ref'],c['alt'])
        pred=client.predict_variant(interval,variant,requested_outputs=[getattr(dna_client.OutputType,h) for h in HEADS],ontology_terms=['EFO:0002067'])
        receipt=dict(rsid=c['rsid'],shift=shift,start0=start,end0=start+1048576,outputs=[])
        for bg,output in [('REF',pred.reference),('ALT',pred.alternate)]:
            for h in HEADS:
                v=getattr(output,h.lower());assert v is not None,(bg,h)
                meta=v.metadata.astype(str).to_dict('records')
                if h=='SPLICE_JUNCTIONS':
                    ids=[i for i,j in enumerate(v.junctions) if j.start>=c['crop_start'] and j.end<=c['crop_end']]
                    coords=np.array([[v.junctions[i].start,v.junctions[i].end] for i in ids],dtype=np.int64).reshape(-1,2)
                    strands=np.array([str(v.junctions[i].strand) for i in ids])
                    values=np.asarray(v.values)[ids]
                    assert np.isfinite(values).all() and (values>=0).all()
                    np.savez_compressed(dest/f'{bg}_{h}.npz',values=values,coords=coords,strands=strands,metadata=json.dumps(meta))
                else:
                    assert v.resolution==1,(h,v.resolution)
                    lo=c['crop_start']-v.interval.start;hi=c['crop_end']-v.interval.start
                    assert lo>=0 and hi<=len(v.values)
                    values=np.asarray(v.values)[lo:hi]
                    assert np.isfinite(values).all() and (values>=0).all()
                    np.savez_compressed(dest/f'{bg}_{h}.npz',values=values,start0=c['crop_start'],end0=c['crop_end'],metadata=json.dumps(meta))
                receipt['outputs'].append(dict(background=bg,head=h,shape=list(values.shape)))
        receipt.update(status='complete',seconds=time.time()-t)
        (dest/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
        print(c['rsid'],shift,'complete',round(time.time()-t,1),flush=True)
        return receipt
    with ThreadPoolExecutor(max_workers=2) as pool:
        result=list(pool.map(task,[(c,s) for c in CASES for s in [-128,0,128]]))
    (a.out/'COMPLETE.json').write_text(json.dumps(dict(tasks=len(result),expected=6,status='complete'),indent=2)+'\n')


if __name__=='__main__':main()
