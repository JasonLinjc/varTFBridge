#!/usr/bin/env python3
"""Score frozen alleles using K562 accessibility and MPRA models separately."""
import argparse
import csv
import gzip
import hashlib
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np

DNA = Path('/__vartfbridge__/models/dna-composer')
LEGNET = Path('/__vartfbridge__/models/chorus')


def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as handle:
        for block in iter(lambda:handle.read(1024*1024),b''): h.update(block)
    return h.hexdigest()


def rc(seq): return seq.translate(str.maketrans('ACGT','TGCA'))[::-1]


def onehot(sequences,order='ACGT'):
    lookup=np.zeros((256,4),dtype=np.float32)
    for i,base in enumerate(order): lookup[ord(base),i]=1
    return lookup[np.array([list(s.encode()) for s in sequences],dtype=np.uint8)]


def load_predictor(root,model_name,assay):
    provenance=dict(model=model_name,assay=assay,cell='K562',python=platform.python_version())
    if model_name=='chrombpnet':
        import tensorflow as tf
        tf.config.threading.set_intra_op_parallelism_threads(2)
        tf.config.threading.set_inter_op_parallelism_threads(2)
        path=root/'models'/f'chrombpnet_{assay}.h5'
        model=tf.keras.models.load_model(str(path),compile=False,custom_objects={'tf':tf})
        assert model.input_shape[1:]==(2114,4),model.input_shape
        def predict(sequences):
            logits,counts=model(onehot(sequences),training=False)
            logits=np.asarray(logits).reshape(len(sequences),-1)
            counts=np.asarray(counts).reshape(len(sequences),1)
            assert logits.shape[1]==1000 and counts.shape[1]==1
            probs=tf.nn.softmax(logits,axis=-1).numpy()
            return probs*np.exp(counts)
        provenance.update(version=tf.__version__,input_length=2114,fold=0,model_type='chrombpnet_nobias')
    else:
        import torch
        torch.set_num_threads(2)
        device='cuda' if torch.cuda.is_available() else 'cpu'
        provenance.update(version=torch.__version__,device=device)
        if model_name=='cherimoya':
            from cherimoya import Cherimoya
            path=root/'models'/f'cherimoya_{assay}.torch'
            model=Cherimoya.load(str(path),device=device,compile=False).eval()
            def predict(sequences):
                x=torch.from_numpy(onehot(sequences).transpose(0,2,1)).to(device)
                with torch.inference_mode():
                    logits,counts=model(x)
                    logits=logits.float().reshape(len(sequences),-1)
                    counts=counts.float().reshape(len(sequences),1)
                    assert logits.shape[1]==1000 and counts.shape[1]==1
                    out=torch.softmax(logits,dim=-1)*torch.expm1(counts).clamp_min(0)
                return out.cpu().numpy()
            provenance.update(input_length=2114,fold=0,model_type='CATv1',
                source_commit='83772ff5d42a8032eca83378066b1ed02d8dfae6')
        elif model_name=='legnet':
            sys.path.insert(0,str(LEGNET/'chorus/oracles'))
            from legnet_source.model_usage import load_model
            from legnet_source.dataset import SubSequenceDataset
            path=LEGNET/'downloads/legnet/chorus_small_legnet/LentiMPRA_K562/example/weights.ckpt'
            config=path.parent.parent/'config.json'
            model=load_model(str(config),str(path)).to(device).eval()
            def predict(sequences):
                x=torch.stack([SubSequenceDataset(s,reverse_aug=False)[0][0] for s in sequences]).to(device)
                assert x.shape[1:]==(4,230),x.shape
                with torch.inference_mode(): out=model(x)
                return out.cpu().numpy().reshape(len(sequences),1)
            provenance.update(input_length=230,insert_length=200,model_type='MPRA-LegNet K562 example',
                              config_sha256=sha256(config),channel_order='AGCT',native_vector_flanks='15bp each')
        elif model_name=='malinois':
            sys.path.insert(0,str(DNA/'boda2'))
            from boda.model import BassetBranched
            from boda.common import constants,utils
            path=DNA/'artifacts/torch_checkpoint.pt'
            checkpoint=torch.load(str(path),map_location='cpu',weights_only=False)
            assert checkpoint['model_module']=='BassetBranched'
            hp=checkpoint['model_hparams']
            hp=hp if isinstance(hp,dict) else vars(hp)
            model=BassetBranched(**hp)
            model.load_state_dict(checkpoint['model_state_dict'],strict=True)
            model=model.to(device).eval()
            assert hp['input_len']==600 and hp['n_outputs']==3,hp
            left,right=constants.MPRA_UPSTREAM[-200:],constants.MPRA_DOWNSTREAM[:200]
            def predict(sequences):
                x=torch.stack([utils.dna2tensor(left+s+right) for s in sequences]).to(device)
                assert x.shape[1:]==(4,600),x.shape
                with torch.inference_mode(): out=model(x)
                return out[:,0:1].cpu().numpy()
            provenance.update(input_length=600,insert_length=200,model_type='published Malinois BassetBranched',
                output_order=['K562','HepG2','SKNSH'],selected_output=0,
                source_commit='d74deca7a754f98f5dfefc1fd3f4506fed764947',native_vector_flanks='200bp each')
        else: raise ValueError(model_name)
    provenance.update(model_path=str(path),model_sha256=sha256(path))
    return predict,provenance


def main(args):
    root=args.root
    with gzip.open(root/'inputs/sequences.json.gz','rt') as handle: rows=json.load(handle)
    if args.pilot:
        rows=[rows[0],next(r for r in rows if len(r['ref'])!=len(r['alt']))]+[r for r in rows if r['interpretation']!='resolved']
    long_model=args.model in ['chrombpnet','cherimoya']
    assays=['ATAC','DNASE'] if long_model else ['LentiMPRA' if args.model=='legnet' else 'MPRA']
    output=[]; validations=[]; provenances=[]
    started=time.time()
    for assay in assays:
        predictor,provenance=load_predictor(root,args.model,assay)
        provenances.append(provenance)
        ref=rows[0]['long' if long_model else 'short']
        ref=ref['ref'] if long_model else ref['0']['ref']
        twice=predictor([ref,ref])
        alone=predictor([ref])
        assert np.isfinite(twice).all()
        assert np.allclose(twice[0],twice[1],rtol=1e-5,atol=1e-5),'Identical allele control failed'
        assert np.allclose(twice[0],alone[0],rtol=1e-4,atol=1e-4),'Batch consistency failed'
        validations.append(dict(assay=assay,identical_allele_zero_effect=True,batch_consistency=True))
        print(args.model,assay,'model/input controls passed',flush=True)
        shifts=[0] if long_model else [0,-20,20]
        work=[]; sequences=[]
        for row in rows:
            for shift in shifts:
                pair=row['long'] if long_model else row['short'][str(shift)]
                for orientation in ['forward','reverse']:
                    work.append((row,shift,orientation))
                    sequences.extend([pair[a] if orientation=='forward' else rc(pair[a]) for a in ['ref','alt']])
        predictions=[]
        for start in range(0,len(sequences),32):
            prediction=predictor(sequences[start:start+32])
            assert np.isfinite(prediction).all(),'Non-finite prediction'
            predictions.append(prediction)
        predictions=np.concatenate(predictions)
        for i,(row,shift,orientation) in enumerate(work):
            pr,pa=predictions[2*i],predictions[2*i+1]
            if long_model:
                if orientation=='reverse': pr,pa=pr[::-1],pa[::-1]
                rv,av=float(pr[250:751].sum()),float(pa[250:751].sum())
                effect=float(np.log2((av+1)/(rv+1)))
                units='log2((ALT_501bp_sum+1)/(REF_501bp_sum+1))'
            else:
                rv,av=float(pr[0]),float(pa[0])
                effect=av-rv
                units='ALT_minus_REF_native_reporter_prediction'
            assert np.isfinite([rv,av,effect]).all()
            output.append(dict(**{k:row[k] for k in ['candidate_key','edit_id','match_key','gwfm_ids','interpretation']},
                model=args.model,assay=assay,cell='K562',shift=shift,orientation=orientation,
                ref_prediction=rv,alt_prediction=av,effect=effect,effect_units=units,
                direction='gain' if effect>0 else 'loss' if effect<0 else 'neutral',status='ok'))
        print(args.model,assay,len(rows),'edits scored',flush=True)
    stem=args.model+('.pilot' if args.pilot else '')
    target=root/'outputs'/f'{stem}.tsv.gz'
    with gzip.open(target,'wt') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(output[0]),delimiter='\t')
        writer.writeheader();writer.writerows(output)
    manifest=dict(status='complete',model=args.model,candidates=len({r['candidate_key'] for r in rows}),edits=len(rows),rows=len(output),
        validation=validations,provenance=provenances,elapsed_seconds=time.time()-started,
        input_sha256=sha256(root/'inputs/sequences.json.gz'),output_sha256=sha256(target),
        primary='forward orientation, shift=0; alternate orientation/positions are sensitivity analyses')
    (root/'metadata'/f'{stem}.json').write_text(json.dumps(manifest,indent=2)+'\n')
    (root/'outputs'/f'{stem}.success').write_text('All edits and sensitivity contexts scored; controls passed.\n')
    print(json.dumps(manifest,indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--model',choices=['chrombpnet','cherimoya','legnet','malinois'],required=True)
    p.add_argument('--pilot',action='store_true')
    main(p.parse_args())
