"""Diagnose legacy batch32 versus Chorus single-sequence numeric discrepancies.

This is explicitly a direct-backend diagnostic, not additional Chorus evidence.
The primary inference, acceptance threshold and promotion gates are unchanged.
"""
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
import tensorflow as tf

tf.config.threading.set_intra_op_parallelism_threads(2)
tf.config.threading.set_inter_op_parallelism_threads(2)
from chorus.oracles.chrombpnet import ChromBPNetOracle

R = Path(__file__).resolve().parents[1]
OLD = R.parent/'cs_210_uniform_scope_20261105'
P = R/'precision_diagnostic'
P.mkdir(exist_ok=False)
failure = pd.read_csv(R/'evidence/legacy_AI_comparison.tsv.gz', sep='\t')
failure = failure[~failure.pass_tolerance]
rows = json.loads(gzip.open(OLD/'inputs/sequences.json.gz', 'rt').read())
lookup = np.zeros((256,4),dtype=np.float32)
for i, base in enumerate('ACGT'):
    lookup[ord(base),i] = 1
work = []; seqs = []
for row in rows:
    for orientation in ['forward','reverse_complement']:
        work.append((row['match_key'],orientation))
        for label in ['ref','alt']:
            s = row['long'][label]
            seqs.append(s if orientation == 'forward' else s.translate(str.maketrans('ACGT','TGCA'))[::-1])
result = []
for mode in ['DNASE','ATAC']:
    f = failure[failure.assay.eq(mode)]
    oracle = ChromBPNetOracle(use_environment=False,device='cpu')
    oracle.load_pretrained_model(assay=mode,cell_type='K562',fold=0,model_type='chrombpnet_nobias',
        weights=str(OLD/f'models/chrombpnet_{mode}.h5'))
    wanted = {work.index((x.variant_key,x.orientation)) for x in f.itertuples()}
    batch_indices = sorted({(2*i)//32 for i in wanted})
    predictions = {}
    for batch in batch_indices:
        start = batch*32; sequences = seqs[start:start+32]
        x = lookup[np.array([list(s.encode()) for s in sequences],dtype=np.uint8)]
        logits, counts = oracle.model(x,training=False)
        logits = np.asarray(logits).reshape(len(x),-1)
        counts = np.asarray(counts).reshape(len(x),1)
        arr = tf.nn.softmax(logits,axis=-1).numpy()*np.exp(counts)
        for j, v in enumerate(arr):
            predictions[start+j] = v
    old = pd.read_csv(OLD/'outputs/chrombpnet.tsv.gz',sep='\t')
    for i in sorted(wanted):
        key, ori = work[i]; ref, alt = [predictions[2*i+j] for j in [0,1]]
        if ori != 'forward':
            ref, alt = ref[::-1], alt[::-1]
        effect = float(np.log2((float(alt[250:751].sum())+1)/(float(ref[250:751].sum())+1)))
        prior = old[old.match_key.eq(key)&old.assay.eq(mode)&old.orientation.eq('forward' if ori == 'forward' else 'reverse')].iloc[0]
        original_difference = f[f.variant_key.eq(key)&f.orientation.eq(ori)].iloc[0].difference
        result.append(dict(variant_key=key,assay=mode,orientation=ori,
            legacy_effect=prior.effect,direct_backend_batch32_effect=effect,
            batch32_legacy_difference=abs(effect-prior.effect),
            Chorus_single_legacy_difference=original_difference))
    del oracle
    tf.keras.backend.clear_session()
out = pd.DataFrame(result)
out.to_csv(P/'comparison.tsv',sep='\t',index=False)
(P/'summary.json').write_text(json.dumps(dict(rows=len(out),
    max_batch32_legacy_difference=float(out.batch32_legacy_difference.max()),
    max_Chorus_single_legacy_difference=float(out.Chorus_single_legacy_difference.max()),
    batch32_all_within_original_tolerance=bool(out.batch32_legacy_difference.le(1e-5).all()),
    conclusion_scope='Numeric invocation/batch diagnostic only; primary Chorus outputs and strict promotion gates unchanged'),indent=2)+'\n')
print((P/'summary.json').read_text())
