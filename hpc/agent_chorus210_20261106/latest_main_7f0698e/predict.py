"""Genuine Chorus inference, three K562 endpoints with six contexts each."""
import gzip
import hashlib
import json
import os
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
MODE = sys.argv[1]
SHARD = int(sys.argv[2])
P = R / ('smoke_predictions' if os.environ.get('CHORUS_SMOKE') else 'predictions') / f'{MODE}_{SHARD}'
P.mkdir(exist_ok=False, parents=True)


def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda: f.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


started = time.time()
meta = dict(route='HPC Chorus Python API', model=MODE, shard=SHARD,
    git_commit='7f0698e2631097dc835772f8c61723fa394e6948', python=sys.executable,
    job_id=os.environ.get('SLURM_JOB_ID'), array_task=os.environ.get('SLURM_ARRAY_TASK_ID'),
    frozen_plan_sha256=sha(R/'workflow/analysis_plan.json'),
    input_sha256=sha(R/'inputs/chorus_sequences.json.gz'))
try:
    if MODE == 'legnet':
        import torch
        torch.set_num_threads(2)
        import chorus.oracles.legnet as module
        modeldir = Path('/__vartfbridge__/models/chorus/downloads/legnet/chorus_small_legnet')
        weight = modeldir/'LentiMPRA_K562/example/weights.ckpt'
        oracle = module.LegNetOracle(cell_type='K562', use_environment=False, device='cpu',
            average_reverse=False, model_dir=str(modeldir), step_size=50, batch_size=1)
        meta.update(config_sha256=sha(modeldir/'LentiMPRA_K562/config.json'),
                    left_flank=oracle.left_flank, right_flank=oracle.right_flank)
        oracle.load_pretrained_model(weights=str(modeldir)); track = 'LentiMPRA:K562'
    else:
        import tensorflow as tf
        tf.config.threading.set_intra_op_parallelism_threads(2)
        tf.config.threading.set_inter_op_parallelism_threads(2)
        import chorus.oracles.chrombpnet as module
        weight = Path('/__vartfbridge__/work/varTFBridge')/f'cs_210_uniform_scope_20261105/models/chrombpnet_{MODE}.h5'
        oracle = module.ChromBPNetOracle(use_environment=False, device='cpu')
        oracle.load_pretrained_model(assay=MODE, cell_type='K562', weights=str(weight), fold=0,
                                     model_type='chrombpnet_nobias')
        meta.update(fold=0, model_type='chrombpnet_nobias'); track = f'{MODE}:K562'
    assert str(Path(module.__file__).resolve()).startswith('/__vartfbridge__/work/varTFBridge/agent_chorus210_20261106/software/chorus_main_7f0698e/'), module.__file__
    meta.update(weight_path=str(weight), weight_sha256=sha(weight),
                module_file=module.__file__, module_sha256=sha(module.__file__))
    seqs = json.loads(gzip.open(R/'inputs/chorus_sequences.json.gz', 'rt').read())
    seqs = [s for s in seqs if (not os.environ.get('CHORUS_SMOKE') or s['rsid'] == 'rs35718454') and s['shard'] == SHARD and s['model'] == ('legnet' if MODE == 'legnet' else 'chrombpnet')]
    rows = []; raw = []
    for i, s in enumerate(seqs):
        preds = [np.asarray(oracle.predict(s[label], [track])[track].values, dtype=float).reshape(-1)
                 for label in ['ref', 'alt', 'ref']]
        assert all(np.isfinite(x).all() for x in preds)
        assert np.allclose(preds[0], preds[2], atol=1e-6, rtol=1e-5)
        raw.append(np.stack(preds))
        base = {k: v for k, v in s.items() if k not in ['ref', 'alt']}
        if MODE == 'legnet':
            assert len(preds[0]) == 1
            ref, alt = float(preds[0][0]), float(preds[1][0])
            effect = alt-ref; formula = 'ALT-REF raw reporter output'
            score_s, score_e = s['start0'], s['end0']; legacy = effect
        else:
            assert len(preds[0]) == 2114
            arrays = [a if s['orientation'] == 'forward' else a[::-1] for a in preds]
            p0 = s['position_1based']-1; score_s, score_e = p0-250, p0+251
            a, b = score_s-s['start0'], score_e-s['start0']
            assert 557 <= a < b <= 1557
            ref, alt = [float(x[a:b].mean()) for x in arrays[:2]]
            assert ref > 0 and alt > 0
            effect = float(np.log2(alt/ref))
            totals = [float(x.sum()) for x in arrays[:2]]
            assert min(totals) > 0
            legacy_ref = ref*501*(totals[0]+1)/totals[0]
            legacy_alt = alt*501*(totals[1]+1)/totals[1]
            legacy = float(np.log2((legacy_alt+1)/(legacy_ref+1)))
            formula = 'log2(ALT_mean/REF_mean), fixed genomic 501bp; Chorus softmax(profile)*expm1(count); legacy field separately reconstructs old exp counts'
        rows.append(dict(base, assay=MODE, track=track, cell='K562', ref_score=ref, alt_score=alt,
            signed_effect=effect, legacy_comparable_effect=legacy, effect_formula=formula,
            score_start0=score_s, score_end0=score_e, raw_array_row=i,
            control_max_abs_difference=float(np.max(abs(preds[0]-preds[2]))),
            control_status='pass', measurement_status='fresh_Chorus_inference'))
        if (i+1) % 6 == 0:
            print(MODE, SHARD, i+1, '/', len(seqs), s['rsid'], flush=True)
    np.savez_compressed(P/'arrays.npz', predictions=np.stack(raw))
    pd.DataFrame(rows).to_csv(P/'scores.tsv', sep='\t', index=False)
    meta.update(status='complete', rows=len(rows), elapsed_seconds=time.time()-started,
        output_sha256=sha(P/'scores.tsv'), arrays_sha256=sha(P/'arrays.npz'),
        modules=[dict(path=m.__file__, sha256=sha(m.__file__)) for name, m in sorted(sys.modules.items())
                 if name.startswith('chorus') and getattr(m, '__file__', None) and Path(m.__file__).is_file()])
except Exception as exc:
    meta.update(status='failed', error=repr(exc), traceback=traceback.format_exc())
    raise
finally:
    (P/'receipt.json').write_text(json.dumps(meta, indent=2)+'\n')
