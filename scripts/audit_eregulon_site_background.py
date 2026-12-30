#!/usr/bin/env python3
"""Fixed-position independent scalar recomputation of site background records."""
import json

import numpy as np

from eregulon_calibration_common import RUN, PFMS, TRAITS, CELLS, read
from run_motif_perturbation_pilot import Intervals, load_pwms, score_scalar


def main():
    identity=read(RUN/'base/motif_identity.tsv').sort_values('motif_id')
    motifs=identity.iloc[[0,len(identity)//2,len(identity)-1]].motif_id.tolist()
    pwms=load_pwms(PFMS,set(motifs))
    programs=read(RUN/'base/programs.tsv').set_index('human_program_id')
    records=json.loads((RUN/'base/dnase_receipt.json').read_text())['files']
    tracks={c:Intervals([r['path'] for r in records if r['cell']==c]) for c in CELLS}
    checked=0;scalar_evaluations=0
    for trait in TRAITS:
        prepared=RUN/'prepared'/trait
        meta=read(prepared/'variants.tsv.gz').set_index('variant_key')
        seq=np.load(prepared/'sequences.npy')
        key_to_index={k:i for i,k in enumerate(meta.index)}
        pairs=read(prepared/'site_pairs.tsv.gz')
        site=read(prepared/'site_variant_cells.tsv.gz')
        keys=sorted(k for k in set(site.variant_key) if k in meta.index)
        selected=[keys[i] for i in sorted(set([0,len(keys)//2,len(keys)-1]))]
        for motif in motifs:
            pid=identity.loc[identity.motif_id.eq(motif),'human_program_id'].iloc[0]
            program=programs.loc[pid]
            folder=RUN/'shards'/trait/f'shard{program.shard:02d}'/f'p{program.program_index:04d}'
            receipt=json.loads((folder/'COMPLETE.json').read_text())
            saved=read(folder/receipt['attempt']/'site_background.tsv.gz')
            saved=saved.loc[saved.motif_id.eq(motif)&saved.variant_key.isin(selected)]
            needed=set(saved.variant_key)|set(pairs.loc[pairs.target.isin(selected),'control'])
            scores={k:score_scalar(str(seq[key_to_index[k]]),meta.loc[k,'alt'],pwms[motif]) for k in needed}
            scalar_evaluations+=len(scores)
            maximum=pwms[motif].max(axis=1).sum()
            binding={k:max(s[0],s[1])/maximum for k,s in scores.items()}
            for row in saved.itertuples():
                target=row.variant_key
                def hit(key):
                    m=meta.loc[key];center=m.pos0+scores[key][4]
                    return bool(tracks[row.cell].contains(m.chrom,np.array([m.pos0]))[0]
                                and tracks[row.cell].contains(m.chrom,np.array([center]))[0])
                joint=hit(target)
                controls=pairs.loc[pairs.method.eq(row.method)&pairs.target.eq(target),'control'].tolist()
                eligible=[k for k in controls if abs(binding[k]-binding[target])<=.1+1e-12]
                matched=[k for k in eligible if hit(k)==joint]
                observed=abs(scores[target][3])
                vals=np.array([abs(scores[k][3]) for k in matched])
                assert len(matched)==row.n_controls and len(eligible)==row.binding_only_n
                assert joint==row.target_in_DNase
                np.testing.assert_allclose(scores[target][3],row.observed_modulation,atol=1e-10)
                if len(vals):
                    tail=(1+int((vals>=observed-1e-12).sum()))/(1+len(vals))
                    np.testing.assert_allclose(tail,float(row.empirical_tail_rank),atol=1e-12)
                    np.testing.assert_allclose(vals.mean(),float(row.background_mean),atol=1e-10)
                else:
                    assert row.empirical_tail_rank==''
                checked+=1
    report=dict(status='passed',fixed_motifs=motifs,site_records_checked=checked,
                independent_scalar_evaluations=scalar_evaluations,
                selection='first/middle/last motif and site keys; not chosen by scores')
    (RUN/'site_scalar_audit.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    main()
