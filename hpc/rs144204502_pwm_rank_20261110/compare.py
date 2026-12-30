"""Describe the archived rs144204502 PWM contrasts with one value per LD group."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

base = Path('/__vartfbridge__/work/varTFBridge')
source = base / 'three_case_pwm_background_20261110'
output = base / 'rs144204502_pwm_rank_20261110' / 'summary'
output.mkdir(exist_ok=False)
profiles = {'MA1122.2': 'TFDP1', 'MA0471.3': 'E2F6'}
target = '17:78187152:C>T'
tolerance = 1e-8


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


pool_path = source / 'results/eligible_controls.tsv.gz'
counts_path = source / 'results/counts.tsv'
motif_path = source / 'code/motifs.tsv'
receipt = json.loads((source / 'results/VALIDATION.json').read_text())
assert digest(counts_path) == receipt['counts_sha256']
assert digest(motif_path) == receipt['motif_table_sha256']
pool = pd.read_csv(pool_path, sep='\t')
counts = pd.read_csv(counts_path, sep='\t')
motifs = pd.read_csv(motif_path, sep='\t')
rows = []
for profile, label in profiles.items():
    d = pool[pool.rsid_target.eq('rs144204502') & pool.motif_id.eq(profile)].copy()
    qc = counts[counts.rsid.eq('rs144204502') & counts.motif_id.eq(profile) & counts.background.eq('sequence_all')].iloc[0]
    m = motifs[motifs.variant_key.eq(target) & motifs.motif_id.eq(profile)].iloc[0]
    assert qc.legacy_same_span and qc.legacy_same_score and qc.active_allele == 'REF'
    assert d.variant_key.is_unique and d.chrom.ne('chr17').all() and len(d) == qc.SNPs
    assert np.isfinite(d.delta_pwm).all() and (d.binding-qc.target_binding).abs().le(.10+1e-12).all()
    target_delta = m.alt_score - m.ref_score
    for threshold in ('0.1', '0.2'):
        unit = 'unit_r2_' + threshold
        assert d[unit].notna().all()
        means = d.groupby(unit).delta_pwm.mean()
        assert len(means) == qc['LD_r2_0'+threshold[-1]]
        # Select one SNP using starting binding strength alone as a sensitivity.
        # Ties are resolved by variant key, independently of the endpoint.
        reps = d.assign(binding_distance=(d.binding-qc.target_binding).abs()).sort_values(
            ['binding_distance','variant_key']).drop_duplicates(unit).delta_pwm
        for name, values in [('LD_mean', means), ('closest_REF_binding', reps)]:
            for endpoint in ('signed_ALT_minus_REF', 'absolute_ALT_minus_REF'):
                absolute = endpoint.startswith('absolute')
                control = values.abs() if absolute else values
                query = abs(target_delta) if absolute else target_delta
                stronger = control.gt(query+tolerance) if absolute else control.lt(query-tolerance)
                tied = (control-query).abs().le(tolerance)
                rows.append(dict(TF=label, profile=profile, LD_r2=threshold, unit_summary=name,
                    endpoint=endpoint, target_value=query, SNPs=len(d), groups=len(control),
                    control_min=control.min(), control_median=control.median(), control_max=control.max(),
                    control_negative_groups=int(control.lt(-tolerance).sum()) if not absolute else None,
                    stronger_groups=int(stronger.sum()), tied_groups=int(tied.sum()),
                    weaker_groups=int((~(stronger | tied)).sum()), rank_start=int(stronger.sum())+1,
                    rank_end=int(stronger.sum()+tied.sum())+1,
                    midrank_fraction_weaker=float(((~(stronger | tied)).sum()+.5*tied.sum())/len(control))))
table = pd.DataFrame(rows)
assert len(table) == 16
table.to_csv(output/'pwm_ranks.tsv', sep='\t', index=False)
(output/'VALIDATION.json').write_text(json.dumps(dict(target=target, rows=len(table),
    scope='archived sequence_all; no outcome-based control selection; ranks are descriptive',
    delta='ALT log2-odds minus REF log2-odds', tie_tolerance=tolerance,
    sources={str(p):digest(p) for p in [pool_path,counts_path,motif_path]},
    output_sha256=digest(output/'pwm_ranks.tsv'), new_predictions=False, original_QC_modified=False),indent=2)+'\n')
