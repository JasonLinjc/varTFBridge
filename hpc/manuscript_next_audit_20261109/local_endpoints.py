"""Reaggregate saved predictions; no inference or historical output modification."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'reports/manuscript_next_audit_20261109'
SOURCE = ROOT / 'reports/two_case_splicing_20261107/predictions_api_v2'
WIDTHS = (51, 101, 201, 301, 501)
TARGETS = {'TK1': (78187051, '-'), 'AFMID': (78187361, '+')}
rows, hashes = [], {}
for shift in (-128, 0, 128):
    arrays = {}
    for allele in ('REF', 'ALT'):
        path = SOURCE / f'rs144204502_{shift:+d}' / f'{allele}_CAGE.npz'
        hashes[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
        with np.load(path, allow_pickle=False) as data:
            arrays[allele] = {key: data[key].copy() for key in data.files}
    for gene, (tss, strand) in TARGETS.items():
        for width in WIDTHS:
            start, end = tss - width // 2, tss + width // 2 + 1
            totals = {}
            for allele, data in arrays.items():
                metadata = json.loads(str(data['metadata']))
                indices = [i for i, m in enumerate(metadata)
                           if m['strand'] == strand and m['biosample_name'] == 'K562']
                assert len(indices) == 1
                origin, stop = int(data['start0']), int(data['end0'])
                assert origin <= start < end <= stop
                assert data['values'].shape[0] == stop - origin
                signal = data['values'][start-origin:end-origin, indices[0]]
                assert len(signal) == width and np.isfinite(signal).all()
                assert (signal >= 0).all()
                totals[allele] = signal.sum(dtype=np.float64)
            ref, alt = totals['REF'], totals['ALT']
            rows.append(dict(variant='rs144204502', gene=gene, shift=shift,
                             strand=strand, tss0=tss, start0=start, end0=end,
                             width_bp=width, competing_window_overlap_bp=max(0, width-310),
                             REF_sum=ref, ALT_sum=alt, ALT_REF_ratio=alt/ref if ref else np.nan,
                             log2p1_effect=np.log2(1+alt)-np.log2(1+ref),
                             reference_near_zero=ref < 1e-6,
                             interpretation='model prediction; focal allele only, not motif edits'))
df = pd.DataFrame(rows)
assert len(df) == 30 and not df.duplicated(['gene', 'shift', 'width_bp']).any()
df.to_csv(OUT / 'TK1_AFMID_CAGE_window_sensitivity.tsv', sep='\t', index=False)
summary = df.groupby(['gene', 'width_bp'], as_index=False).agg(
    ratio_min=('ALT_REF_ratio', 'min'), ratio_max=('ALT_REF_ratio', 'max'),
    effect_min=('log2p1_effect', 'min'), effect_max=('log2p1_effect', 'max'),
    REF_min=('REF_sum', 'min'), REF_max=('REF_sum', 'max'),
    overlap_bp=('competing_window_overlap_bp', 'first'))
summary.to_csv(OUT / 'TK1_AFMID_CAGE_window_summary.tsv', sep='\t', index=False)

# Current-annotation grouping of quantified transcripts, not measured TSS usage.
path = OUT / 'hpc_summary/HOMEZ_RNF212B_raw_quant_bridge.tsv'
hashes[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
bridge = pd.read_csv(path, sep='\t')
bridge['version_match_new'] = np.where(
    bridge.transcript_id.isna(), 'not_quantified',
    np.where(bridge.transcript_id.eq(bridge.current_transcript),
             'exact_transcript_version', 'stable_ID_only_version_difference'))
bridge['old_TSS_status'] = 'not_verified; current annotation does not establish old TSS'
bridge['gene_id_changed_new'] = np.where(
    bridge.gene_id.isna(), 'not_assessed_no_quantification',
    np.where(bridge.gene_id_changed, 'changed', 'unchanged'))
bridge.to_csv(OUT / 'HOMEZ_RNF212B_transcript_bridge_overlay.tsv', sep='\t', index=False)
promoters = []
for gene, tss in [('HOMEZ', 23286131), ('RNF212B', 23237935)]:
    for width in WIDTHS:
        q = bridge[bridge.gene_name.eq(gene) & bridge.tss0.between(tss-width//2, tss+width//2)]
        for rep in ('rep1', 'rep2'):
            measured = q[q.rep.eq(rep)]
            promoters.append(dict(gene=gene, anchor_tss0=tss, width_bp=width, rep=rep,
                annotated_transcripts=q.stable.nunique(), quantified_transcripts=measured.stable.nunique(),
                TPM_partial_sum=measured.tpm.sum(min_count=1),
                unquantified_transcripts=q.loc[q.rep.isna(), 'stable'].nunique(),
                interpretation='current-TSS neighborhood grouping of transcript TPM, not measured initiation'))
pd.DataFrame(promoters).to_csv(OUT / 'current_promoter_neighborhood_expression.tsv', sep='\t', index=False)
validation = dict(status='complete', source_hashes=hashes, windows_fixed_before_scoring=list(WIDTHS),
    n_endpoint_contexts=len(df), all_focal_CAGE_directions_negative=bool(df.log2p1_effect.lt(0).all()),
    any_near_zero_REF=bool(df.reference_near_zero.any()), no_new_inference=True,
    original_QC_modified=False, narrower_motif_edit_CAGE_not_assessed=True,
    transcript_bridge_rows=len(bridge), transcript_versions=bridge.version_match_new.value_counts().to_dict())
(OUT / 'LOCAL_VALIDATION.json').write_text(json.dumps(validation, indent=2)+'\n')
print(summary.to_string(index=False))
print(json.dumps(validation, indent=2))
