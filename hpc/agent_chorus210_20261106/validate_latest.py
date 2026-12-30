"""Compare pinned-current Chorus to the preserved installation and validate scope."""
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

R = Path('/__vartfbridge__/work/varTFBridge/agent_chorus210_20261106')
N = R/'latest_main_7f0698e'
SOURCE = R/'software/chorus_main_7f0698e'
COMMIT = '7f0698e2631097dc835772f8c61723fa394e6948'


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    assert json.loads((N/'small/COMPLETE.json').read_text())['variants'] == 210
    assert subprocess.check_output(['git','-C',str(SOURCE),'rev-parse','HEAD'],text=True).strip() == COMMIT
    assert subprocess.check_output(['git','-C',str(SOURCE),'status','--porcelain','--untracked-files=no'],text=True).strip() == ''
    checks = []
    for mode in ['DNASE','ATAC','legnet']:
        for shard in range(8):
            name = f'{mode}_{shard}'
            old = np.load(R/f'predictions/{name}/arrays.npz')['predictions']
            new = np.load(N/f'predictions/{name}/arrays.npz')['predictions']
            a = pd.read_csv(R/f'predictions/{name}/scores.tsv',sep='\t')
            b = pd.read_csv(N/f'predictions/{name}/scores.tsv',sep='\t')
            keys = ['variant_key','context_shift','orientation','sequence_ref_sha256','sequence_alt_sha256']
            assert a[keys].equals(b[keys])
            m = json.loads((N/f'predictions/{name}/receipt.json').read_text())
            assert m['git_commit'] == COMMIT and Path(m['module_file']).is_relative_to(SOURCE)
            assert m['frozen_plan_sha256'] == sha(N/'workflow/analysis_plan.json')
            expected = old.copy()
            if mode != 'legnet':
                totals = expected.sum(axis=2,keepdims=True)
                expected = expected*(totals-1)/totals
                assert b.effect_formula.str.contains('expm1',regex=False).all()
            passed = bool(np.allclose(new,expected,rtol=1e-5,atol=1e-6))
            checks.append(dict(assay=mode,shard=shard,contexts=len(a),
                transformed_array_equivalence=passed,max_absolute_difference=float(np.max(abs(new-expected))),
                max_primary_effect_change=float(np.max(abs(a.signed_effect-b.signed_effect)))))
    old = pd.read_csv(R/'small/all210_evidence_overlay.tsv',sep='\t',keep_default_na=False)
    new = pd.read_csv(N/'small/all210_evidence_overlay.tsv',sep='\t',keep_default_na=False)
    cols = ['variant_key','rsid','new_chain_tier','chorus_primary_gate','chorus_secondary_gate']
    change = old[cols].merge(new[cols],on=['variant_key','rsid'],suffixes=('_previous_installation','_latest'),validate='one_to_one')
    change.to_csv(N/'small/version_priority_comparison.tsv',sep='\t',index=False)
    chains = pd.read_csv(N/'evidence/all_component_chain_overlay.tsv.gz',sep='\t',keep_default_na=False)
    chain_cols = ['rsid','variant_key','TF','tf_component','motif_id','footprint_id','gene','gene_id','score',
        'component_chip_peak','all_component_peaks','original_FP_motif_assignment','selected_trait',
        'selected_audit_pip_min','selected_audit_pip_max','selected_audit_stability','selected_scientific_qc',
        'chorus_primary_gate','chorus_secondary_gate','chorus_cross_endpoint_discordance',
        'q_expanded_K562_family','literature_role','UTR_overlap','tier']
    focus = chains[chains.tier.eq('priority_supported_sensitivity') & chains.component_chip_peak.eq(True)]
    focus[chain_cols].to_csv(N/'small/priority_with_regional_binding.tsv',sep='\t',index=False)
    focus = chains[chains.rsid.eq('rs187500777')]
    focus[chain_cols].to_csv(N/'small/HK1_literature_and_competing_TFs.tsv',sep='\t',index=False)
    sentinel = ['rs4332427','rs79548834','rs80326512','rs11864973','rs34651','rs2072596']
    coverage = []
    for rsid in sentinel:
        x = new[new.rsid.eq(rsid)]
        coverage.append(dict(rsid=rsid,in_frozen_210=not x.empty,
            scope=x.iloc[0].scope_state if not x.empty else 'outside_requested_frozen_universe_not_failed',
            tier=x.iloc[0].new_chain_tier if not x.empty else 'not_assessed_in_this_batch'))
    pd.DataFrame(coverage).to_csv(N/'small/prior_candidate_universe_coverage.tsv',sep='\t',index=False)
    validation = dict(commit=COMMIT,tracked_source_clean=True,contexts=sum(c['contexts'] for c in checks),
        all_transform_comparisons_pass=all(c['transformed_array_equivalence'] for c in checks),checks=checks,
        priority_tier_changes=int((change.new_chain_tier_previous_installation!=change.new_chain_tier_latest).sum()),
        current_primary_AI_changes=int((change.chorus_primary_gate_previous_installation!=change.chorus_primary_gate_latest).sum()),
        final_priority_variants=int(new.new_chain_tier.eq('priority_supported_sensitivity').sum()),
        explanation='ChromBPNet expm1 correction verified from full stored profiles; old and new values remain separate',
        legacy_numeric_diagnostic=str(R/'precision_diagnostic/summary.json'))
    (N/'small/VERSION_VALIDATION.json').write_text(json.dumps(validation,indent=2)+'\n')
    assert validation['all_transform_comparisons_pass']
    print(json.dumps({k:v for k,v in validation.items() if k!='checks'},indent=2))


if __name__ == '__main__':
    main()
