#!/usr/bin/env python3
"""Correct conservative domain flags without changing or rerunning fitted weights."""
import argparse
import json
from pathlib import Path

import pandas as pd

from diagnose_nfat_background_design import DESIGNS, domain_truncated
from integrate_nfat_chain_calibration import digest, read
from run_nfat_continuous_matching import freeze_json


def main(args):
    args.output.mkdir(parents=True, exist_ok=False)
    receipt = json.loads((args.results / 'COMPLETE.json').read_text())
    names = ['source_snapshot.tsv.gz', 'heldout_results.tsv.gz', 'validation_summary.tsv']
    inputs = {str(args.results / n): digest(args.results / n) for n in names}
    for n in names:
        assert inputs[str(args.results / n)] == receipt['outputs_sha256'][n]
    source = read(args.results / names[0]).set_index('control_variant_key').to_dict('index')
    v = read(args.results / names[1])
    designs = {d[0]: d for d in DESIGNS}
    v['domain_truncated_corrected'] = [domain_truncated(source[k], designs[d])
                                      for k, d in zip(v.pseudo_key, v.design)]
    changes = int(v.domain_truncated.ne(v.domain_truncated_corrected).sum())
    v.to_csv(args.output / 'heldout_domain_audit.tsv.gz', sep='\t', index=False)
    summaries = []
    for (method, design, cap), d in v.groupby(['method', 'design', 'snp_cap']):
        clean = d.loc[~d.domain_truncated_corrected]
        summaries.append(dict(method=method, design=design, snp_cap=cap,
            domain_truncated_n=int(d.domain_truncated_corrected.sum()),
            untruncated_n=len(clean), untruncated_matching_pass=int(clean.matching_pass.sum())))
    summary = pd.DataFrame(summaries)
    summary.to_csv(args.output / 'domain_summary.tsv', sep='\t', index=False)
    prior = read(args.results / names[2]).drop(columns='domain_truncated_n')
    prior.merge(summary, on=['method', 'design', 'snp_cap'], validate='one_to_one').to_csv(
        args.output / 'validation_summary_corrected.tsv', sep='\t', index=False)
    assert all(digest(p) == h for p, h in inputs.items())
    freeze_json(args.output / 'COMPLETE.json', dict(
        lifecycle='completed_domain_flag_audit', changed_flags=changes,
        explanation='Intersect requested calipers with retained bin gates before assessing source truncation',
        fits_recomputed=False, weights_changed=False, input_files_modified=False,
        inputs_sha256=inputs,
        outputs_sha256={p.name: digest(p) for p in args.output.iterdir() if p.is_file()}))
    print('Corrected domain flags:', changes, '; all fits unchanged')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    main(p.parse_args())
