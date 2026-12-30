#!/usr/bin/env python3
"""Export hg38-forward results and report, rather than conceal, convergence flags."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd

from export_hg38_forward import forward_rows

EXPECTED_ROWS = 13065104


def main(root, trait):
    output = root / f'results/{trait}_hg38.forward.snpRes.gz'
    if output.exists():
        raise FileExistsError(output)
    counts = Counter()
    blocks = {str(b): {'variants': 0, 'skeptical': 0, 'rhat_gt_1_2': 0} for b in [370, 618]}
    skeptical_path = root / f'results/{trait}_hg38.skepticalSNPs'
    skeptical = set()
    with skeptical_path.open() as handle:
        for line in handle:
            if line.strip():
                skeptical.add(line.split()[1])
    high = []
    ledger = pd.read_csv(root / 'qc/reference_orientation.tsv.gz', sep='\t', dtype=str, chunksize=250000)
    partial = output.with_suffix(output.suffix + '.partial')
    with gzip.open(partial, 'xt') as handle:
        for frame in pd.read_csv(root / f'results/{trait}_hg38.snpRes', sep=r'\s+', chunksize=250000):
            orient = next(ledger)
            if not np.array_equal(frame.Position.to_numpy(), orient.PhysPos.astype(int).to_numpy()):
                raise ValueError('Output hg38 positions differ from audited reference')
            if not np.isfinite(frame[['PIP', 'A1Effect', 'SE']]).all().all() or not frame.PIP.between(0, 1).all():
                raise ValueError('Invalid posterior statistics')
            flagged = (~np.isfinite(frame.GelmanRubin_R)) | (frame.GelmanRubin_R > 1.2)
            counts['input_rows'] += len(frame)
            counts['pip_ge_0_9'] += int((frame.PIP >= .9).sum())
            counts['high_pip_rhat_flagged'] += int(((frame.PIP >= .9) & flagged).sum())
            counts['rhat_nonfinite'] += int((~np.isfinite(frame.GelmanRubin_R)).sum())
            counts['rhat_gt_1_2'] += int((frame.GelmanRubin_R > 1.2).sum())
            for block, stats in blocks.items():
                selected = orient.Block.eq(block)
                stats['variants'] += int(selected.sum())
                stats['skeptical'] += int(frame.loc[selected, 'Name'].isin(skeptical).sum())
                stats['rhat_gt_1_2'] += int((frame.loc[selected, 'GelmanRubin_R'] > 1.2).sum())
            result = forward_rows(frame, orient)
            counts['exported_rows'] += len(result)
            counts['unresolved_rows_excluded'] += len(frame) - len(result)
            result.to_csv(handle, sep='\t', index=False, header=counts['input_rows'] == len(frame))
            high.append(result.loc[result.PIP >= .9].copy())
        if next(ledger, None) is not None or counts['input_rows'] != EXPECTED_ROWS:
            raise ValueError('Incomplete reference/output universe')
    partial.rename(output)
    pd.concat(high, ignore_index=True).to_csv(root / f'results/{trait}_hg38.high_pip.tsv', sep='\t', index=False)
    parameters = pd.read_csv(root / f'results/{trait}_hg38.parRes', sep=r'\s+')
    pflag = (~np.isfinite(parameters.GelmanRubin_R)) | (parameters.GelmanRubin_R > 1.2)
    report = dict(trait=trait, complete=True, counts=dict(counts), skeptical_snps=len(skeptical),
                  target_blocks=blocks, parameters_requiring_review=parameters.loc[pflag, 'Parameter'].tolist(),
                  nonfinite_parameter_sd=parameters.loc[~np.isfinite(parameters.SD), 'Parameter'].tolist(),
                  parameter_summary=(root / f'results/{trait}_hg38.parRes').read_text(),
                  credible_set_summary=(root / f'results/{trait}_hg38.lcsRes').read_text(),
                  interpretation='Completed, not automatically validated. Review convergence, skeptical variants and candidate stability. Forward export excludes unresolved orientation mappings only.')
    (root / 'qc/postfit.json').write_text(json.dumps(report, indent=2) + '\n')
    (root / 'status/export.complete').write_text('completed; scientific review required\n')
    print(json.dumps(report, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--trait', required=True)
    args = parser.parse_args()
    main(args.root, args.trait)
