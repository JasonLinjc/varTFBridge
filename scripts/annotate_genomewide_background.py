#!/usr/bin/env python3
"""Attach genome-wide GCTB and regional FINEMAP evidence without imputing PIP."""
import argparse
import json
import subprocess

import numpy as np
import pandas as pd

from genomewide_background_common import (
    ROOT, PANEL, CLUMP, GWFM, TRAITS, read, sha, start, finish,
    write_json, unordered_key, pip_state,
)
from run_motif_perturbation_pilot import COLS, QC_FLAGS


def main(trait):
    subprocess.run(['sha256sum', '--check', str(ROOT / 'downstream.sha256')], check=True)
    out = ROOT / 'annotations' / trait
    if not start(out):
        return
    parts, inputs = [], {}
    for chrom in range(1, 23):
        prep = ROOT / 'prepared' / f'chr{chrom}'
        receipt = json.loads((prep / 'COMPLETE.json').read_text())
        path = prep / 'trait_gwas_qc.tsv.gz'
        assert sha(path) == receipt['outputs'][path.name]
        d = read(path)
        parts.append(d.loc[d.trait.eq(trait)].copy())
        inputs[str(prep / 'COMPLETE.json')] = sha(prep / 'COMPLETE.json')
    d = pd.concat(parts, ignore_index=True)
    assert d.variant_key.is_unique
    d['join_key'] = unordered_key(d.chromosome, d.position, d.ref, d.alt)
    wanted = set(d.join_key)
    source = GWFM / trait / 'results' / f'{trait}_hg38.forward.snpRes.gz'
    columns = ['Name', 'Chrom', 'Position', 'A1', 'A2', 'A1Frq', 'PIP', 'GelmanRubin_R']
    matches = []
    for g in read(source, usecols=columns, chunksize=250000):
        g = g.loc[g.A1.isin(list('ACGT')) & g.A2.isin(list('ACGT'))].copy()
        g['join_key'] = unordered_key(g.Chrom, g.Position, g.A1, g.A2)
        matches.append(g.loc[g.join_key.isin(wanted)])
    g = pd.concat(matches, ignore_index=True)
    ambiguous = set(g.loc[g.join_key.duplicated(keep=False), 'join_key'])
    raw_high = set(g.loc[g.PIP.between(.1, 1), 'join_key'])
    g = g.loc[~g.join_key.isin(ambiguous)].rename(columns={c: 'gctb_' + c for c in columns})
    d = d.merge(g, on='join_key', how='left', validate='one_to_one')
    skeptical_path = GWFM / trait / 'results' / f'{trait}_hg38.skepticalSNPs'
    with skeptical_path.open() as handle:
        skeptical = {line.split()[1] for line in handle if len(line.split()) > 1}
    d['gctb_skeptical'] = d.gctb_Name.isin(skeptical)
    d['gctb_alt_frequency'] = np.where(d.gctb_A1.eq(d.alt), d.gctb_A1Frq, 1 - d.gctb_A1Frq)
    d['gctb_af_difference'] = abs(d.alt_frequency - d.gctb_alt_frequency)
    qc = (np.isfinite(d.gctb_GelmanRubin_R) & d.gctb_GelmanRubin_R.le(1.2)
          & ~d.gctb_skeptical & d.gctb_af_difference.le(.1))
    d['gctb_pip_status'] = pip_state(d.gctb_PIP, d.gctb_Name.notna(), d.join_key.isin(ambiguous), qc)
    # Raw PIP is retained even if convergence/AF QC fails. No fillna(0).
    d['known_raw_high_pip'] = d.join_key.isin(raw_high)
    panel = PANEL / trait / 'finemap_gctb_all.tsv.gz'
    qc_path = PANEL / trait / 'locus_qc.tsv'
    lqc = read(qc_path, dtype=str)
    saturated = set(lqc.loc[lqc.kmax10_saturation_screen.eq('True'), 'locus_id'])
    parts = []
    for f in read(panel, usecols=COLS, dtype=str, chunksize=150000):
        parts.append(f.loc[f.variant_key.isin(set(d.variant_key))])
    f = pd.concat(parts, ignore_index=True)
    assert f.variant_key.is_unique
    f['finemap_pip'] = pd.to_numeric(f.finemap_pip, errors='coerce')
    fm_qc = f.reference_status.eq('reference_validated_normalized') & ~f.locus_id.isin(saturated)
    for c in ['normalized_duplicate_key', 'finemap_duplicate_key', 'low_ld_mac_lt20', 'oversized']:
        fm_qc &= f[c].eq('False')
    f['finemap_pip_status'] = pip_state(f.finemap_pip, pd.Series(True, index=f.index),
                                       pd.Series(False, index=f.index), fm_qc)
    f = f[['variant_key', 'finemap_pip', 'finemap_pip_status', 'locus_id', 'oversized']]
    d = d.merge(f, on='variant_key', how='left', validate='one_to_one')
    d['finemap_pip_status'] = d.finemap_pip_status.fillna('not_assessed_or_unmatched')
    d['known_raw_high_pip'] |= d.finemap_pip.between(.1, 1)
    manifest = CLUMP / trait / 'manifests/all_loci.tsv'
    loci = read(manifest)
    d['inside_selected_region'] = False
    for r in loci.itertuples():
        d.loc[d.chromosome.eq(r.chrom) & d.position.between(r.start, r.end), 'inside_selected_region'] = True
    for method, column in [('finemap', 'finemap_pip'), ('gctb', 'gctb_PIP')]:
        unknown = d[method + '_pip_status'].eq('not_assessed_or_unmatched')
        assert d.loc[unknown, column].isna().all(), 'Unknown PIP must stay missing'
    d.to_csv(out / 'annotated_gwas.tsv.gz', sep='\t', index=False)
    for path in [source, skeptical_path, panel, qc_path, manifest]:
        inputs[str(path)] = sha(path)
    write_json(out / 'inputs.json', inputs)
    finish(out, trait=trait, variants=len(d), finemap_status=d.finemap_pip_status.value_counts().to_dict(),
        gctb_status=d.gctb_pip_status.value_counts().to_dict(), raw_high_pip=int(d.known_raw_high_pip.sum()),
        outside_selected_regions=int((~d.inside_selected_region).sum()), missing_pip_imputed=False)
    print((out / 'COMPLETE.json').read_text(), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trait', choices=TRAITS, required=True)
    main(p.parse_args().trait)
