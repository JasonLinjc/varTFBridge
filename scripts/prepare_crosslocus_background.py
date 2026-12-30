#!/usr/bin/env python3
"""Prepare uncapped method-specific controls from all accessible regional loci."""
import argparse
from collections import Counter
import json

import numpy as np
import pandas as pd
from pyfaidx import Fasta

from crosslocus_background_common import (
    ROOT, V2, PARENT, PREVIOUS, SOURCE, PANEL, PFMS, FASTA, CELLS, TRAITS,
    KEYS, read, sha, save_json, signature,
)
from run_motif_perturbation_pilot import chunks, mutation, Intervals, stable_order


def global_strata(frame):
    d = frame.copy()
    d['substitution'] = [mutation(r, a) for r, a in zip(d.ref, d.alt)]
    d['match_stratum'] = d.maf_bin.astype(str) + '|' + d.substitution
    d['hg38_chrom'] = d.hg38_chrom.astype(str).str.removeprefix('chr')
    d['hg38_pos'] = pd.to_numeric(d.hg38_pos, errors='raise').astype(np.int64)
    d['chrom'] = 'chr' + d.hg38_chrom
    d['pos0'] = d.hg38_pos - 1
    return d


def main(trait):
    out = ROOT / 'prepared' / trait
    out.mkdir(parents=True, exist_ok=False)
    requests = read(V2 / 'prepared' / trait / 'requests.tsv.gz')
    targets = global_strata(read(V2 / 'prepared' / trait / 'targets.tsv.gz'))
    needed = {m: set(g.match_stratum) for m, g in targets.groupby('method')}
    membership_path = PREVIOUS / 'ld' / trait / 'unit_membership.tsv'
    membership = read(membership_path, dtype={'chrom': str})
    membership = membership.loc[membership.threshold.eq(.1)]
    assert membership.locus_id.is_unique
    units = membership.set_index('locus_id').unit_id
    targets['unit_id'] = targets.locus_id.map(units)
    assert targets.unit_id.notna().all()
    receipt_path = PARENT / 'base/dnase_receipt.json'
    receipt = json.loads(receipt_path.read_text())
    tracks = {c: Intervals([r['path'] for r in receipt['files'] if r['cell'] == c]) for c in CELLS}
    qc = read(PANEL / trait / 'locus_qc.tsv', dtype=str)
    saturated = set(qc.loc[qc.kmax10_saturation_screen.eq('True'), 'locus_id'])
    input_path = PANEL / trait / 'finemap_gctb_all.tsv.gz'
    counters = Counter()
    parts = []
    for method, frame in chunks(input_path, saturated):
        d = frame.loc[frame.is_snv & frame.valid_maf & frame.pip.lt(.01)].copy()
        counters[method + '_QC_low_pip_SNV'] += len(d)
        d = global_strata(d)
        d = d.loc[d.hg38_chrom.isin([str(i) for i in range(1, 23)]) & d.match_stratum.isin(needed.get(method, set()))].copy()
        counters[method + '_matched_nonGC_strata'] += len(d)
        d['unit_id'] = d.locus_id.map(units)
        counters[method + '_unmapped_unit_excluded'] += int(d.unit_id.isna().sum())
        d = d.loc[d.unit_id.notna()].copy()
        accessible = np.zeros(len(d), dtype=bool)
        d = d.reset_index(drop=True)
        for chrom, group in d.groupby('chrom'):
            for cell in CELLS:
                accessible[group.index] |= tracks[cell].contains(chrom, group.pos0.to_numpy())
        d = d.loc[accessible].copy()
        counters[method + '_any_cell_DNase_SNP'] += len(d)
        parts.append(d)
    controls = pd.concat(parts, ignore_index=True)
    assert not controls.duplicated(['method', 'variant_key']).any()
    controls['sample_order'] = controls.variant_key.map(stable_order)
    controls = controls.sort_values(['sample_order', 'variant_key']).reset_index(drop=True)
    variants = pd.concat([targets, controls], ignore_index=True)
    for col in ['ref', 'alt', 'hg38_pos', 'hg38_chrom', 'locus_id', 'match_stratum', 'unit_id']:
        assert variants.groupby('variant_key')[col].nunique().le(1).all(), col
    variants = variants.drop_duplicates('variant_key').sort_values('variant_key').reset_index(drop=True)
    fasta = Fasta(str(FASTA), as_raw=True, sequence_always_upper=True, rebuild=False)
    sequences, statuses, gc_bins, gc_fractions = [], [], [], []
    for row in variants.itertuples():
        seq, status = '', 'sequence_boundary'
        if row.chrom in fasta and 50 <= row.pos0 < len(fasta[row.chrom]) - 50:
            seq = str(fasta[row.chrom][row.pos0 - 50:row.pos0 + 51])
            status = 'scored'
            if len(seq) != 101 or set(seq) - set('ACGT'):
                status = 'ambiguous_or_incomplete_sequence'
            elif seq[50] != row.ref:
                status = 'ref_mismatch'
        central = seq[25:76] if status == 'scored' else ''
        fraction = (central.count('G') + central.count('C')) / 51 if central else np.nan
        gc_bins.append(min(9, int(10 * fraction)) if central else -1)
        gc_fractions.append(fraction)
        sequences.append(seq)
        statuses.append(status)
    fasta.close()
    variants['gc_bin'], variants['gc_fraction'], variants['score_status'] = gc_bins, gc_fractions, statuses
    variants['maf'] = pd.to_numeric(variants.maf, errors='raise')
    meta = variants.set_index('variant_key')
    for cell in CELLS:
        hit = np.zeros(len(variants), dtype=bool)
        for chrom, group in variants.groupby('chrom'):
            hit[group.index] = tracks[cell].contains(chrom, group.pos0.to_numpy())
        variants[cell + '_SNP_DNase'] = hit
    assert meta.loc[targets.variant_key, 'score_status'].eq('scored').all()
    np.testing.assert_array_equal(meta.loc[targets.variant_key, 'gc_bin'], targets.gc_bin.astype(int))
    controls['gc_bin'] = controls.variant_key.map(meta.gc_bin)
    controls['score_status'] = controls.variant_key.map(meta.score_status)
    assert set(zip(requests.method, requests.variant_key)) == set(zip(targets.method, targets.variant_key))
    columns = ['variant_key', 'rsid', 'chrom', 'pos0', 'ref', 'alt', 'locus_id', 'unit_id',
        'match_stratum', 'maf', 'maf_bin', 'gc_bin', 'gc_fraction', 'score_status', 'finemap_pip', 'gctb_PIP']
    variants[columns + [c + '_SNP_DNase' for c in CELLS]].to_csv(out / 'variants.tsv.gz', sep='\t', index=False)
    np.save(out / 'sequences.npy', np.array(sequences))
    controls.to_csv(out / 'controls.tsv.gz', sep='\t', index=False)
    targets.to_csv(out / 'targets.tsv.gz', sep='\t', index=False)
    requests.to_csv(out / 'requests.tsv.gz', sep='\t', index=False)
    motifs = pd.DataFrame({'selected_motif_id': sorted(set(requests.selected_motif_id))})
    motifs['shard'] = np.arange(len(motifs)) % 32
    motifs.to_csv(out / 'motifs.tsv', sep='\t', index=False)
    membership.to_csv(out / 'ld_unit_membership.tsv', sep='\t', index=False)
    inputs = [input_path, PANEL / trait / 'locus_qc.tsv', membership_path, receipt_path, PFMS,
              V2 / 'prepared' / trait / 'targets.tsv.gz', V2 / 'prepared' / trait / 'requests.tsv.gz']
    inputs += [SOURCE / 'input' / f'{c}_NDR_Called_Footprints.bed' for c in CELLS]
    inputs += [r['path'] for r in receipt['files']]
    for record in receipt['files']:
        assert sha(record['path']) == record['sha256']
    save_json(out / 'input_manifest.json', {str(p): sha(p) for p in inputs})
    save_json(out / 'COMPLETE.json', dict(trait=trait, status='prepared_crosslocus_accessible',
        requests=len(requests), target_method_rows=len(targets), cached_variants=len(variants),
        control_method_rows=len(controls), motifs=len(motifs), selection_counts=dict(counters),
        sequence_status=variants.score_status.value_counts().to_dict(), signature=signature(__file__),
        outputs={p.name: sha(p) for p in out.iterdir() if p.is_file()}))
    print((out / 'COMPLETE.json').read_text(), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trait', choices=TRAITS, required=True)
    main(p.parse_args().trait)
