#!/usr/bin/env python3
"""Catalogue full-QC MCH variants and validate accessible-SNP LD from a superset."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

from prepare_mch_allqc_enrichment import (
    CELLS, FIELDS, METHODS, classify, dump, sha,
)
from build_motif_ld_units import UnionFind, decode, merge_spans
from run_motif_perturbation_pilot import Intervals


BASE = Path('/__vartfbridge__/work/varTFBridge')
PANEL = Path('/__vartfbridge__/work/finemap_gctb_foodie_ai_20261010/panel/traits/MCH')
OLD = BASE / 'foodie_mch_enrichment_allqc_20261025/preparation'
NETWORK = BASE / 'foodie_eregulon_calibration_20261021/base'
GENOME = BASE / 'foodie_genomewide_background_20261021'
LD = '/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr{}_GEL'
FASTA = Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')


def read(path, **kwargs):
    return pd.read_csv(path, sep='\t', keep_default_na=False, **kwargs)


def verify_checkpoint(folder, key):
    record = json.loads((folder / 'COMPLETE.json').read_text())
    for name, digest in record[key].items():
        if sha(folder / name) != digest:
            raise ValueError('Changed checkpoint file: ' + str(folder / name))
    return record


def regions(loci):
    rows = []
    for row in loci.itertuples(index=False):
        match = re.fullmatch(r'MCHclump_chr(\d+)_(\d+)_(\d+)', row.locus_id)
        if not match:
            raise ValueError(row.locus_id)
        chrom, start, end = map(int, match.groups())
        rows.append(dict(locus_id=row.locus_id, chrom=chrom, start=start-1, end=end,
                         oversized=str(row.oversized) == 'True'))
    return pd.DataFrame(rows)


def locus_units(loci, data, threshold):
    """Merge whole loci sharing a superset LD block; never split a posterior."""
    graph = UnionFind(loci.locus_id)
    column = 'genome_unit_r2_' + str(threshold)
    for _, group in data.groupby(column, sort=False):
        ids = list(group.locus_id.unique())
        for value in ids[1:]:
            graph.union(ids[0], value)
    merge_spans(loci, graph)
    result = []
    for _, group in loci.assign(root=loci.locus_id.map(graph.find)).groupby('root'):
        start, end = int(group.start.min()), int(group.end.max())
        unit = f'MCH_allqc_chr{int(group.chrom.iloc[0])}_{start}_{end}_r2{threshold}'
        for row in group.itertuples(index=False):
            result.append(dict(locus_id=row.locus_id, chrom=int(row.chrom), threshold=threshold,
                               unit_id=unit, unit_start=start, unit_end=end))
    return pd.DataFrame(result)


def main(args):
    from pyfaidx import Fasta

    out = args.run / 'prepared'
    out.mkdir(parents=True, exist_ok=False)
    verify_checkpoint(OLD, 'outputs_sha256')
    old_manifest = json.loads((OLD / 'input_manifest.json').read_text())
    for record in old_manifest['inputs']:
        if sha(record['path']) != record['sha256']:
            raise ValueError('Prior input changed: ' + record['path'])
    loci = read(PANEL / 'locus_qc.tsv', dtype=str)
    regional = regions(loci)
    saturated = set(loci.loc[loci.kmax10_saturation_screen.eq('True'), 'locus_id'])
    receipt = json.loads((NETWORK / 'dnase_receipt.json').read_text())
    for item in receipt['files']:
        if sha(item['path']) != item['sha256']:
            raise ValueError('DNase resource changed')
    dnase = {cell: Intervals([Path(x['path']) for x in receipt['files'] if x['cell'] == cell])
             for cell in CELLS}
    pieces, counts = [], Counter()
    with gzip.open(out / 'allqc_chromosome_membership.tsv.gz', 'xt') as handle:
        first = True
        for frame in pd.read_csv(PANEL / 'finemap_gctb_all.tsv.gz', sep='\t', dtype=str,
                                 keep_default_na=False, usecols=FIELDS, chunksize=100000):
            counts['input_rows'] += len(frame)
            states = classify(frame, saturated)
            use = states['FINEMAP']['eligible'] | states['GCTB']['eligible']
            data = frame.loc[use, ['variant_key', 'rsid', 'locus_id', 'oversized', 'hg38_chrom',
                                   'hg38_pos', 'ref', 'alt', 'maf']].copy()
            data['chromosome_unit'] = 'MCH_chr' + data.hg38_chrom
            for method in METHODS:
                data[method + '_eligible_pip'] = states[method]['eligible_pip'].loc[data.index]
                data[method + '_qc_eligible'] = states[method]['eligible'].loc[data.index]
                for size in ('False', 'True'):
                    counts[method + ':oversized=' + size] += int(
                        (states[method]['eligible'] & frame.oversized.eq(size)).sum())
            data.to_csv(handle, sep='\t', index=False, header=first, na_rep='')
            first = False
            counts['allqc_union'] += len(data)
            snv = data.ref.str.fullmatch('[ACGT]') & data.alt.str.fullmatch('[ACGT]')
            accessible = pd.DataFrame(False, index=data.index, columns=CELLS)
            for chrom, part in data.loc[snv].groupby('hg38_chrom', sort=False):
                pos = part.hg38_pos.to_numpy(dtype=int) - 1
                for cell in CELLS:
                    accessible.loc[part.index, cell] = dnase[cell].contains('chr'+chrom, pos)
            selected = data.loc[snv & accessible.any(axis=1)].copy()
            for cell in CELLS:
                selected[cell+'_accessible'] = accessible.loc[selected.index, cell]
            pieces.append(selected)
            print('CATALOGUE', counts['input_rows'], flush=True)
    if counts['input_rows'] != json.loads((PANEL / 'summary.json').read_text())['rows']:
        raise ValueError('Incomplete source scan')
    variants = pd.concat(pieces, ignore_index=True)
    variants['oversized'] = variants.oversized.eq('True')
    variants['hg38_pos'] = variants.hg38_pos.astype(int)
    variants['maf'] = pd.to_numeric(variants.maf, errors='raise')
    if not variants.variant_key.is_unique:
        raise ValueError('Repeated accessible canonical variant')
    old = read(OLD / 'accessible_qc_snvs.tsv.gz', dtype={'hg38_chrom': str})
    common = variants.loc[~variants.oversized].set_index('variant_key').sort_index()
    previous = old.set_index('variant_key').sort_index()
    if not common.index.equals(previous.index):
        raise ValueError('Ordinary cache changed')
    for field in ['hg38_pos', 'maf', *[c+'_accessible' for c in CELLS]]:
        np.testing.assert_array_equal(common[field].to_numpy(), previous[field].to_numpy())
    for method in METHODS:
        for field in [method+'_eligible_pip', method+'_qc_eligible']:
            a, b = common[field], previous[field]
            if field.endswith('_pip'):
                np.testing.assert_allclose(pd.to_numeric(a, errors='coerce'),
                                           pd.to_numeric(b, errors='coerce'), rtol=1e-12,
                                           atol=1e-14, equal_nan=True)
            else:
                np.testing.assert_array_equal(a, b)
    fasta = Fasta(str(FASTA), as_raw=True, sequence_always_upper=True, rebuild=False)
    seqs, gc, status = [], [], []
    for row in variants.itertuples(index=False):
        chrom, point = 'chr'+row.hg38_chrom, int(row.hg38_pos)-1
        seq = str(fasta[chrom][max(0, point-50):point+51])
        if point < 50 or len(seq) != 101:
            state = 'sequence_boundary'
        elif seq[50] != row.ref:
            raise ValueError('REF mismatch: ' + row.variant_key)
        elif set(seq)-set('ACGT'):
            state = 'sequence_ambiguous'
        else:
            state = 'scoreable'
        status.append(state)
        seqs.append(seq if state == 'scoreable' else '')
        gc.append((seq[25:76].count('G')+seq[25:76].count('C'))/51
                  if state == 'scoreable' else np.nan)
    fasta.close()
    variants['gc51'], variants['sequence_status'] = gc, status
    variants.loc[variants.sequence_status.ne('scoreable')].to_csv(
        out/'sequence_exclusions.tsv.gz', sep='\t', index=False)
    keep = variants.sequence_status.eq('scoreable').to_numpy()
    seqs = np.asarray(seqs, dtype='U101')[keep]
    variants = variants.loc[keep].reset_index(drop=True)
    memberships, reference_checks = [], []
    for chrom in map(str, range(1, 23)):
        indices = variants.index[variants.hg38_chrom.eq(chrom)]
        data = variants.loc[indices].copy()
        prepared, ld = GENOME/'prepared'/('chr'+chrom), GENOME/'ld'/('chr'+chrom)
        prep_record = verify_checkpoint(prepared, 'outputs')
        ld_record = verify_checkpoint(ld, 'outputs')
        if ld_record['prep_checkpoint_sha256'] != sha(prepared/'COMPLETE.json'):
            raise ValueError('LD/preparation checkpoint mismatch')
        inputs = json.loads((prepared/'inputs.json').read_text())
        prefix = LD.format(chrom)
        for suffix in ('.bim', '.fam'):
            if sha(prefix+suffix) != inputs[suffix[1:]+'_sha256']:
                raise ValueError('Current reference hash mismatch')
        for suffix, record in inputs['reference_metadata'].items():
            stat = Path(prefix+suffix).stat()
            if (stat.st_size, stat.st_mtime_ns) != (record['bytes'], record['mtime_ns']):
                raise ValueError('Current reference metadata mismatch')
        background = read(prepared/'variants.tsv.gz').set_index('variant_key')
        assigned = read(ld/'variant_units.tsv.gz').set_index('variant_key')
        if not set(data.variant_key) <= set(background.index) & set(assigned.index):
            raise ValueError('Accessible SNP absent from all-pair LD superset: chr'+chrom)
        b = background.loc[data.variant_key]
        for field in ('rsid', 'ref', 'alt'):
            np.testing.assert_array_equal(b[field].to_numpy(), data[field].to_numpy())
        np.testing.assert_array_equal(b.pos0.to_numpy(), data.hg38_pos.to_numpy()-1)
        for threshold in (.1, .2):
            column = 'unit_r2_' + str(threshold)
            values = assigned.loc[data.variant_key, column].to_numpy()
            variants.loc[indices, 'genome_'+column] = values
            data['genome_'+column] = values
        n = sum(1 for _ in open(prefix+'.fam'))
        if n != 24986 or n != prep_record['n_reference']:
            raise ValueError('Reference N mismatch')
        width = (n+3)//4
        maximum = np.load(ld/'seed_pair_max_r2.npy')
        block_table = read(ld/'blocks.tsv')
        residuals = {}
        for threshold in (.1, .2):
            if not ld_record['thresholds'][str(threshold)]['all_interseed_pairs_evaluated']:
                raise ValueError('Superset did not evaluate all pairs')
            labels = np.full(len(maximum), '', dtype=object)
            for row in block_table.loc[block_table.threshold.eq(threshold)].itertuples():
                labels[int(row.start)//1000000:int(row.end)//1000000] = row.unit_id
            if (labels == '').any():
                raise ValueError('Incomplete seed-block mapping')
            cross = labels[:,None] != labels[None,:]
            residual = float(maximum[cross].max()) if cross.any() else 0.0
            if residual >= threshold + 1e-6:
                raise ValueError('Residual interblock LD exceeds threshold')
            residuals[str(threshold)] = residual
            membership = locus_units(regional.loc[regional.chrom.eq(int(chrom))], data, threshold)
            point_units = data.locus_id.map(membership.set_index('locus_id').unit_id)
            seeds = (data.hg38_pos.to_numpy()-1)//1000000
            seed_units = pd.DataFrame({'seed':seeds,'unit':point_units.to_numpy()})
            if seed_units.groupby('seed').unit.nunique().gt(1).any():
                raise ValueError('One LD seed split across locus units')
            unique = seed_units.drop_duplicates('seed')
            ii = unique.seed.to_numpy(dtype=int)
            labels_units = unique.unit.to_numpy()
            between = labels_units[:,None] != labels_units[None,:]
            local_max = maximum[np.ix_(ii,ii)]
            residual_locus = float(local_max[between].max()) if between.any() else 0.0
            if residual_locus >= threshold + 1e-6:
                raise ValueError('Residual cross-locus-unit LD exceeds threshold')
            residuals[str(threshold)+'_locus_merged'] = residual_locus
            memberships.append(membership)
        # Independently reread every selected aggregate genotype for QC. Keep
        # at most 64 deterministic sentinel vectors in memory, never on disk.
        sentinel = set(np.linspace(0, max(0,len(data)-1), min(64,len(data)), dtype=int))
        vectors, scalar_checks = {}, 0
        with open(prefix+'.bed','rb') as handle:
            if handle.read(3) != b'\x6c\x1b\x01':
                raise ValueError('Expected SNP-major PLINK BED')
            for i, row in enumerate(b.itertuples()):
                handle.seek(3+int(row.bim_index)*width)
                raw = handle.read(width)
                if len(raw) != width:
                    raise ValueError('Truncated BED row')
                x = decode(raw,n).astype(float)
                missing = np.isnan(x)
                mean = float(np.nanmean(x))
                mac = 2*(~missing).sum()*min(mean/2,1-mean/2)
                if missing.mean() > .02 or mac < 19.999:
                    raise ValueError('Genotype QC failed: '+str(row.Index))
                np.testing.assert_allclose(mean/2,row.ld_a1_frequency_actual,atol=1e-7,rtol=0)
                if i in sentinel:
                    x -= mean
                    x[missing] = 0
                    norm = np.linalg.norm(x)
                    if not norm > 0:
                        raise ValueError('Monomorphic genotype')
                    vectors[i] = x/norm
        for i in sorted(vectors):
            for j in sorted(vectors):
                if j <= i:
                    continue
                r2 = float(np.dot(vectors[i], vectors[j]))**2
                si, sj = int(b.iloc[i].pos0)//1000000, int(b.iloc[j].pos0)//1000000
                if r2 > maximum[si,sj] + 2e-6:
                    raise ValueError('Sentinel exceeds saved all-pair maximum')
                scalar_checks += 1
        reference_checks.append(dict(chrom=chrom, tested_snvs=len(data), superset_snvs=len(background),
                                     scalar_pair_checks=scalar_checks, residual_r2=residuals,
                                     prepared_checkpoint=sha(prepared/'COMPLETE.json'),
                                     ld_checkpoint=sha(ld/'COMPLETE.json')))
        print('VALIDATED_LD', chrom, len(data), scalar_checks, flush=True)
    membership = pd.concat(memberships, ignore_index=True)
    for threshold in (.1,.2):
        lookup = membership.loc[membership.threshold.eq(threshold)].set_index('locus_id')
        if set(lookup.index) != set(regional.locus_id):
            raise ValueError('Missing locus grouping')
        variants['locus_unit_r2_'+str(threshold)] = variants.locus_id.map(lookup.unit_id)
        starts, ends = variants.locus_id.map(lookup.unit_start), variants.locus_id.map(lookup.unit_end)
        pos = variants.hg38_pos-1
        if ((pos<starts)|(pos>=ends)).any():
            raise ValueError('Variant outside merged LD unit')
    membership.to_csv(out/'unit_membership.tsv',sep='\t',index=False)
    regional.to_csv(out/'regions.tsv',sep='\t',index=False)
    variants.to_csv(out/'accessible_variants.tsv.gz',sep='\t',index=False,na_rep='')
    np.save(out/'sequences.npy',seqs)
    dump(out/'summary.json',dict(status='accessible_superset_ld_validated',counts=dict(counts),
        ordinary_cache_unchanged=True,accessible_snvs=len(variants),
        ordinary_snvs=int((~variants.oversized).sum()),oversized_snvs=int(variants.oversized.sum()),
        sequence_status=dict(Counter(status)),
        reference_checks=reference_checks,
        units={str(t):int(membership.loc[membership.threshold.eq(t)].unit_id.nunique()) for t in (.1,.2)},
        full_qc_coarse_grouping='chromosome',fine_ld_scope='all accessible scoreable QC SNVs only',
        biological_exchangeability_validated=False,genotypes_saved=False))
    dump(out/'input_manifest.json',dict(old_preparation_complete_sha256=sha(OLD/'COMPLETE.json'),
        network_manifest_sha256=sha(NETWORK/'input_manifest.json'),
        code_sha256=sha(__file__),fasta_fai_sha256=sha(str(FASTA)+'.fai')))
    dump(out/'COMPLETE.json',dict(outputs={p.name:sha(p) for p in out.iterdir() if p.is_file()}))
    print('ALLQC_LD_PREPARATION_COMPLETE',flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',type=Path,required=True)
    main(parser.parse_args())
