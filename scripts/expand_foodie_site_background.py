#!/usr/bin/env python3
"""Uncapped local controls; append-only, descriptive chain calibration."""
import argparse
from collections import Counter
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from eregulon_calibration_common import (
    RUN as PARENT, PREVIOUS, PFMS, FASTA, CELLS, TRAITS, read, sha, tail_summary,
)
from run_motif_perturbation_pilot import (
    chunks, strata, stable_order, Intervals, load_pwms, score_batch, score_scalar,
)

ROOT = PARENT.parent / 'foodie_background_exhaustive_20261021'
PANEL = Path('/__vartfbridge__/work/finemap_gctb_foodie_ai_20261010/panel/traits')
KEYS = ['trait', 'method', 'cell', 'variant_key', 'selected_motif_id']


def save_json(path, obj):
    with Path(path).open('x') as handle:
        json.dump(obj, handle, indent=2)
        handle.write('\n')


def signature():
    paths = [Path(__file__), Path(__file__).with_name('eregulon_calibration_common.py'),
             Path(__file__).with_name('run_motif_perturbation_pilot.py'),
             ROOT / 'analysis_plan.md']
    return {str(p): sha(p) for p in paths}


def matching_indices(binding, hit, target, controls):
    bound = controls[np.abs(binding[controls] - binding[target]) <= .1 + 1e-12]
    return bound, bound[hit[bound] == hit[target]]


def background_gate(n, stability, rank, excess):
    return n >= 100 and stability == 'nested_means_within20pct' and rank <= .05 and excess > 0


def normalize_coordinates(frame):
    result = frame.copy()
    result['hg38_chrom'] = result.hg38_chrom.astype(str).str.removeprefix('chr')
    result['hg38_pos'] = pd.to_numeric(result.hg38_pos, errors='raise').astype(np.int64)
    return result


def prepare(trait):
    from pyfaidx import Fasta

    out = ROOT / 'prepared' / trait
    out.mkdir(parents=True, exist_ok=False)
    chain_path = PARENT / 'results/chain_evidence_by_trait_method.tsv.gz'
    chain = read(chain_path)
    selected = chain.loc[chain.trait.eq(trait) & chain.is_program_target
                         & chain.selected_motif_id.ne('')].copy()
    requests = selected[KEYS].drop_duplicates().sort_values(KEYS).reset_index(drop=True)
    assert len(requests) and not requests.duplicated(KEYS).any()
    source = PREVIOUS / 'results' / trait
    targets = read(source / 'targets.tsv.gz', dtype={'hg38_chrom': str})
    wanted = set(zip(requests.method, requests.variant_key))
    targets = targets.loc[[(m, k) in wanted for m, k in zip(targets.method, targets.variant_key)]]
    assert set(zip(targets.method, targets.variant_key)) == wanted
    assert targets.valid_maf.all() and targets.score_status.eq('scored').all()
    needed = {m: set(g.stratum) for m, g in targets.groupby('method')}
    loci = {m: set(g.locus_id) for m, g in targets.groupby('method')}
    qc = read(PANEL / trait / 'locus_qc.tsv', dtype=str)
    saturated = set(qc.loc[qc.kmax10_saturation_screen.eq('True'), 'locus_id'])
    locus_counts, maf_counts = Counter(), Counter()
    controls = []
    input_path = PANEL / trait / 'finemap_gctb_all.tsv.gz'
    for method, frame in chunks(input_path, saturated):
        d = frame.loc[frame.is_snv & frame.valid_maf & frame.pip.lt(.01)
                      & frame.locus_id.isin(loci.get(method, set()))].copy()
        locus_counts.update({(method, k): int(n) for k, n in d.groupby('locus_id').size().items()})
        maf_counts.update({(method, k, int(b)): int(n)
                           for (k, b), n in d.groupby(['locus_id', 'maf_bin']).size().items()})
        d = strata(d)
        controls.append(d.loc[d.stratum.isin(needed.get(method, set()))])
    controls = pd.concat(controls, ignore_index=True)
    assert not controls.duplicated(['method', 'variant_key']).any()
    controls['sample_order'] = controls.variant_key.map(stable_order)
    controls = controls.sort_values(['sample_order', 'variant_key']).reset_index(drop=True)
    for method, group in controls.groupby('method'):
        assert not (set(group.variant_key) & set(targets.loc[targets.method.eq(method), 'variant_key']))
    variants = pd.concat([normalize_coordinates(targets), normalize_coordinates(controls)], ignore_index=True)
    for col in ['ref', 'alt', 'hg38_chrom', 'hg38_pos', 'stratum']:
        assert variants.groupby('variant_key')[col].nunique().le(1).all(), col
    variants = variants.drop_duplicates('variant_key').sort_values('variant_key').reset_index(drop=True)
    variants['chrom'] = 'chr' + variants.hg38_chrom.astype(str).str.removeprefix('chr')
    variants['pos0'] = variants.hg38_pos.astype(int) - 1
    fasta = Fasta(str(FASTA), as_raw=True, sequence_always_upper=True, rebuild=False)
    sequences, statuses, gc_bins = [], [], []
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
        gc_bins.append(min(9, int(10 * (central.count('G') + central.count('C')) / 51)) if central else -1)
        sequences.append(seq)
        statuses.append(status)
    fasta.close()
    variants['score_status'], variants['gc_bin'] = statuses, gc_bins
    meta = variants.set_index('variant_key')
    assert meta.loc[targets.variant_key, 'score_status'].eq('scored').all()
    np.testing.assert_array_equal(meta.loc[targets.variant_key, 'gc_bin'], targets.gc_bin.astype(int))
    controls['gc_bin'] = controls.variant_key.map(meta.gc_bin)
    controls['score_status'] = controls.variant_key.map(meta.score_status)
    groups = {(m, s): g for (m, s), g in controls.groupby(['method', 'stratum'])}
    old_pairs = read(source / 'matched_pairs.tsv.gz')
    old_pairs = old_pairs.loc[[(m, k) in wanted for m, k in zip(old_pairs.method, old_pairs.target)]]
    old_candidates = read(source / 'candidate_controls.tsv.gz')
    old_pre_gc_counts = old_candidates.groupby(['method', 'stratum']).size()
    old_gc_counts = old_pairs.groupby(['method', 'target']).size()
    attrition = []
    control_groups = {}
    for row in targets.itertuples():
        group = groups.get((row.method, row.stratum), controls.iloc[:0])
        valid = group.loc[group.score_status.eq('scored')]
        same_gc = valid.loc[valid.gc_bin.eq(int(row.gc_bin))]
        control_groups[(row.method, row.variant_key)] = set(same_gc.variant_key)
        attrition.append(dict(trait=trait, method=row.method, variant_key=row.variant_key,
            locus_id=row.locus_id, n_same_locus=locus_counts[(row.method, row.locus_id)],
            n_same_maf=maf_counts[(row.method, row.locus_id, int(row.maf_bin))],
            n_same_substitution=len(group), n_valid_sequence=len(valid), n_same_gc=len(same_gc),
            old_pre_gc_capped_pool=int(old_pre_gc_counts.get((row.method, row.stratum), 0)),
            old_gc_capped_pool=int(old_gc_counts.get((row.method, row.variant_key), 0))))
    for row in old_pairs.itertuples():
        assert row.control in control_groups[(row.method, row.target)], ('old_control_lost', row)
    variants[['variant_key', 'chrom', 'pos0', 'ref', 'alt', 'stratum', 'gc_bin', 'score_status',
              'finemap_pip', 'gctb_PIP']].to_csv(out / 'variants.tsv.gz', sep='\t', index=False)
    np.save(out / 'sequences.npy', np.array(sequences))
    controls.to_csv(out / 'controls.tsv.gz', sep='\t', index=False)
    targets.to_csv(out / 'targets.tsv.gz', sep='\t', index=False)
    requests.to_csv(out / 'requests.tsv.gz', sep='\t', index=False)
    old_pairs.to_csv(out / 'old_pairs.tsv.gz', sep='\t', index=False)
    pd.DataFrame(attrition).to_csv(out / 'attrition.tsv', sep='\t', index=False)
    motifs = pd.DataFrame({'selected_motif_id': sorted(set(requests.selected_motif_id))})
    motifs['shard'] = np.arange(len(motifs)) % 32
    motifs.to_csv(out / 'motifs.tsv', sep='\t', index=False)
    inputs = [input_path, PANEL / trait / 'locus_qc.tsv', chain_path,
              source / 'targets.tsv.gz', source / 'matched_pairs.tsv.gz',
              source / 'candidate_controls.tsv.gz', PFMS,
              PARENT / 'base/dnase_receipt.json']
    manifest = {str(p): sha(p) for p in inputs}
    receipt = json.loads((PARENT / 'base/dnase_receipt.json').read_text())
    for record in receipt['files']:
        manifest[record['path']] = sha(record['path'])
    # The existing upstream manifest supplies the reference provenance; no genome copy.
    manifest[str(PARENT / 'base/input_manifest.json')] = sha(PARENT / 'base/input_manifest.json')
    save_json(out / 'input_manifest.json', manifest)
    save_json(out / 'COMPLETE.json', dict(trait=trait, status='prepared_uncapped',
        requests=len(requests), target_method_rows=len(targets), target_variants=targets.variant_key.nunique(),
        motifs=len(motifs), unique_cached_variants=len(variants), control_method_rows=len(controls),
        sequence_status=variants.score_status.value_counts().to_dict(), old_pairs_verified=len(old_pairs),
        signature=signature(), output_sha256={p.name: sha(p) for p in out.iterdir() if p.is_file()}))
    print((out / 'COMPLETE.json').read_text(), flush=True)


def score(trait, shard, limit=0):
    prepared = ROOT / 'prepared' / trait
    ready = json.loads((prepared / 'COMPLETE.json').read_text())
    assert ready['signature'] == signature()
    for name, digest in ready['output_sha256'].items():
        assert sha(prepared / name) == digest, name
    variants = read(prepared / 'variants.tsv.gz')
    sequences = np.load(prepared / 'sequences.npy')
    vi = {k: i for i, k in enumerate(variants.variant_key)}
    targets = read(prepared / 'targets.tsv.gz').set_index(['method', 'variant_key'])
    controls = read(prepared / 'controls.tsv.gz')
    groups = {(m, s, int(gc)): np.array([vi[k] for k in g.variant_key], dtype=int)
              for (m, s, gc), g in controls.loc[controls.score_status.eq('scored')].groupby(['method', 'stratum', 'gc_bin'])}
    requests = read(prepared / 'requests.tsv.gz')
    motifs = read(prepared / 'motifs.tsv')
    motifs = motifs.loc[motifs.shard.eq(shard), 'selected_motif_id'].tolist()
    if limit:
        motifs = motifs[:limit]
    pwms = load_pwms(PFMS, set(motifs))
    tracks_receipt = json.loads((PARENT / 'base/dnase_receipt.json').read_text())
    tracks = {c: Intervals([r['path'] for r in tracks_receipt['files'] if r['cell'] == c]) for c in CELLS}
    attrition = read(prepared / 'attrition.tsv').set_index(['method', 'variant_key'])
    old = read(PARENT / 'results/site_background.tsv.gz')
    old = old.loc[old.trait.eq(trait) & old.motif_id.isin(motifs)].set_index(['method', 'cell', 'variant_key', 'motif_id'])
    pairs = read(prepared / 'old_pairs.tsv.gz')
    old_pool = {(m, k): np.array([vi[x] for x in g.control], dtype=int) for (m, k), g in pairs.groupby(['method', 'target'])}
    sig = {**signature(), str(prepared / 'COMPLETE.json'): sha(prepared / 'COMPLETE.json')}
    for motif in motifs:
        folder = ROOT / 'shards' / trait / motif
        checkpoint = folder / 'COMPLETE.json'
        if checkpoint.exists():
            rec = json.loads(checkpoint.read_text())
            assert rec['signature'] == sig
            for name, digest in rec['outputs'].items():
                assert sha(folder / rec['attempt'] / name) == digest
            continue
        out = folder / ('attempt_' + os.environ.get('SLURM_JOB_ID', 'local'))
        out.mkdir(parents=True, exist_ok=False)
        req = requests.loc[requests.selected_motif_id.eq(motif)]
        pools = {}
        needed = set(req.variant_key.map(vi))
        for method, key in req[['method', 'variant_key']].drop_duplicates().itertuples(index=False):
            target = targets.loc[(method, key)]
            pool = groups.get((method, target.stratum, int(target.gc_bin)), np.array([], dtype=int))
            pools[(method, key)] = pool
            needed.update(pool)
        ii = np.array(sorted(needed), dtype=int)
        values = np.vstack([score_batch(sequences[part].tolist(), variants.alt.iloc[part].tolist(), pwms[motif])
                            for part in np.array_split(ii, max(1, int(np.ceil(len(ii) / 10000))))])
        for j in sorted({0, len(ii) // 2, len(ii) - 1}):
            np.testing.assert_allclose(values[j], score_scalar(str(sequences[ii[j]]), variants.alt.iloc[ii[j]], pwms[motif]), atol=1e-10, rtol=0)
        scores = np.full((len(variants), 6), np.nan)
        scores[ii] = values
        binding = np.maximum(scores[:, 0], scores[:, 1]) / pwms[motif].max(axis=1).sum()
        hits = {}
        for cell in CELLS:
            hit = np.zeros(len(variants), dtype=bool)
            for chrom, group in variants.iloc[ii].groupby('chrom'):
                ids = group.index.to_numpy()
                hit[ids] = tracks[cell].contains(chrom, group.pos0.to_numpy()) & tracks[cell].contains(chrom, group.pos0.to_numpy() + scores[ids, 4])
            hits[cell] = hit
        rows = []
        for row in req.itertuples():
            i = vi[row.variant_key]
            pool = pools[(row.method, row.variant_key)]
            bound, matched = matching_indices(binding, hits[row.cell], i, pool)
            observed = abs(scores[i, 3])
            info = tail_summary(observed, np.abs(scores[matched, 3]))
            before = old.loc[(row.method, row.cell, row.variant_key, motif)]
            np.testing.assert_allclose(scores[i, 3], float(before.observed_modulation), atol=1e-10, rtol=0)
            np.testing.assert_allclose(binding[i], float(before.binding_fraction), atol=1e-10, rtol=0)
            _, previous = matching_indices(binding, hits[row.cell], i, old_pool.get((row.method, row.variant_key), np.array([], dtype=int)))
            assert len(previous) == before.n_controls and set(previous) <= set(matched)
            other_column = 'gctb_PIP' if row.method == 'FINEMAP' else 'finemap_pip'
            other_high = pd.to_numeric(variants[other_column], errors='coerce').ge(.1).to_numpy()
            sensitivity = tail_summary(observed, np.abs(scores[matched[~other_high[matched]], 3]))
            positions = variants.pos0.iloc[matched]
            bins = (positions // 10000).value_counts()
            stats = attrition.loc[(row.method, row.variant_key)].to_dict()
            stats.pop('trait')
            rows.append(dict(trait=trait, method=row.method, cell=row.cell, variant_key=row.variant_key,
                selected_motif_id=motif, **stats, observed_modulation=scores[i, 3], binding_fraction=binding[i],
                target_in_DNase=bool(hits[row.cell][i]), **info, binding_only_n=len(bound),
                old_n_controls=int(before.n_controls), old_empirical_tail_rank=before.empirical_tail_rank,
                n_added_controls=len(matched) - int(before.n_controls),
                other_method_high_pip_controls=int(other_high[matched].sum()),
                sensitivity_n_controls=sensitivity['n_controls'], sensitivity_tail_rank=sensitivity['empirical_tail_rank'],
                distinct_control_positions=positions.nunique(),
                max_10kb_bin_share=float(bins.max() / len(matched)) if len(matched) else np.nan,
                ld_independence_validated=False, motif_selection_adjusted=False))
        pd.DataFrame(rows).to_csv(out / 'site_background_v2.tsv.gz', sep='\t', index=False)
        audit = variants.iloc[ii][['variant_key', 'chrom', 'pos0']].reset_index(drop=True)
        for j, name in enumerate(['ref_score', 'alt_score', 'delta_alt_ref', 'modulation', 'center_offset', 'reverse_strand']):
            audit[name] = values[:, j]
        audit['binding_fraction'] = binding[ii]
        for cell in CELLS:
            audit[cell + '_joint_DNase'] = hits[cell][ii]
        audit.to_csv(out / 'scored_pool.tsv.gz', sep='\t', index=False)
        save_json(checkpoint, dict(trait=trait, motif=motif, rows=len(rows), scored_variants=len(ii),
            scalar_checks=min(3, len(ii)), old_site_checks=len(rows), attempt=out.name, signature=sig,
            outputs={p.name: sha(p) for p in out.iterdir()}))
        print(trait, motif, len(rows), 'records', len(ii), 'scored', flush=True)


def collect():
    all_sites, checkpoints = [], []
    for trait in TRAITS:
        prepared = ROOT / 'prepared' / trait
        for motif in read(prepared / 'motifs.tsv').selected_motif_id:
            folder = ROOT / 'shards' / trait / motif
            rec = json.loads((folder / 'COMPLETE.json').read_text())
            for path, digest in rec['signature'].items():
                assert sha(path) == digest
            for name, digest in rec['outputs'].items():
                assert sha(folder / rec['attempt'] / name) == digest
            sites = read(folder / rec['attempt'] / 'site_background_v2.tsv.gz')
            assert len(sites) == rec['rows']
            all_sites.append(sites)
            checkpoints.append(rec)
    site = pd.concat(all_sites, ignore_index=True)
    expected = pd.concat([read(ROOT / 'prepared' / t / 'requests.tsv.gz') for t in TRAITS])
    assert not site.duplicated(KEYS).any()
    assert set(map(tuple, site[KEYS].to_numpy())) == set(map(tuple, expected[KEYS].to_numpy()))
    n = site.n_controls
    tail = pd.to_numeric(site.empirical_tail_rank, errors='coerce')
    np.testing.assert_allclose(tail[n.gt(0)], (site.loc[n.gt(0), 'tail_exceedances'] + 1) / (n[n.gt(0)] + 1))
    assert tail[n.eq(0)].isna().all()
    assert site.n_controls.ge(site.old_n_controls).all()
    stages = ['n_same_locus', 'n_same_maf', 'n_same_substitution', 'n_valid_sequence', 'n_same_gc', 'binding_only_n', 'n_controls']
    assert (np.diff(site[stages].to_numpy(), axis=1) <= 0).all()
    old = read(PARENT / 'results/chain_evidence_by_trait_method.tsv.gz')
    renamed = site.rename(columns={c: 'v2_' + c for c in site if c not in KEYS})
    merged = old.merge(renamed, on=KEYS, how='left', validate='many_to_one', sort=False)
    assert len(merged) == len(old)
    pd.testing.assert_frame_equal(merged[old.columns], old)
    requested = merged.is_program_target & merged.selected_motif_id.ne('')
    assert merged.loc[requested, 'v2_n_controls'].notna().all()
    num = lambda c: pd.to_numeric(merged[c], errors='coerce')
    merged['v2_background_screen_pass'] = [background_gate(a, b, c, d) for a, b, c, d in zip(
        num('v2_n_controls'), merged.v2_background_stability, num('v2_empirical_tail_rank'), num('v2_observed_minus_background'))]
    fm, gc = num('finemap_eligible_pip'), num('gctb_eligible_pip')
    merged['v2_same_trait_strong_genetics'] = fm.ge(.9) | gc.ge(.9) | (fm.ge(.5) & gc.ge(.5))
    merged['v2_candidate_screen_pass'] = (merged.v2_background_screen_pass & merged.is_program_target
        & merged.v2_same_trait_strong_genetics & merged.motif_screen_pass & merged.expressed_both_reps)
    merged['v2_other_method_sensitivity_pass'] = num('v2_sensitivity_n_controls').ge(20) & num('v2_sensitivity_tail_rank').le(.05)
    merged['v2_priority'] = 'D_unresolved_or_incomplete'
    merged.loc[merged.v2_candidate_screen_pass, 'v2_priority'] = 'B_background_supported_exploratory'
    strongest = (merged.v2_candidate_screen_pass & merged.selected_motif_reference_supported
        & merged.ai_status.eq('multifamily_direction_concordant') & merged.v2_other_method_sensitivity_pass)
    merged.loc[strongest, 'v2_priority'] = 'A_provisional_validation_priority'
    # Preserve candidates with strong existing evidence but inadequate background.
    limited = (merged.priority.str.startswith('P1') & merged.is_program_target
               & num('v2_n_controls').lt(100))
    merged.loc[limited, 'v2_priority'] = 'C_strong_existing_background_unresolved'
    merged['v2_claim'] = 'descriptive_prioritization_not_validated_causality_or_FDR'
    chain = read(PARENT / 'results/chains_with_calibration_index.tsv.gz')
    agg = merged.groupby('chain_id').agg(
        v2_calibrated_records=('v2_n_controls', 'count'),
        v2_adequate_count_records=('v2_n_controls', lambda x: int((pd.to_numeric(x, errors='coerce') >= 100).sum())),
        v2_supported_records=('v2_candidate_screen_pass', 'sum'),
        v2_provisional_A_records=('v2_priority', lambda x: int(x.eq('A_provisional_validation_priority').sum())),
        v2_best_exploratory_tier=('v2_priority', 'min')).reset_index()
    combined = chain.merge(agg, on='chain_id', how='left', validate='one_to_one', sort=False)
    pd.testing.assert_frame_equal(combined[chain.columns], chain)
    out = ROOT / 'results'
    out.mkdir(exist_ok=False)
    summary_dir = out / 'summary'
    summary_dir.mkdir()
    site.to_csv(out / 'site_background_v2.tsv.gz', sep='\t', index=False)
    merged.to_csv(out / 'chain_evidence_v2_by_trait_method.tsv.gz', sep='\t', index=False)
    combined.to_csv(out / 'chains_preserved_with_v2.tsv.gz', sep='\t', index=False)
    candidates = merged.loc[merged.v2_candidate_screen_pass].copy()
    candidates.to_csv(out / 'background_supported_candidate_records.tsv.gz', sep='\t', index=False)
    p1 = merged.loc[merged.priority.str.startswith('P1') & merged.is_program_target]
    for name, frame in [('all', merged.loc[requested]), ('P1', p1)]:
        frame.groupby(['trait', 'cell', 'v2_background_status']).agg(
            chain_records=('chain_id', 'size'), variants=('variant_key', 'nunique')).reset_index().to_csv(
                summary_dir / f'{name}_background_coverage.tsv', sep='\t', index=False)
    site.groupby(['trait', 'method']).agg(records=('variant_key', 'size'),
        old_controls=('old_n_controls', 'sum'), new_controls=('n_controls', 'sum'),
        median_controls=('n_controls', 'median'), max_controls=('n_controls', 'max'),
        adequate_records=('n_controls', lambda x: int(x.ge(100).sum()))).reset_index().to_csv(
            summary_dir / 'site_expansion.tsv', sep='\t', index=False)
    site.groupby('trait')[stages].median().to_csv(summary_dir / 'median_attrition.tsv', sep='\t')
    # This bounded table keeps alternate TF/gene hypotheses; no top-gene collapse.
    display = ['chain_id', 'rsid', 'variant_key', 'cell', 'human_tf_symbols', 'target_gene_symbol',
        'selected_motif_id', 'selected_motif_reference_supported', 'trait', 'method', 'method_pip',
        'priority', 'ai_status', 'v2_priority', 'v2_n_controls', 'v2_old_n_controls',
        'v2_empirical_tail_rank', 'v2_background_stability', 'v2_sensitivity_n_controls',
        'v2_sensitivity_tail_rank', 'v2_max_10kb_bin_share']
    ranked = merged.loc[merged.is_program_target & merged.priority.str.startswith('P1')].copy()
    ranked['sort_rank'] = pd.to_numeric(ranked.v2_empirical_tail_rank, errors='coerce')
    ranked = ranked.sort_values(['v2_priority', 'sort_rank', 'chain_id', 'trait', 'method'], na_position='last')
    ranked[display].head(200).to_csv(summary_dir / 'P1_bounded_records.tsv', sep='\t', index=False)
    candidates[display].head(200).to_csv(summary_dir / 'supported_bounded_records.tsv', sep='\t', index=False)
    summary = dict(status='completed_append_only_audit_passed', exact_site_records=len(site),
        background_status=site.background_status.value_counts().to_dict(),
        P1_chain_record_background=p1.v2_background_status.value_counts().to_dict(),
        motif_checkpoints=len(checkpoints), scalar_checks=sum(r['scalar_checks'] for r in checkpoints),
        old_site_comparisons=sum(r['old_site_checks'] for r in checkpoints),
        chain_rows_preserved=len(chain), chain_trait_method_rows_preserved=len(old),
        candidate_screen_records=len(candidates), candidate_screen_variants=candidates.variant_key.nunique(),
        provisional_A_records=int(strongest.sum()), provisional_A_variants=merged.loc[strongest, 'variant_key'].nunique(),
        original_columns_unchanged=True, biological_exchangeability_validated=False,
        ld_independent_controls_validated=False, full_output_root=str(out))
    save_json(summary_dir / 'summary.json', summary)
    save_json(out / 'COMPLETE.json', dict(signature=signature(), summary=summary,
        preserved_input_sha256={str(p): sha(p) for p in [PARENT / 'results/chain_evidence_by_trait_method.tsv.gz',
              PARENT / 'results/chains_with_calibration_index.tsv.gz', PARENT / 'results/program_tests.tsv.gz',
              PARENT / 'base/sldsc_29traits_all.tsv']}))
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['prepare', 'score', 'collect'])
    parser.add_argument('--trait', choices=TRAITS)
    parser.add_argument('--shard', type=int)
    parser.add_argument('--limit', type=int, default=0)
    args = parser.parse_args()
    if args.stage == 'prepare':
        assert args.trait
        prepare(args.trait)
    elif args.stage == 'score':
        assert args.trait and args.shard is not None and 0 <= args.shard < 32
        score(args.trait, args.shard, args.limit)
    else:
        collect()
