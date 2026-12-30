#!/usr/bin/env python3
"""Audit existing K562 network edges against three external evidence layers."""

import argparse
import csv
import gzip
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np


def read(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def digest(path, algorithm='sha256'):
    result = hashlib.new(algorithm)
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1 << 20), b''):
            result.update(block)
    return result.hexdigest()


def write(path, rows, fields=None):
    if fields is None:
        fields = list(dict.fromkeys(key for row in rows for key in row))
    assert fields, path
    opener = gzip.open if path.suffix == '.gz' else open
    assert not path.exists(), path
    with opener(path, 'wt') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def number(value):
    try:
        x = float(value)
        return x if math.isfinite(x) else None
    except (ValueError, TypeError):
        return None


def expressed(a, b):
    return all(number(x) is not None and float(x) >= 1 for x in (a, b))


def peak_index(path, summit=False):
    intervals = defaultdict(list)
    with gzip.open(path, 'rt') as handle:
        for line in handle:
            row = line.split()
            if not row or not row[0].startswith('chr'):
                continue
            chrom, start, end = row[0], int(row[1]), int(row[2])
            if summit:
                offset = int(row[9])
                if not 0 <= offset < end - start:
                    continue
                center = start + offset
                start, end = max(start, center - 100), min(end, center + 101)
            intervals[chrom].append((start, end))
    result = {}
    for chrom, rows in intervals.items():
        array = np.asarray(sorted(rows), dtype=np.int64)
        result[chrom] = array[:, 0], np.maximum.accumulate(array[:, 1])
    return result


def overlap(index, chrom, start, end):
    if chrom not in index:
        return False
    starts, ends = index[chrom]
    pos = np.searchsorted(starts, end, side='left') - 1
    return bool(pos >= 0 and ends[pos] > start)


def main(project, output):
    output.mkdir(exist_ok=False)
    source = project / 'foodie_bulk_network_v1_20261021/results/scaffold/K562.reference_network.tsv.gz'
    chip_root = project / 'k562_top1_tf_crispr_20261111'
    perturb_root = project / 'k562_eregulon_perturbseq_20261111'
    tested_path = project / 'k562_cre_gene_crispr_benchmark_20261111/full/results/tested_pairs_any_overlap.tsv.gz'
    panel_path = perturb_root / 'summary/panel_qc.tsv'
    measured_path = perturb_root / 'results/measured_TF_gene.tsv.gz'
    scan_root = perturb_root / 'scan'
    raw_fp = project / 'foodie_three_cell_20261020/input/K562_NDR_Called_Footprints.bed'
    receipt = json.loads((perturb_root / 'summary/receipt.json').read_text())
    all_receipt = json.loads((project / 'k562_top1_tf_crispr_all_20261111/summary/receipt.json').read_text())
    paths = [source, panel_path, measured_path, tested_path, raw_fp,
             scan_root / 'regions.tsv', scan_root / 'links.tsv.gz',
             perturb_root / 'summary/receipt.json']
    provenance = []
    for path in paths:
        sha = digest(path)
        expected = receipt.get('input_sha256', {}).get(str(path)) or all_receipt.get('inputs', {}).get(str(path))
        assert not expected or expected == sha, path
        provenance.append(dict(path=str(path), sha256=sha, historical_sha_verified=bool(expected)))
    source_hash = provenance[0]['sha256']
    original = list(read(source))
    source_fields = list(original[0])
    assert len(original) == 181861
    footprints = {(r['Chrom'], int(r['Start']), int(r['End'])) for r in read(raw_fp)}
    panel = {r['tf']: r for r in read(panel_path)}
    assert len(panel) == 101
    profiles = {r['motif']: tf for tf, r in panel.items()}
    assert len(profiles) == len(panel)
    genes = {r['target_gene_id'] for r in original}
    measured = {}
    for row in read(measured_path):
        if row['target'] in genes:
            key = row['tf'], row['target']
            assert key not in measured
            measured[key] = row
    tested = list(read(tested_path))
    assert len(tested) == 12274
    assert all(r['ValidConnection'] == 'True' and r['CellType'] == 'K562' for r in tested)
    assert len({(r['cohort'], r['test_id']) for r in tested}) == len(tested)
    tested_by_gene = defaultdict(list)
    for row in tested:
        assert row['gene'] == row['measuredGeneEnsemblId'].split('.')[0]
        tested_by_gene[row['chrom'], row['gene']].append(row)
    regions = {r['cre_id']: r for r in read(scan_root / 'regions.tsv')}
    cre_ids = {(r['chrom'], int(r['start']), int(r['end'])): k for k, r in regions.items()}
    assert len(cre_ids) == len(regions) == 42944
    # Native rE2G links are used to audit the CRE-to-gene key and original score.
    links = defaultdict(list)
    for row in read(scan_root / 'links.tsv.gz'):
        assert row['CellType'] == 'K562' and row['isSelfPromoter'] == 'False'
        links[row['cre_id'], row['target']].append(row)
    main_peaks, summit_peaks = {}, {}
    for tf, row in panel.items():
        if row['expressed'] != 'True':
            continue
        path = chip_root / 'input/peaks' / (row['file_accession'] + '.bed.gz')
        assert digest(path, 'md5') == row['md5sum'], path
        main_peaks[tf] = peak_index(path)
        summit_peaks[tf] = peak_index(path, summit=True)
        provenance.append(dict(path=str(path), sha256=digest(path), historical_sha_verified=False,
                               official_md5_verified=True, file_accession=row['file_accession']))
    print('Verified network, assay universes, and existing ChIP peak checksums', flush=True)
    master, edge_tests, motif_edges = [], {}, defaultdict(list)
    fp_competitors, cre_competitors = defaultdict(set), defaultdict(set)
    for row in original:
        fp_competitors[row['footprint_id']].add(row['human_tf_symbols'] or row['tf_motif_label'])
        cre_competitors[row['chrom'], row['element_start'], row['element_end']].add(row['target_gene_symbol'])
    for i, row in enumerate(original):
        chrom = row['chrom']
        fs, fe = int(row['fp_start']), int(row['fp_end'])
        cs, ce = int(row['element_start']), int(row['element_end'])
        assert (chrom, fs, fe) in footprints
        tf = row['human_tf_symbols']
        tf_resolved = row['identity_status'] == 'resolved' and tf in panel
        pr = panel.get(tf, {}) if tf_resolved else {}
        key = tf, row['target_gene_id']
        pm = measured.get(key, {}) if tf_resolved else {}
        tf_expr = expressed(row['human_tf_tpm_rep1'], row['human_tf_tpm_rep2'])
        target_expr = expressed(row['target_tpm_rep1'], row['target_tpm_rep2'])
        cre_id = cre_ids.get((chrom, cs, ce), '')
        native = links.get((cre_id, row['target_gene_id']), [])
        native_match = [x for x in native if int(float(x['TargetGeneTSS'])) == int(float(row['target_tss']))]
        if native_match:
            assert any(abs(float(x['Score']) - float(row['re2g_score'])) < 1e-12 for x in native_match)
        available_chip = tf in main_peaks
        obs = []
        for tr in tested_by_gene.get((chrom, row['target_gene_id']), []):
            ts, te = int(tr['chromStart']), int(tr['chromEnd'])
            if cs < te and ts < ce:
                obs.append(tr)
        edge_tests[i] = obs
        record = dict(row)
        record.update(ledger_edge_id=f'K562_20261021_{i:06d}', source_row=i,
                      source_network_sha256=source_hash, ledger_tf=tf,
                      expression_both_TF=tf_expr, expression_both_target=target_expr,
                      chip_measurement_status='measured' if available_chip else 'not_in_frozen_expressed_ChIP_panel',
                      chip_file=pr.get('file_accession', ''), chip_experiment=pr.get('experiment', ''),
                      chip_target=pr.get('target', ''), chip_output_type=pr.get('output_type', ''),
                      regional_chip_fp_overlap=overlap(main_peaks[tf], chrom, fs, fe) if available_chip else None,
                      perturb_measurement_status='measured' if pm else 'not_measured_in_frozen_matrix',
                      perturb_p=pm.get('p', ''), perturb_log2FC=pm.get('log2FC', ''),
                      perturb_q_tf=pm.get('q_tf', ''), perturb_q_global=pm.get('q_global', ''),
                      perturb_response_supported=bool(pm and float(pm['q_tf']) <= .05),
                      perturb_response_global=bool(pm and float(pm['q_global']) <= .05),
                      TF_self_log2FC=pr.get('self_log2FC', ''), TF_self_p=pr.get('self_p', ''),
                      TF_self_kd_qc=pr.get('self_kd_qc', ''), motif_profile_in_vitro=pr.get('in_vitro_profile', ''),
                      frozen_scan_CRE=cre_id, native_rE2G_key_verified=bool(native_match),
                      crispr_tested_count=len(obs),
                      crispr_positive_count=sum(x['Regulated'] == 'True' for x in obs),
                      heldout_crispr_positive_count=sum(x['Regulated'] == 'True' and x['cohort'] == 'heldout' for x in obs),
                      competing_TFs=';'.join(sorted(fp_competitors[row['footprint_id']] - {tf})),
                      competing_CRE_targets=';'.join(sorted(cre_competitors[chrom, row['element_start'], row['element_end']] - {row['target_gene_symbol']})),
                      genetic_evidence_status='not_joined_here; existing_variant_PIP_and_QC_unchanged')
        master.append(record)
        if native_match and tf_resolved and pr.get('expressed') == 'True':
            motif_edges[cre_id, tf].append(i)
    # Select sequence sites without reading ChIP outcomes. No new motif scan.
    best_edge, best_event = {}, {}
    hit_count = 0
    for shard in range(16):
        path = scan_root / f'{shard:02d}.tsv'
        provenance.append(dict(path=str(path), sha256=digest(path), historical_sha_verified=False))
        for hit in read(path):
            if not hit.get('motif_id') or hit['motif_id'].startswith('#'):
                continue
            tf = profiles.get(hit['motif_id'])
            ids = motif_edges.get((hit['sequence_name'], tf), [])
            if not ids:
                continue
            cre = regions[hit['sequence_name']]
            start = int(cre['start']) + int(hit['start']) - 1
            end = int(cre['start']) + int(hit['stop'])
            center = (start + end - 1) // 2
            p = float(hit['p-value'])
            assert 0 < p <= 1e-4 and int(cre['start']) <= start < end <= int(cre['end'])
            site = dict(motif_profile=hit['motif_id'], motif_p_existing=hit['p-value'],
                        motif_start0=start, motif_end0=end, motif_center0=center, motif_strand=hit['strand'],
                        motif_source='existing_JASPAR2026_FIMO_5.5.8_CRE_scan_p1e-4')
            order = p, start, end, hit['strand']
            for i in ids:
                row = master[i]
                if not int(row['fp_start']) <= center < int(row['fp_end']):
                    continue
                hit_count += 1
                if i not in best_edge or order < best_edge[i][0]:
                    best_edge[i] = order, site
                for tr in edge_tests[i]:
                    if int(tr['chromStart']) <= center < int(tr['chromEnd']):
                        key = i, tr['cohort'], tr['test_id']
                        if key not in best_event or order < best_event[key][0]:
                            best_event[key] = order, site
        print(f'Audited existing motif shard {shard:02d}; motif-resolved edges={len(best_edge)}', flush=True)
    events = []
    support = defaultdict(list)
    for i, row in enumerate(master):
        tf, chrom = row['ledger_tf'], row['chrom']
        selected = best_edge.get(i, (None, {}))[1]
        row.update(selected)
        row['motif_center_chip_supported'] = (overlap(main_peaks[tf], chrom, selected['motif_center0'], selected['motif_center0'] + 1)
                                               if selected and tf in main_peaks else None)
        row['motif_scan_status'] = 'existing_site_selected' if selected else 'no_qualifying_site_or_scan_not_available'
        for tr in edge_tests[i]:
            site = best_event.get((i, tr['cohort'], tr['test_id']), (None, {}))[1]
            chip = (overlap(main_peaks[tf], chrom, site['motif_center0'], site['motif_center0'] + 1)
                    if site and tf in main_peaks else None)
            summit = (overlap(summit_peaks[tf], chrom, site['motif_center0'], site['motif_center0'] + 1)
                      if site and tf in summit_peaks else None)
            ids = set(row['supporting_motif_ids'].replace(',', ';').split(';'))
            original_profile = bool(site and site['motif_profile'] in ids)
            full_span = bool(site and int(row['fp_start']) <= site['motif_start0'] and site['motif_end0'] <= int(row['fp_end'])
                             and int(tr['chromStart']) <= site['motif_start0'] and site['motif_end0'] <= int(tr['chromEnd']))
            positive = tr['Regulated'] == 'True'
            expression_ok = row['expression_both_TF'] and row['expression_both_target']
            triple = bool(expression_ok and positive and chip is True and row['perturb_response_supported'])
            strict_sequence = bool(full_span and original_profile and float(site['motif_p_existing']) <= 1e-5) if site else False
            event = dict(ledger_edge_id=row['ledger_edge_id'], tf=tf, gene_id=row['target_gene_id'], gene=row['target_gene_symbol'],
                         chrom=chrom, footprint_id=row['footprint_id'], fp_start0=row['fp_start'], fp_end0=row['fp_end'],
                         cre_start0=row['element_start'], cre_end0=row['element_end'], target_tss=row['target_tss'],
                         re2g_score=row['re2g_score'], native_rE2G_key_verified=row['native_rE2G_key_verified'],
                         original_motif_label=row['tf_motif_label'], original_motif_assignment=row['motif_assignment_status'],
                         original_motif_profiles=row['supporting_motif_ids'], motif_matches_original_profile=original_profile,
                         motif_full_span_inside_FP_and_test=full_span, strict_sequence_pass=strict_sequence,
                         **site, chip_at_selected_motif=chip, chip_summit100=summit,
                         chip_file=row['chip_file'], chip_experiment=row['chip_experiment'], chip_target=row['chip_target'],
                         crispr_cohort=tr['cohort'], crispr_test_id=tr['test_id'], crispr_reference=tr['Reference'],
                         crispr_test_start0=tr['chromStart'], crispr_test_end0=tr['chromEnd'], crispr_Regulated_original=tr['Regulated'],
                         crispr_Significant_original=tr['Significant'], crispr_p_adjusted_original=tr['pValueAdjusted'],
                         crispr_effect_original=tr['EffectSize'], crispr_power_effect20=tr['PowerAtEffectSize20'],
                         crispr_training_overlap=tr['training_overlap'],
                         perturb_measurement_status=row['perturb_measurement_status'], perturb_p=row['perturb_p'],
                         perturb_log2FC=row['perturb_log2FC'], perturb_q_tf=row['perturb_q_tf'], perturb_q_global=row['perturb_q_global'],
                         TF_self_log2FC=row['TF_self_log2FC'], TF_self_p=row['TF_self_p'], TF_self_kd_qc=row['TF_self_kd_qc'],
                         TF_tpm_rep1=row['human_tf_tpm_rep1'], TF_tpm_rep2=row['human_tf_tpm_rep2'],
                         target_tpm_rep1=row['target_tpm_rep1'], target_tpm_rep2=row['target_tpm_rep2'],
                         motif_profile_in_vitro=row['motif_profile_in_vitro'], expression_both=expression_ok,
                         triple_supported=triple, triple_global_supported=triple and row['perturb_response_global'],
                         triple_strict_supported=triple and strict_sequence,
                         triple_strict_global_supported=triple and strict_sequence and row['perturb_response_global'],
                         triple_selfKD_supported=triple and row['TF_self_kd_qc'] == 'True',
                         competing_TFs=row['competing_TFs'], competing_CRE_targets=row['competing_CRE_targets'],
                         interpretation='cognate_occupancy + tested_interval_gene_effect + TF_gene_total_response; no_motif_or_variant_causal_validation')
            events.append(event)
            support[i].append(event)
        ev = support[i]
        row['triple_supported'] = any(x['triple_supported'] for x in ev)
        row['triple_heldout_supported'] = any(x['triple_supported'] and x['crispr_cohort'] == 'heldout' for x in ev)
        row['triple_strict_supported'] = any(x['triple_strict_supported'] for x in ev)
        row['triple_strict_global_supported'] = any(x['triple_strict_global_supported'] for x in ev)
        row['triple_selfKD_supported'] = any(x['triple_selfKD_supported'] for x in ev)
    assert len(events) == len({(x['ledger_edge_id'], x['crispr_cohort'], x['crispr_test_id']) for x in events})
    write(output / 'network_master.tsv.gz', master)
    write(output / 'crispr_edge_observations.tsv.gz', events)
    triples = [x for x in events if x['triple_supported']]
    write(output / 'triple_supported.tsv.gz', triples, list(dict.fromkeys(k for x in events for k in x)))
    # Deterministic descriptive ranking; no new aggregate confidence score.
    ordered = sorted(triples, key=lambda x: (x['crispr_cohort'] != 'heldout', not x['triple_strict_supported'],
                     not x['triple_global_supported'], x['TF_self_kd_qc'] != 'True', x['motif_profile_in_vitro'] != 'True',
                     -float(x['re2g_score']), -abs(float(x['perturb_log2FC'])), x['tf'], x['gene'], int(x['fp_start0'])))
    shortlist, seen, tf_budget = [], set(), Counter()
    for row in ordered:
        key = row['tf'], row['gene_id'], row['chrom'], row['cre_start0'], row['cre_end0']
        if key in seen or tf_budget[row['tf']] >= 3:
            continue
        seen.add(key); tf_budget[row['tf']] += 1; shortlist.append(row)
        if len(shortlist) >= 20:
            break
    write(output / 'representative_shortlist.tsv', shortlist, list(dict.fromkeys(k for x in events for k in x)))
    # Re-read written master and verify every original field, not just row counts.
    checked = 0
    for before, after in zip(original, read(output / 'network_master.tsv.gz')):
        assert all(before[k] == after[k] for k in source_fields)
        checked += 1
    assert checked == len(original) == sum(1 for _ in read(output / 'network_master.tsv.gz'))
    for p in provenance:
        assert digest(Path(p['path'])) == p['sha256'], p['path']
    cohort_summary = []
    for cohort in ('heldout', 'training'):
        ee = [x for x in events if x['crispr_cohort'] == cohort]
        tt = [x for x in ee if x['triple_supported']]
        cohort_summary.append(dict(cohort=cohort, observation_rows=len(ee), network_edges=len({x['ledger_edge_id'] for x in ee}),
                                   triple_rows=len(tt), triple_edges=len({x['ledger_edge_id'] for x in tt}),
                                   triple_TFs=len({x['tf'] for x in tt}), triple_genes=len({x['gene_id'] for x in tt}),
                                   strict_triple_edges=len({x['ledger_edge_id'] for x in tt if x['triple_strict_supported']}),
                                   strict_global_triple_edges=len({x['ledger_edge_id'] for x in tt if x['triple_strict_global_supported']}),
                                   selfKD_triple_edges=len({x['ledger_edge_id'] for x in tt if x['triple_selfKD_supported']})))
    write(output / 'cohort_summary.tsv', cohort_summary)
    by_tf = []
    for tf in sorted({x['tf'] for x in triples}):
        subset = [x for x in triples if x['tf'] == tf]
        by_tf.append(dict(tf=tf, triple_edges=len({x['ledger_edge_id'] for x in subset}),
                          heldout_edges=len({x['ledger_edge_id'] for x in subset if x['crispr_cohort'] == 'heldout'}),
                          strict_edges=len({x['ledger_edge_id'] for x in subset if x['triple_strict_supported']}),
                          genes=';'.join(sorted({x['gene'] for x in subset})),
                          self_KD_QC=panel[tf]['self_kd_qc']))
    write(output / 'TF_summary.tsv', by_tf, ['tf', 'triple_edges', 'heldout_edges', 'strict_edges', 'genes', 'self_KD_QC'])
    summary = dict(network_rows=len(master), original_columns_preserved=len(source_fields), original_rows_verified=checked,
                   tested_pairs=len(tested), existing_motif_edges=len(best_edge), observations=len(events),
                   regional_chip_edges=sum(x['regional_chip_fp_overlap'] is True for x in master),
                   selected_motif_chip_edges=sum(x['motif_center_chip_supported'] is True for x in master),
                   perturb_measured_edges=sum(x['perturb_measurement_status'] == 'measured' for x in master),
                   perturb_response_edges=sum(x['perturb_response_supported'] for x in master),
                   triple_edges=sum(x['triple_supported'] for x in master), cohorts=cohort_summary,
                   shortlist_rows=len(shortlist), source_files_unchanged=True,
                   comparison_scope='original_network_edges; no_benchmark_rescan_only_edge_promotion',
                   variant_or_trait_causal_validation=False, new_fine_mapping=0, new_AI_predictions=0, new_experiments=0)
    (output / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    (output / 'source_manifest.json').write_text(json.dumps(provenance, indent=2) + '\n')
    (output / 'VALIDATION.json').write_text(json.dumps(dict(original_values_preserved=True, original_rows_preserved=True,
        join_keys_unique=True, sources_unchanged=True, no_new_q_values=True), indent=2) + '\n')
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    main(args.project, args.output)
