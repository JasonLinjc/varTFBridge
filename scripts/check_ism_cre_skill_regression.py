"""Read-only data regression for the frozen three-case skill update.

This checks evidence invariants, not independent agent behavior or model accuracy.
The case-specific expectations belong here, not in reusable skill instructions.
"""
import argparse
import copy
import csv
import hashlib
import json
import math
from pathlib import Path


def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def number(value):
    return float(value) if value not in ('', 'NA', 'NaN', 'nan') else math.nan


def require(condition, message):
    if not condition:
        raise ValueError(message)


def competitors(rows):
    selected = [r for r in rows if r['rsid'] == 'rs144204502'
                and r['track_strand'] != '.']
    require({r['gene'] for r in selected} == {'TK1', 'AFMID'}, 'Lost competing gene')
    for gene in ('TK1', 'AFMID'):
        subset = [r for r in selected if r['gene'] == gene]
        require(len(subset) == 2, 'Missing stranded RNA track')
        require(all(number(r['effect_max']) < 0 and r['contexts_full'] == '3'
                    for r in subset), 'Unsupported stable decrease')


def alternative_promoter(rows):
    selected = [r for r in rows if r['rsid'] == 'rs187500777' and r['gene'] == 'HK1']
    alternative = [r for r in selected if 'ENST00000298649.8' in r['transcript_ids'].split(';')]
    mane = [r for r in selected if r['has_MANE'] == 'True']
    require(len(alternative) == 1 and len(mane) >= 1, 'Lost alternative or MANE TSS')
    alt = alternative[0]
    require(int(number(alt['tss0'])) == 69315784, 'Wrong alternative TSS coordinate')
    require(all(number(alt[c]) > 0 for c in ('tpm_rep1_partial_sum', 'tpm_rep2_partial_sum')),
            'No measured transcript expression support')
    require(number(alt['effect_max']) < min(number(r['effect_min']) for r in mane),
            'Alternative-versus-MANE contrast no longer holds')


def missing_coverage(rows):
    selected = [r for r in rows if r['gene'] == 'COL13A1']
    require(len(selected) == 3, 'Missing competitor rows')
    require(all(r['contexts_full'] == '0' and r['coverage_status'] == 'partial_or_outside'
                and all(math.isnan(number(r[c])) for c in ('effect', 'ref_sum', 'alt_sum'))
                for r in selected), 'Missing full-gene endpoint converted to a measured result')


def annotation_bridge(rows):
    selected = [r for r in rows if r['gene'] == 'HOMEZ'
                and r['n_TPM_bridged_without_previous_TSS'] != '0']
    require(len(selected) > 0, 'Lost stable-ID bridge with missing old TSS')
    require(any(number(r['tpm_rep1_partial_sum']) > 0 for r in selected),
            'Measured TPM was lost during annotation bridging')


def reciprocal_controls(receipt):
    require(receipt['status'] == 'complete' and receipt['completed_mutants'] == 786,
            'Incomplete predictions')
    swaps = [r for r in receipt['controls'] if 'focal_swap_max_logdiff' in r]
    require(len(swaps) == 6, 'Missing reciprocal allele controls')
    require(all(math.isfinite(r['focal_swap_max_logdiff']) and
                r['focal_swap_max_logdiff'] < 2e-5 for r in swaps), 'Reciprocal allele control failed')


def preserved(data):
    source, overlay = data
    lookup = {r['variant_key']: r for r in source}
    require(len(overlay) == 3, 'Unexpected overlay size')
    for row in overlay:
        original = lookup[row['variant_key']]
        require(all(row[k] == v for k, v in original.items()), 'Original evidence/QC changed')


def main(args):
    root = args.report_root
    review = root/'review_v2_20261106'
    paths = [review/'all_competing_gene_RNA.tsv', review/'all_CAGE_promoters.tsv',
             root/'COLLECTION_VALIDATION.json',
             root/'release_20261106/three_cases_preserved_evidence_overlay.tsv', args.source]
    hashes = {str(p.resolve()): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    rna = read_tsv(paths[0])
    cage = read_tsv(paths[1])
    receipt = json.loads(paths[2].read_text())
    source = read_tsv(args.source)
    overlay = read_tsv(paths[3])
    tests = [
        ('preserve_shared_promoter_competitors', competitors, rna,
         [r for r in rna if r['gene'] != 'AFMID']),
        ('preserve_expressed_alternative_TSS', alternative_promoter, cage,
         [r for r in cage if r['gene'] != 'HK1' or r['has_MANE'] == 'True']),
        ('retain_missing_gene_endpoint_as_NA', missing_coverage, rna,
         [dict(r, effect='0') if r['gene'] == 'COL13A1' else r for r in rna]),
        ('retain_quantified_stable_ID_bridge', annotation_bridge, cage,
         [dict(r, n_TPM_bridged_without_previous_TSS='0') if r['gene'] == 'HOMEZ' else r for r in cage]),
    ]
    broken_receipt = copy.deepcopy(receipt)
    next(r for r in broken_receipt['controls'] if 'focal_swap_max_logdiff' in r)['focal_swap_max_logdiff'] = 0.1
    tests.append(('reciprocal_allele_identity', reciprocal_controls, receipt, broken_receipt))
    broken_overlay = copy.deepcopy(overlay)
    require('selected_scientific_qc' in broken_overlay[0], 'Expected source QC field absent')
    broken_overlay[0]['selected_scientific_qc'] = 'cleared_by_AI'
    tests.append(('preserve_all_original_fields', preserved, (source, overlay), (source, broken_overlay)))
    checks = []
    for name, check, good, bad in tests:
        check(good)
        caught = False
        try:
            check(bad)
        except ValueError:
            caught = True
        require(caught, 'Negative control escaped: ' + name)
        checks.append(dict(name=name, original_data_passed=True, erroneous_copy_rejected=True))
    for path, before in hashes.items():
        require(hashlib.sha256(Path(path).read_bytes()).hexdigest() == before, 'Input changed')
    result = dict(status='passed', checks=checks, input_sha256=hashes,
                  source_columns=len(source[0]), preserved_cases=len(overlay),
                  model_rerun=False, hpc_jobs_submitted=False,
                  scope='Data regression with synthetic negative controls; not an independent agent forward test')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('x') as handle:
        json.dump(result, handle, indent=2)
        handle.write('\n')
    print(json.dumps(dict(status='passed', positive_checks=len(checks), rejected_negative_controls=len(checks))))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--report-root', required=True, type=Path)
    parser.add_argument('--source', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    main(parser.parse_args())
