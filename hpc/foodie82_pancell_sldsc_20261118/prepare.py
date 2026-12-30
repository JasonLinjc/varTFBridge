"""Freeze 82 primary GWAS sources and reuse validated FOODIE260818 S-LDSC."""
import csv
import hashlib
import importlib.util
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path('/__vartfbridge__/work/varTFBridge')
OLD = ROOT / 'foodie_pancell21_sldsc_293_recovery_20261113_v3'
spec = importlib.util.spec_from_file_location('legacy_prepare', OLD / 'prepare.py')
legacy = importlib.util.module_from_spec(spec)
spec.loader.exec_module(legacy)
for key in ('BED', 'BLOOD', 'REFERENCE', 'RUNS', 'METRICS', 'load', 'nonempty', 'log_for', 'validated_result', 'write'):
    globals()[key] = getattr(legacy, key)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(work):
    old_tasks = load(OLD / 'tasks_all.tsv')
    old_results = load(OLD / 'collection/sldsc_results.tsv')
    assert len(old_tasks) == len(old_results) == 2394
    by_key = {(r['panel'], r['trait'], r['cell'], r['annotation']): r for r in old_results}
    assert len(by_key) == 2394
    annotations = [r for r in load(BED) if r['annotation'] in ('FPraw', 'NDRraw')]
    assert len(annotations) == 42 and len({r['cell'] for r in annotations}) == 21
    for r in annotations:
        assert sha(BED.parent / (r['stem'] + '.bed3')) == r['sha256']
        for chrom in range(1, 23):
            prefix = RUNS / 'split_annot' / r['stem'] / (r['stem'] + f'.{chrom}.')
            for suffix in ('l2.ldscore.gz', 'l2.M', 'l2.M_5_50', 'annot'):
                assert nonempty(Path(str(prefix) + suffix))
    tasks = []
    for r in old_tasks:
        previous = by_key[(r['panel'], r['trait'], r['cell'], r['annotation'])]
        path = Path(previous['result_path'])
        assert validated_result(path, r), path
        tasks.append(dict(r, task_id=len(tasks), prior_result=str(path),
                          previous_q=previous['Enrichment_q_within_panel'],
                          previous_qc_flags=previous['qc_flags']))
    existing_traits = {r['trait'] for r in tasks}
    assert len(existing_traits) == 57
    raw_manifest = ROOT / 'regenie_other28_susie_finemap_hg38_20261111/workflow/traits_other28.tsv'
    other = load(raw_manifest)
    excluded = [dict(r, action='reuse_biochemical28_primary_GWAS_for_same_phenotype')
                for r in other if r['trait'] in existing_traits]
    assert {r['trait'] for r in excluded} == {'high_density_lipoprotein', 'low_density_lipoprotein', 'triglycerides'}
    selected = [r for r in other if r['trait'] not in existing_traits]
    assert len(selected) == 25
    prep = []
    for r in selected:
        source = Path(r['source_file'])
        assert nonempty(source)
        with source.open() as f:
            assert next(f).rstrip() == 'trait\tID\tCHROM\tGENPOS\tALLELE0\tALLELE1\tA1FREQ\tINFO\tN\tBETA\tSE\tCHISQ\tLOG10P\tp_regenie\tMAC\tmask'
        prep.append(dict(task_id=len(prep), trait=r['trait'], source_file=str(source),
                         output_file=str(work / 'sumstats' / (r['trait'] + '.sumstats.gz'))))
        for a in annotations:
            filename = r['trait'] + '_baseline_plus_' + a['stem'] + '_ldsc.results'
            tasks.append(dict(task_id=len(tasks), panel='other25_regenie',cell=a['cell'],cell_slug=a['cell_slug'],
                              annotation=a['annotation'],stem=a['stem'],trait=r['trait'],
                              sumstats=prep[-1]['output_file'],expected_result=str(work/'results/other25_regenie'/filename),
                              prior_result='',legacy_incompatible_count=0,previous_q='',previous_qc_flags=''))
    assert len(tasks) == 3444 and len({r['trait'] for r in tasks}) == 82
    missing = [r for r in tasks if not r['prior_result']]
    assert len(missing) == 1050
    write(work / 'tasks_all.tsv', tasks)
    write(work / 'tasks_missing.tsv', missing)
    write(work / 'prep_tasks.tsv', prep)
    write(work / 'duplicate_phenotype_sources.tsv', excluded)
    write(work / 'annotations.tsv', annotations)
    trait_rows = []
    for panel, trait in sorted({(r['panel'],r['trait']) for r in tasks}):
        group = [r for r in tasks if (r['panel'],r['trait'])==(panel,trait)]
        trait_rows.append(dict(panel=panel,trait=trait,sumstats=group[0]['sumstats'],
                               expected=len(group),reuse=sum(bool(r['prior_result']) for r in group)))
    write(work / 'traits.tsv', trait_rows)
    preservation = [dict(path=str(p),sha256=sha(p)) for p in (OLD/'tasks_all.tsv',OLD/'collection/sldsc_results.tsv',OLD/'collection/collection.json',BED,raw_manifest)]
    write(work / 'preservation.tsv', preservation)
    receipt = dict(phenotypes=82,cells=21,annotations=['FPraw','NDRraw'],expected=3444,
                   reused=2394,new_regressions=1050,new_sumstats=25,
                   primary_source_policy='29 EUR_CELL_2020 blood N408112 + 28 biochemical REGENIE + 25 nonduplicated other REGENIE; biochemical primary for HDL LDL TG; retain source alternatives separately',
                   MHC='excluded',annotation_version='FOODIE260818 raw unextended',
                   ld_reference='hg38 baselineLD v2.2 + 1000G EUR frequency + hg38 HM3 noMHC regression weights; separate provenance from regional UKB25K fine-mapping',
                   correction='retain historical within-panel q; add 3444-test global BH plus 42-test within-trait BH after complete collection',
                   by_panel=dict(Counter(r['panel'] for r in tasks)))
    (work/'inventory.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2),flush=True)


if __name__ == '__main__':
    main(Path(sys.argv[1]))
