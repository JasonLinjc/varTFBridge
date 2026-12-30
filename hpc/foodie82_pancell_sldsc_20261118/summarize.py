"""Summarize the complete 82-trait panel; retain all historical evidence."""
import csv
import hashlib
import json
import math
import subprocess
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone, timedelta
from pathlib import Path


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write(path, rows):
    assert rows
    with path.open('x') as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def number(row, key):
    try:
        x = float(row[key])
        return x if math.isfinite(x) else None
    except (KeyError, ValueError, TypeError):
        return None


def clean(row):
    return not row['qc_flags']


def positive(row, q='enrichment_q_global_3444'):
    return clean(row) and number(row, q) is not None and number(row, q) <= .05 and number(row, 'Enrichment') > 1


def main(root):
    collection = root / 'collection'
    receipt = json.loads((collection / 'summary.json').read_text())
    assert receipt['validated'] == 3444 and receipt['missing'] == 0 and receipt['global_q_available']
    source = collection / 'sldsc_results.tsv'
    rows = read(source)
    assert len(rows) == 3444
    expected = {(t['panel'],t['trait'],t['cell'],t['annotation']) for t in read(root/'tasks_all.tsv')}
    observed = {(r['panel'],r['trait'],r['cell'],r['annotation']) for r in rows}
    assert len(expected) == len(observed) == len(rows) and expected == observed
    assert len({r['trait'] for r in rows}) == 82 and len({r['cell'] for r in rows}) == 21
    assert {r['annotation'] for r in rows} == {'FPraw','NDRraw'}
    for r in rows:
        assert number(r,'enrichment_q_global_3444') is not None
        assert number(r,'enrichment_q_within_trait_42') is not None
    oldroot = root.parent / 'foodie_pancell21_sldsc_293_recovery_20261113_v3'
    old = read(oldroot/'collection/sldsc_results.tsv')
    mapped = {(r['panel'],r['trait'],r['cell'],r['annotation']):r for r in rows}
    preserved_metrics = ['Enrichment','Enrichment_std_error','Enrichment_p','Coefficient',
                         'Coefficient_std_error','Coefficient_z-score','Prop._SNPs','Prop._h2',
                         'Prop._h2_std_error','total_h2','mean_chi2','intercept','qc_flags']
    for previous in old:
        new = mapped[(previous['panel'],previous['trait'],previous['cell'],previous['annotation'])]
        for field in preserved_metrics:
            if field == 'qc_flags':
                assert new[field] == previous[field]
            else:
                a,b = number(new,field),number(previous,field)
                assert a == b or (a is not None and b is not None and math.isclose(a,b,rel_tol=1e-12,abs_tol=1e-15)), field
        assert math.isclose(float(new['previous_q']),float(previous['Enrichment_q_within_panel']),rel_tol=1e-12,abs_tol=1e-15)
    for record in read(root/'preservation.tsv'):
        assert hashlib.sha256(Path(record['path']).read_bytes()).hexdigest()==record['sha256']
    out = root/'summary_v1'
    out.mkdir()
    rscript = root.parent.parent/'software/susieR_0.14.2/bin/Rscript'
    subprocess.run([str(rscript),str(root/'validate_fdr.R'),str(source),str(out/'fdr_independent_validation.tsv')],check=True)
    grouped = defaultdict(dict)
    for r in rows:
        grouped[(r['panel'],r['trait'],r['cell'])][r['annotation']] = r
    pairs = []
    for (panel,trait,cell), pair in sorted(grouped.items()):
        assert set(pair) == {'FPraw','NDRraw'}
        row = dict(panel=panel,trait=trait,cell=cell)
        for annotation, r in pair.items():
            for field in ['Enrichment','Enrichment_std_error','Enrichment_p','enrichment_q_global_3444',
                          'enrichment_q_within_trait_42','previous_q','Prop._h2','Prop._SNPs',
                          'Coefficient','Coefficient_z-score','qc_flags','result_path']:
                row[f'{annotation}_{field}'] = r[field]
        pairs.append(row)
    assert len(pairs)==1722
    write(out/'footprint_vs_ndr.tsv',pairs)
    trait_summary = []
    for panel,trait in sorted({(r['panel'],r['trait']) for r in rows}):
        sub = [r for r in rows if r['panel']==panel and r['trait']==trait]
        item = dict(panel=panel,trait=trait,expected_regressions=42,observed_regressions=len(sub),
                    qc_flagged=sum(not clean(r) for r in sub),
                    previous_q_preserved=panel in {'blood29','biochemical28'})
        for annotation in ['FPraw','NDRraw']:
            choices = [r for r in sub if r['annotation']==annotation and clean(r)]
            top = min(choices,key=lambda r:number(r,'Enrichment_p') if number(r,'Enrichment_p') is not None else 2) if choices else None
            item[f'{annotation}_global_significant_positive_cells'] = sum(positive(r) for r in choices)
            item[f'{annotation}_within_trait_significant_positive_cells'] = sum(positive(r,'enrichment_q_within_trait_42') for r in choices)
            item[f'{annotation}_top_cell_by_p_descriptive'] = top['cell'] if top else None
            for key in ['Enrichment','Enrichment_std_error','Enrichment_p','enrichment_q_global_3444','enrichment_q_within_trait_42']:
                item[f'{annotation}_top_{key}'] = top[key] if top else None
        trait_summary.append(item)
    write(out/'trait_summary.tsv',trait_summary)
    cell_summary=[]
    for cell,annotation in sorted({(r['cell'],r['annotation']) for r in rows}):
        sub = [r for r in rows if r['cell']==cell and r['annotation']==annotation]
        cell_summary.append(dict(cell=cell,annotation=annotation,expected=82,observed=len(sub),
                                 qc_flagged=sum(not clean(r) for r in sub),
                                 global_significant_positive_traits=sum(positive(r) for r in sub),
                                 positive_traits=';'.join(r['trait'] for r in sub if positive(r))))
    write(out/'cell_summary.tsv',cell_summary)
    significant = [dict(r,association_direction=('not_interpretable' if number(r,'Enrichment') is None else 'enriched' if number(r,'Enrichment')>1 else 'depleted'),
                        interpretation_eligible=clean(r))
                   for r in rows if number(r,'enrichment_q_global_3444') <= .05]
    if significant:write(out/'global_significant_all_directions.tsv',significant)
    for annotation in ['FPraw','NDRraw']:
        sub=[r for r in rows if r['annotation']==annotation]
        cells = ['K562','GM12878','HepG2']+sorted({r['cell'] for r in rows}-{'K562','GM12878','HepG2'})
        for field in ['Enrichment','Enrichment_std_error','enrichment_q_global_3444','enrichment_q_within_trait_42','qc_flags']:
            pivot=[]
            for t in trait_summary:
                row=dict(panel=t['panel'],trait=t['trait'])
                for cell in cells:row[cell]=mapped[(t['panel'],t['trait'],cell,annotation)][field]
                pivot.append(row)
            write(out/f'{annotation}_{field}_82x21.tsv',pivot)
    summary = dict(observed_at=datetime.now(timezone(timedelta(hours=8))).isoformat(),expected=3444,
                   observed=len(rows),traits=82,cells=21,paired_results=len(pairs),
                   annotation_counts=dict(Counter(r['annotation'] for r in rows)),
                   panel_counts=dict(Counter(r['panel'] for r in rows)),
                   QC_flags=dict(Counter(x for r in rows for x in r['qc_flags'].split(';') if x)),
                   QC_unflagged=sum(clean(r) for r in rows),
                   global_significant_counts=dict(Counter(r['annotation']+'|'+r['association_direction']+'|QC_'+str(r['interpretation_eligible']) for r in significant)),
                   globally_positive_traits_by_annotation={a:len({r['trait'] for r in rows if r['annotation']==a and positive(r)}) for a in ['FPraw','NDRraw']},
                   global_BH_tests=3444,within_trait_BH_tests=42,old_rows_preserved=len(old),
                   source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                   primary_inference='global BH over all 3444 tests; QC flags retained; enriched/depleted estimates distinguished',
                   limitation='FPraw and NDRraw fitted separately with baselineLD. Cell rankings and point-estimate differences do not test between-cell specificity or footprint superiority.')
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (out/'README.md').write_text('# Complete 82-trait FOODIE S-LDSC summary\n\n'
        'All 3444 regressions were checked against the frozen task manifest. Global BH and within-trait BH were independently checked with R p.adjust. Historical metrics, QC and panel q values were preserved.\n\n'
        'trait_summary.tsv gives descriptive cell rankings, not formal cell-specificity tests. footprint_vs_ndr.tsv contains 1722 matched pairs. Original full estimates, provenance and historical QC remain in ../collection/sldsc_results.tsv.\n\n'
        'The primary testing universe is 3444 annotation-trait tests. Within-trait results use 42 tests and are secondary. Enriched and depleted estimates remain separate; only unflagged positive enrichments are counted as supported in summaries. Missing and unstable estimates are not replaced with zero.\n')
    print(json.dumps(summary,indent=2),flush=True)


if __name__=='__main__':main(Path(sys.argv[1]))
