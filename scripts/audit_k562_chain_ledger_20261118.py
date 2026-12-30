#!/usr/bin/env python3
"""Independently check geometry and source measurements in the K562 ledger."""
import argparse
import bisect
import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path


def records(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as f:
        yield from csv.DictReader(f, delimiter='\t')


def save(path, rows):
    assert rows and not path.exists()
    with path.open('x') as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rows)


def main(project, run):
    out = run / 'audit'
    out.mkdir()
    rows = list(records(run / 'results/crispr_edge_observations.tsv.gz'))
    needed_pairs = {(r['tf'], r['gene_id']) for r in rows}
    effects = { (r['tf'],r['target']):r for r in records(project / 'k562_eregulon_perturbseq_20261111/results/measured_TF_gene.tsv.gz')
                if (r['tf'],r['target']) in needed_pairs }
    tests = {(r['cohort'],r['test_id']):r for r in records(project / 'k562_cre_gene_crispr_benchmark_20261111/full/results/tested_pairs_any_overlap.tsv.gz')}
    panel = {r['tf']:r for r in records(project / 'k562_eregulon_perturbseq_20261111/summary/panel_qc.tsv')}
    cres = {(r['chrom'],r['start'],r['end']):r['cre_id'] for r in records(project / 'k562_eregulon_perturbseq_20261111/scan/regions.tsv')}
    wanted, centers = {}, defaultdict(set)
    for r in rows:
        tr = tests[r['crispr_cohort'],r['crispr_test_id']]
        assert r['gene_id'] == tr['gene'] and r['chrom'] == tr['chrom']
        assert r['crispr_Regulated_original'] == tr['Regulated']
        assert r['crispr_p_adjusted_original'] == tr['pValueAdjusted']
        assert r['crispr_effect_original'] == tr['EffectSize']
        pp = effects.get((r['tf'],r['gene_id']))
        if pp:
            for a,b in [('perturb_p','p'),('perturb_log2FC','log2FC'),('perturb_q_tf','q_tf'),('perturb_q_global','q_global')]:
                assert r[a] == pp[b], (r['tf'],r['gene'],a)
        else:
            assert r['perturb_measurement_status'] != 'measured'
        if r['motif_center0']:
            s,e,c = map(int,(r['motif_start0'],r['motif_end0'],r['motif_center0']))
            fs,fe,cs,ce,ts,te = map(int,(r['fp_start0'],r['fp_end0'],r['cre_start0'],r['cre_end0'],r['crispr_test_start0'],r['crispr_test_end0']))
            assert max(fs,cs,ts) <= c < min(fe,ce,te)
            assert cs <= s < e <= ce
            assert c == (s+e-1)//2
            full = max(fs,ts) <= s and e <= min(fe,te)
            assert full == (r['motif_full_span_inside_FP_and_test'] == 'True')
            cre = cres[r['chrom'],r['cre_start0'],r['cre_end0']]
            key = cre,r['motif_profile'],str(s-cs+1),str(e-cs),r['motif_strand']
            wanted[key] = r['motif_p_existing']
            centers[r['tf'],r['chrom']].add(c)
        triple = bool(r['expression_both']=='True' and tr['Regulated']=='True'
                      and r['chip_at_selected_motif']=='True' and pp and float(pp['q_tf'])<=.05)
        assert triple == (r['triple_supported']=='True')
    found = set()
    for shard in range(16):
        for h in records(project / f'k562_eregulon_perturbseq_20261111/scan/{shard:02d}.tsv'):
            if not h.get('sequence_name'):continue
            key=h['sequence_name'],h['motif_id'],h['start'],h['stop'],h['strand']
            if key in wanted:
                assert wanted[key] == h['p-value'];found.add(key)
    assert found == set(wanted)
    occupied=set()
    for tf in sorted({tf for tf,_ in centers}):
        pr=panel[tf]
        path=project/'k562_top1_tf_crispr_20261111/input/peaks'/(pr['file_accession']+'.bed.gz')
        assert hashlib.md5(path.read_bytes()).hexdigest()==pr['md5sum']
        by_chrom={c:sorted(v) for (t,c),v in centers.items() if t==tf}
        with gzip.open(path,'rt') as f:
            for line in f:
                a=line.split()
                if len(a)<3 or a[0] not in by_chrom:continue
                values=by_chrom[a[0]]
                lo=bisect.bisect_left(values,int(a[1]));hi=bisect.bisect_left(values,int(a[2]))
                occupied.update((tf,a[0],p) for p in values[lo:hi])
    for r in rows:
        if r['motif_center0']:
            truth=(r['tf'],r['chrom'],int(r['motif_center0'])) in occupied
            assert truth==(r['chip_at_selected_motif']=='True')
    funnel=[]
    for cohort in ('heldout','training'):
        all_rows=[r for r in rows if r['crispr_cohort']==cohort]
        stages=[('CRE_gene_tested',lambda r:True),
                ('CRISPR_positive',lambda r:r['crispr_Regulated_original']=='True'),
                ('expression_available',lambda r:r['expression_both']=='True'),
                ('motif_center_in_same_FP_CRE_test',lambda r:bool(r['motif_center0'])),
                ('cognate_ChIP_at_selected_motif',lambda r:r['chip_at_selected_motif']=='True'),
                ('Perturbseq_measured',lambda r:r['perturb_measurement_status']=='measured'),
                ('Perturbseq_q_tf_le_005',lambda r:bool(r['perturb_q_tf']) and float(r['perturb_q_tf'])<=.05)]
        subset=all_rows
        for name,fn in stages:
            subset=[r for r in subset if fn(r)]
            funnel.append(dict(cohort=cohort,stage=name,observation_rows=len(subset),
                               network_edges=len({r['ledger_edge_id'] for r in subset}),
                               tested_CRE_gene_pairs=len({r['crispr_test_id'] for r in subset}),
                               TFs=len({r['tf'] for r in subset})))
    save(out/'evidence_funnel.tsv',funnel)
    heldout=[r for r in rows if r['crispr_cohort']=='heldout' and r['crispr_Regulated_original']=='True'
             and r['expression_both']=='True' and r['chip_at_selected_motif']=='True']
    blockers=Counter('unmeasured_Perturbseq' if r['perturb_measurement_status']!='measured'
                     else 'measured_Perturbseq_not_significant' if float(r['perturb_q_tf'])>.05 else 'triple_supported' for r in heldout)
    audit=dict(source_measurements_reproduced=True,exact_site_geometry_verified=True,
               motif_positions_and_P_values_verified=len(found),ChIP_endpoint_independently_recomputed=True,
               observations_verified=len(rows),heldout_chip_CRISPR_positive_blockers=dict(blockers),
               new_P_values_or_Q_values=False)
    (out/'VALIDATION.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps(audit,indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--project',type=Path,required=True)
    p.add_argument('--run',type=Path,required=True)
    a=p.parse_args();main(a.project,a.run)
