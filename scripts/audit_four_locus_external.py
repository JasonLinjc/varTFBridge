#!/usr/bin/env python3
"""Bounded four-locus peak audit and public-source evidence retrieval."""
import csv
import gzip
import hashlib
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'reports/four_locus_binding_targets_20261021'
SKILL = Path('/__vartfbridge__/query_helpers')
CHIP = ROOT / 'data/TF_ChIP/K562_narrowPeak'
TARGETS = {
 'rs144204502': ('17', 78187152, 'C', 'T', ['E2F1','E2F3','E2F4','E2F6','E2F7','E2F8','TFDP1','NFIX','ZIC2']),
 'rs4332427': ('10', 24569461, 'A', 'G', ['GATA1','GATA2','TRPS1','ZNF257']),
 'rs57565032': ('12', 131949846, 'G', 'T', ['ZBTB35','ZNF142','EGR1','CTCFL','GMEB1','ZNF800']),
 'rs34651': ('5', 72848178, 'C', 'T', ['ZNF800']),
}


def write_table(path, rows):
    if not rows:
        return
    with path.open('x') as handle:
        w = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader()
        w.writerows(rows)


def query(job):
    name, script, payload = job
    p = subprocess.run([sys.executable, str(script)], input=json.dumps(payload),
                       text=True, capture_output=True, timeout=95)
    try:
        result = json.loads(p.stdout)
    except ValueError:
        result = dict(ok=False, error=dict(code='invalid_response'), exit_code=p.returncode)
    with (OUT / 'public_queries' / (name + '.json')).open('x') as handle:
        json.dump(result, handle, indent=2)
    print(name, result.get('ok'), flush=True)
    return dict(query=name, ok=result.get('ok', False), exit_code=p.returncode)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'public_queries').mkdir(exist_ok=False)
    metadata = list(csv.DictReader((CHIP / 'K562_ChIP_narrowPeak_metadata.tsv').open(), delimiter='\t'))
    tfs = set(tf for row in TARGETS.values() for tf in row[4])
    chosen = [r for r in metadata if r['tf_name'] in tfs]
    peaks, availability = [], []
    for rs, (chrom, pos, ref, alt, tf_list) in TARGETS.items():
        for tf in tf_list:
            records = [r for r in chosen if r['tf_name'] == tf]
            availability.append(dict(rsid=rs, tf=tf, selected_local_files=len(records),
                                     interpretation='availability_not_binding'))
            for r in records:
                p = CHIP / r['award_rfa'] / f"{tf}_{r['experiment_accession']}_{r['file_accession']}.bed.gz"
                if not p.exists():
                    continue
                assert hashlib.md5(p.read_bytes()).hexdigest() == r['md5sum']
                overlaps, nearest = [], None
                with gzip.open(p, 'rt') as handle:
                    for line in handle:
                        x = line.rstrip().split('\t')
                        if len(x) < 3 or x[0] != 'chr' + chrom:
                            continue
                        start, end = int(x[1]), int(x[2])
                        distance = max(start - (pos - 1), pos - end, 0)
                        summit = start + int(x[9]) if len(x) > 9 and int(x[9]) >= 0 else None
                        record = dict(rsid=rs, tf=tf, experiment=r['experiment_accession'],
                            file=r['file_accession'], output_type=r['output_type'],
                            peak_start0=start, peak_end0=end, distance_bp=distance,
                            variant_full_ref_overlap=start <= pos - 1 and pos - 1 + len(ref) <= end,
                            summit0=summit, variant_minus_summit=pos - 1 - summit if summit else None,
                            signal=x[6] if len(x) > 6 else '', md5_verified=True,
                            url='https://www.encodeproject.org/experiments/' + r['experiment_accession'] + '/')
                        if nearest is None or distance < nearest['distance_bp']:
                            nearest = record
                        if record['variant_full_ref_overlap']:
                            overlaps.append(record)
                peaks.extend(overlaps or ([nearest] if nearest else []))
    write_table(OUT / 'selected_peak_overlap.tsv', peaks)
    write_table(OUT / 'TF_file_availability.tsv', availability)
    jobs = []
    for r in chosen:
        jobs.append((r['file_accession'], SKILL/'encode-skill/scripts/rest_request.py',
            dict(base_url='https://www.encodeproject.org', path='files/'+r['file_accession']+'/',
                 params=dict(frame='object', format='json'), headers={'Accept':'application/json'}, max_depth=5)))
    for tf in ['ZNF800','ZNF142','ZBTB35']:
        jobs.append(('search_'+tf, SKILL/'encode-skill/scripts/rest_request.py',
            dict(base_url='https://www.encodeproject.org', path='search/',
                 params={'type':'Experiment','assay_title':'TF ChIP-seq','biosample_ontology.term_name':'K562',
                         'target.label':tf,'limit':10,'format':'json'},
                 headers={'Accept':'application/json'},record_path='@graph',max_items=10)))
    for rs, (chrom,pos,ref,alt,_) in TARGETS.items():
        jobs.append((rs+'_GTEx', SKILL/'gtex-eqtl-skill/scripts/gtex_eqtl.py',
                     dict(grch38=f'{chrom}-{pos}-{ref}-{alt}')))
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(query, jobs))
    write_table(OUT/'public_query_status.tsv', results)


if __name__ == '__main__':
    main()
