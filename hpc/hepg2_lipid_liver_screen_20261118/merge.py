"""Merge disjoint regional screening shards and verify historical hits."""
import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path


def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))


def write(path,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    assert fields
    with path.open('x') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)


def main(root):
    out=root/'snapshot'
    out.mkdir()
    merged={}
    for name in ('fit_qc.tsv','footprint_hits.tsv','direct_hepg2_links.tsv'):
        rows=[r for i in range(4) for r in read(root/f'shard_{i}'/name)]
        write(out/name,rows)
        merged[name]=rows
    q=merged['fit_qc.tsv']
    assert len(q)==len({(r['panel'],r['trait'],r['locus_id']) for r in q})
    hits=merged['footprint_hits.tsv']
    prior=root.parent/'foodie82_hepg2_lipid_triangulation_20261113/snapshot/footprint_hits.tsv'
    before=read(prior)
    by_key={(r['panel'],r['trait'],r['locus_id'],r['variant_key']):r for r in hits}
    assert len(by_key)==len(hits)
    for row in before:
        new=by_key[(row['panel'],row['trait'],row['locus_id'],row['variant_key'])]
        for key,val in row.items():
            assert new[key]==val,(row['rsid'],key,val,new[key])
    receipt=dict(regions=len(q),regional_validation=dict(Counter(r['state'] for r in q)),
                 footprint_hit_rows=len(hits),unique_variants=len({r['variant_key'] for r in hits}),
                 hits_by_trait=dict(Counter(r['trait'] for r in hits)),
                 prior_hit_rows_preserved=len(before),prior_sha256=hashlib.sha256(prior.read_bytes()).hexdigest(),
                 genetic_qc_scope='method-specific convergence/cap, exact SNP/PIP validation, reference/AF/MAC screen; full regional GWAS-LD mismatch and repeated-search stability remain unassessed')
    (root/'merge_summary.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2),flush=True)


if __name__=='__main__':main(Path(sys.argv[1]))
