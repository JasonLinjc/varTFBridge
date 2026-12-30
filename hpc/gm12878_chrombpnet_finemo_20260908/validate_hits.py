#!/usr/bin/env python3
"""Validate deduplicated motif hits and record counts, widths and provenance."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-dir', type=Path, required=True)
    args = parser.parse_args()
    path = args.run_dir / 'hits.allpeaks/hits.bed'
    sizes_path = Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.chrom.sizes')
    sizes = {f[0]: int(f[1]) for f in (line.split() for line in sizes_path.read_text().splitlines())}
    chromosomes, motifs, widths, seen = Counter(), Counter(), Counter(), set()
    with path.open() as handle:
        for line in handle:
            f = line.split()
            assert len(f) == 6
            c, s, e = f[0], int(f[1]), int(f[2])
            assert c in sizes and 0 <= s < e <= sizes[c]
            identity = (c, s, e, f[3], f[5])
            assert identity not in seen, 'Duplicate motif-hit identity'
            seen.add(identity)
            chromosomes[c] += 1
            motifs[f[3]] += 1
            widths[e - s] += 1
    assert seen
    with (args.run_dir / 'hits.allpeaks/hits_unique.tsv').open() as handle:
        assert sum(1 for _ in handle) - 1 == len(seen)
    qc = dict(hit_count=len(seen), chromosome_counts=dict(chromosomes),
              motif_counts=dict(motifs), width_counts=dict(widths),
              sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
              source='GM12878 ATAC ChromBPNet profile contributions + Fi-NeMo',
              TF_identity_caveat='Motif-pattern labels are not unique experimental TF identities.')
    (args.run_dir / 'hit_qc.json').write_text(json.dumps(qc, indent=2) + '\n')
    print(json.dumps(qc, indent=2))


if __name__ == '__main__':
    main()
