"""Read original ENCODE narrowPeak summit offsets for the bounded primary-panel overlaps."""
import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path
base=Path(sys.argv[1]);chip=Path(__file__).resolve().parents[2]/'data/TF_ChIP'
wanted=defaultdict(set);found=defaultdict(set)
for branch in ['input','extra','held']:
    with (base/branch/'peak_pairs.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            wanted[r['file']].add((r['chrom'],r['start'],r['end']))
for coll in chip.glob('ENCODE_*_current_20260907_GRCh38'):
    for p in (coll/'selected_files').glob('*.bed.gz'):
        acc=p.name.split('.')[0]
        if acc not in wanted:continue
        keys=wanted[acc]
        with gzip.open(p,'rt') as f:
            for line in f:
                fields=line.rstrip().split('\t')
                key=tuple(fields[:3])
                if key in keys:
                    offset=int(fields[9]) if len(fields)>=10 else -1
                    found[acc,*key].add(int(fields[1])+offset if offset>=0 else -1)
with gzip.open(base/'summits.tsv.gz','wt') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['file','chrom','start0','end0','summit0','status'])
    for acc,keys in sorted(wanted.items()):
        for key in sorted(keys):
            v=found.get((acc,*key),set())
            w.writerow([acc,*key,next(iter(v)) if len(v)==1 and min(v)>=0 else '',
                        'verified' if len(v)==1 and min(v)>=0 else 'no_unique_summit' if v else 'no_raw_file_match'])
print(sum(map(len,wanted.values())),len(found))
