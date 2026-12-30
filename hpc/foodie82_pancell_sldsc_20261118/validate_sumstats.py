"""Audit munged genome-wide inputs before any S-LDSC regression starts."""
import csv
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path


def main(root):
    rows=[]
    with (root/'prep_tasks.tsv').open() as f:tasks=list(csv.DictReader(f,delimiter='\t'))
    assert len(tasks)==25
    for task in tasks:
        path=Path(task['output_file'])
        count=0;seen=set();nmin=math.inf;nmax=0;ss=0
        with gzip.open(path,'rt') as f:
            reader=csv.DictReader(f,delimiter='\t')
            assert reader.fieldnames==['SNP','A1','A2','Z','N']
            for r in reader:
                z,n=float(r['Z']),float(r['N'])
                assert math.isfinite(z) and math.isfinite(n) and n>0
                assert r['SNP'] not in seen
                assert r['A1'] in 'ACGT' and r['A2'] in 'ACGT' and len(r['A1'])==len(r['A2'])==1 and r['A1']!=r['A2']
                seen.add(r['SNP']);count+=1;ss+=z*z;nmin=min(nmin,n);nmax=max(nmax,n)
        assert count>100000,(task['trait'],count)
        rows.append(dict(trait=task['trait'],sumstats=str(path),rows=count,N_min=nmin,N_max=nmax,
                         mean_chi2=ss/count,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        print(json.dumps(rows[-1]),flush=True)
    with (root/'sumstats_qc.tsv').open('x') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)


if __name__=='__main__':main(Path(sys.argv[1]))
