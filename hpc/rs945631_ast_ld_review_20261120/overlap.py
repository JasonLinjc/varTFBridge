"""Single-base intersections with the unextended HepG2 calls and released ChIP peak files."""
import csv
import subprocess
import tempfile
from pathlib import Path
repo=Path(__file__).resolve().parents[2]
d=repo/'reports/rs945631_ast_ld_review_20261120'
def dump(name,cols,rows):
    with (d/name).open('x') as out:
        w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow(cols.split());w.writerows(rows)
with tempfile.TemporaryDirectory() as td:
    points=Path(td)/'variants.bed'
    with points.open('w') as f:
        for r in csv.DictReader((d/'genetics.tsv').open(),delimiter='\t'):
            print(r['chrom'],int(r['pos'])-1,r['pos'],r['rsid'],sep='\t',file=f)
    fp=repo/'data/FOODIE_latest_260818/PanCell21_NDR_FP/footprints/HepG2_NDR_Called_Footprints.bed'
    chip=next((repo/'data/TF_ChIP/ENCODE_HepG2_TF_ChIP_current_20260907_GRCh38').glob('*.peaks.bed.gz'))
    for path,name,cols,indices in [(fp,'footprints.tsv','rsid chrom start0 end0',[0,1,2]),(chip,'peaks.tsv','rsid chrom start0 end0 target experiment file peak_type',list(range(7)))]:
        output=subprocess.check_output(['bedtools','intersect','-a',str(path),'-b',str(points),'-wa','-wb'],text=True)
        rows=set()
        for line in output.splitlines():
            a=line.split('\t');rows.add(tuple([a[-1]]+[a[i] for i in indices]))
        dump(name,cols,sorted(rows))
