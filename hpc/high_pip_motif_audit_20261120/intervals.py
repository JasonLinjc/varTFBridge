"""Extract SNP-level intervals from the original local calls and frozen ENCODE peaks."""
from collections import defaultdict
import csv
import subprocess
import tempfile
from pathlib import Path

repo = Path(__file__).resolve().parents[2]
out = repo / 'reports/high_pip_motif_audit_20261120'
source = repo / 'reports/foodie984_opentargets_20261120/trait_variant_summary.tsv'
variants = {}
for row in csv.DictReader(source.open(), delimiter='\t'):
    if max(float(s.split('/')[-1]) for s in row['panel_locus_PIP'].split(' | ')) >= .5:
        variants[row['id']] = set(row['cells'].split(';'))
footprints = set()
chip = set()
with tempfile.TemporaryDirectory() as tmp:
    bed = Path(tmp) / 'variants.bed'
    with bed.open('w') as f:
        for v in sorted(variants):
            chrom, pos, ref, alt = v.split('_')
            print('chr'+chrom, int(pos)-1, pos, v, sep='\t', file=f)
    paths = sorted((repo/'data/FOODIE_latest_260818/PanCell21_NDR_FP/footprints').glob('*_NDR_Called_Footprints.bed'))
    assert len(paths)==21
    for path in paths:
        cell = path.name.split('_NDR')[0]
        pairs = subprocess.check_output(['bedtools','intersect','-a',str(path),'-b',str(bed),'-wa','-wb'],text=True)
        for line in pairs.splitlines():
            a = line.split('\t')
            footprints.add((a[-1],cell,a[0],int(a[1]),int(a[2])))
    for path in sorted((repo/'data/TF_ChIP').glob('ENCODE_*_current_20260907_GRCh38/*.peaks.bed.gz')):
        cell=path.name.split('.')[0]
        pairs=subprocess.check_output(['bedtools','intersect','-a',str(path),'-b',str(bed),'-wa','-wb'],text=True)
        for line in pairs.splitlines():
            a=line.split('\t')
            if cell in variants[a[-1]]:
                chip.add((a[-1],cell,a[3],a[4],a[5],a[0],int(a[1]),int(a[2]),a[6]))
obs=defaultdict(set)
for v,c,*_ in footprints:obs[v].add(c)
assert obs==variants, [(k,obs[k],variants[k]) for k in variants if obs[k]!=variants[k]][:10]
for nm,cols,vals in [('raw_sites','id cell chrom start0 end0',footprints),('chip_peaks','id cell TF experiment file chrom start0 end0 peak_type',chip)]:
    with (out/(nm+'.tsv')).open('x') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(cols.split())
        writer.writerows(sorted(vals))
print(len(variants),len(footprints),len(chip))
