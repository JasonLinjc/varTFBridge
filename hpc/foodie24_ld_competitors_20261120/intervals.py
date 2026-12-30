"""Read the same three unextended calls and the frozen unmodified-cell ChIP references."""
import csv,subprocess,tempfile
from pathlib import Path
root=Path(__file__).resolve().parents[2]
out=root/'reports/foodie24_ld_competitors_20261120'
sites=list(csv.DictReader((out/'variant_cells.tsv').open(),delimiter='\t'))
with tempfile.TemporaryDirectory() as tmp,(out/'footprints.tsv').open('x') as fp,(out/'peaks.tsv').open('x') as peaks:
    wf=csv.writer(fp,delimiter='\t',lineterminator='\n');wp=csv.writer(peaks,delimiter='\t',lineterminator='\n')
    wf.writerow('key cell chrom start0 end0'.split());wp.writerow('key cell chrom start0 end0 TF experiment file type'.split())
    for cell in sorted({r['cell'] for r in sites}):
        bed=Path(tmp)/'query.bed'
        with bed.open('w') as f:
            for r in sites:
                if r['cell']==cell:
                    print(r['chrom'],int(r['pos'])-1,r['pos'],r['key'],sep='\t',file=f)
        raw=root/f'data/FOODIE_latest_260818/PanCell21_NDR_FP/footprints/{cell}_NDR_Called_Footprints.bed'
        chip=next((root/f'data/TF_ChIP/ENCODE_{cell}_TF_ChIP_current_20260907_GRCh38').glob('*.peaks.bed.gz'))
        for path,writer,n in [(raw,wf,3),(chip,wp,7)]:
            result=subprocess.check_output(['bedtools','intersect','-a',str(path),'-b',str(bed),'-wa','-wb'],text=True)
            writer.writerows(sorted({tuple([a[-1],cell]+a[:n]) for a in (l.split('\t') for l in result.splitlines())}))
