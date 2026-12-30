"""Compare published ZNF800 knockdown ATAC/RNA effects at frozen candidates."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


TARGETS = [('rs34651','chr5',72848178,72847853,72849481),
           ('rs144204502','chr17',78187152,78186914,78187566)]


def write(path, rows):
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w') as f:
        w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader();w.writerows(rows)


def main(root):
    p = root/'raw/ATACseq_ZNF800.tsv'
    m = json.loads((root/'raw/zenodo.txt').read_text())
    record = next(x for x in m['files'] if x['key']==p.name)
    assert 'md5:'+hashlib.md5(p.read_bytes()).hexdigest() == record['checksum']
    selected, n, significant, up, adjusted = [], 0, 0, 0, 0
    with p.open() as f:
        reader=csv.reader(f,delimiter='\t');header=next(reader)
        for values in reader:
            # Publisher table has a row index not named in its header.
            if len(values)==len(header)+1:
                idx=int(values.pop(0));assert idx==n
            else:
                assert len(values)==len(header);idx=n
            row=dict(zip(header,values));n+=1
            if '' in row:
                assert int(row.pop('')) == idx
            padj=row['padj']
            if padj not in ['NA','nan',''] and math.isfinite(float(padj)):
                adjusted+=1
            if padj not in ['NA','nan',''] and float(padj)<.1:
                significant+=1;up+=float(row['log2FoldChange'])>0
            start,end=int(row['start']),int(row['end'])
            for rs,chrom,pos,a,b in TARGETS:
                if row['#chr']!=chrom or end<=a-10000 or start>=b+10000:
                    continue
                selected.append(dict(rsid=rs,source_row=idx,**row,
                                     overlaps_SNP=start<=pos-1<end,
                                     overlaps_CRE=start<b and a<end,
                                     scope='candidate_CRE_plus_10kb',
                                     endpoint='ZNF800_KD_vs_WT_ATAC',
                                     genome='hg38_paper_method_context'))
    write(root/'reports/ZNF800_local_ATAC.tsv',selected)
    summary=dict(source=p.name,md5=record['checksum'],deposited_peak_rows=n,
                 finite_adjusted_p_peaks=adjusted,
                 FDR01_peaks=significant,increased_among_FDR01=up,
                 paper_reported_differential=1417,paper_reported_increased=1399,
                 paper_counts_reproduced=(significant==1417 and up==1399),
                 candidate_overlap_rows=[r for r in selected if r['overlaps_SNP'] or r['overlaps_CRE']],
                 interpretation='Perturbing the protein measures total local accessibility response, not direct occupancy or allele-specific effects.')
    assert summary['paper_counts_reproduced'],summary
    (root/'reports/ZNF800_ATAC_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(__doc__)
    parser.add_argument('--root',type=Path,required=True)
    main(parser.parse_args().root)
