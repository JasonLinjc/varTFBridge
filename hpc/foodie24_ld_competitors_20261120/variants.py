import csv,json
from pathlib import Path
from extract import read,write
D=Path(__file__).resolve().parent
def collect():
    pool={}
    for i in range(48):
        assert (D/f'qc_{i}.json').exists()
        for r in read(D/f'members_{i}.tsv'):
            key=(r['key'],r['cell'])
            if key not in pool:
                pool[key]={k:r[k] for k in ('key','rsid','pos','chrom','ref','alt','cell','seq_QC')}
    write(D/'variant_cells.tsv',[pool[k] for k in sorted(pool)])
    print(len(pool),len({k[0] for k in pool}),sum(r['seq_QC']!='True' for r in pool.values()))
if __name__=='__main__':collect()
