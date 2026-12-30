"""Freeze public ENCODE experiment metadata used to select same-cell GRCh38 peaks."""
import csv
import subprocess
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
from urllib.parse import urlencode

cells = ['K562', 'GM12878', 'HepG2']
assays = ['DNase-seq', 'ATAC-seq', 'Histone ChIP-seq']
marks = ['H3K27ac', 'H3K4me1', 'H3K4me3', 'H3K27me3', 'H3K36me3', 'H3K9me3']


def fetch(pair):
    cell, assay = pair
    params = [('type','Experiment'),('biosample_ontology.term_name',cell),('assay_title',assay),
              ('files.assembly','GRCh38'),('files.file_format','bed')]
    if assay == 'Histone ChIP-seq':
        params.extend(('target.label', mark) for mark in marks)
    url = 'https://www.encodeproject.org/metadata/?' + urlencode(params)
    path = Path('metadata') / (cell + '.' + assay.replace(' ','_') + '.tsv')
    if not path.exists():
        subprocess.run(['curl','--fail','-sSL','--retry','2','--max-time','95',url,'-o',str(path)+'.part'],check=True)
        with open(str(path)+'.part') as f:
            assert 'File accession' in next(f)
        Path(str(path)+'.part').rename(path)
    return [cell,assay,url]


if __name__ == '__main__':
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(fetch, product(cells,assays)))
    with open('metadata_queries.tsv','w') as f:
        w = csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['cell','assay','query_url'])
        w.writerows(rows)
