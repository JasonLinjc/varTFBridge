"""Select independently of overlap; fetch and validate named public peak files."""
import csv
import hashlib
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from metadata import marks

groups = defaultdict(list)
for path in sorted(Path('metadata').glob('*.tsv')):
    cell = path.name.split('.')[0]
    with path.open() as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if (r['File Status'] != 'released' or r['File analysis status'] != 'released'
                    or r['File assembly'] != 'GRCh38' or r['Biosample term name'] != cell
                    or r['Biosample organism'] != 'Homo sapiens' or r['File format type'] != 'narrowPeak'
                    or r['Biosample treatments'] or any(v for k,v in r.items() if k.startswith('Biosample genetic modifications'))):
                continue
            a = r['Assay']
            label = r['Experiment target'].split('-')[0] if a=='Histone ChIP-seq' else a.split('-')[0]
            desired = {'Histone ChIP-seq':'replicated peaks','ATAC-seq':'IDR thresholded peaks','DNase-seq':'peaks'}
            if label not in ['DNase','ATAC',*marks] or r['Output type'] != desired.get(a):
                continue
            if a != 'DNase-seq' and ',' not in r['Biological replicate(s)']:
                continue
            groups[cell,label].append(r)

selected = []
for (cell,label), rows in sorted(groups.items()):
    eligible = [r for r in rows if not r['Audit ERROR']] or rows
    for r in eligible:
        selected.append(dict(cell=cell,track=label,accession=r['File accession'],experiment=r['Experiment accession'],
                             replicates=r['Biological replicate(s)'],output=r['Output type'],pipeline=r['File analysis title'],
                             audit_error=r['Audit ERROR'],audit_noncompliant=r['Audit NOT_COMPLIANT'],
                             audit_warning=r['Audit WARNING'],md5=r['md5sum'],url=r['File download URL']))
with open('track_manifest.tsv','w') as f:
    w=csv.DictWriter(f,selected[0],delimiter='\t',lineterminator='\n')
    w.writeheader()
    w.writerows(selected)

def download(r):
    p=Path('tracks')/(r['accession']+'.bed.gz')
    def valid(path):
        return path.exists() and hashlib.md5(path.read_bytes()).hexdigest()==r['md5']
    if valid(p):
        return
    tmp=p.with_suffix('.part')
    subprocess.run(['curl','-sSL','--fail','--max-time','120','--retry','3',r['url'],'-o',str(tmp)],check=True)
    assert valid(tmp), r['accession']
    tmp.rename(p)

with ThreadPoolExecutor(max_workers=5) as pool:
    list(pool.map(download,selected))
print('verified',len(selected),'files',len(groups),'groups')
