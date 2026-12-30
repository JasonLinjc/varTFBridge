"""Score direct, unmodified human HT-SELEX profiles from the Lambert v1.01 archive."""
import argparse
import csv
import hashlib
import io
import json
import math
import zipfile
from pathlib import Path

DNA = 'ACGT'
TFS = {'TAF1','E2F1','E2F4','E2F6','E2F8','KLF9','KLF16'}
CASES = {'rs34651':'TAF1','rs4783187':'E2F','rs4783186':'KLF'}
CORE = {'E2F1':(85382224,85382236),'E2F4':(85382224,85382236),'E2F8':(85382224,85382234),'KLF16':(85382127,85382137)}


def write(path, rows):
    with path.open('x') as f:
        w = csv.DictWriter(f,rows[0],delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def scan(rs, source, pwm, t, seq, core):
    w = len(pwm)
    lo,hi = map(int,t['footprint0'].split('-'))
    p = int(t['pos'])
    found = []
    for start in range(max(lo+1,p-w+1),min(p,hi-w+1)+1):
        end = start+w-1
        overlap = max(0,min(end,core[1])-max(start,core[0])+1)
        if overlap < .5*min(w,core[1]-core[0]+1):
            continue
        ref = seq[1000+start-p:1000+end-p+1]
        alt = ref[:p-start]+t['alt']+ref[p-start+1:]
        assert ref[p-start]==t['ref'] and len(ref)==w
        for strand in '+-':
            def bits(s):
                if strand=='-':
                    s=s.translate(str.maketrans('ACGT','TGCA'))[::-1]
                return sum(row[DNA.index(a)] for row,a in zip(pwm,s))
            a,b = bits(ref),bits(alt)
            found.append((max(a,b),start,strand,a,b))
    if not found:
        return dict(status='no_contained_alignment',start1='',end1='',strand='',delta='',relative_strength='',strong='')
    top,start,strand,a,b = max(found,key=lambda x:x[0])
    strength=top/sum(max(row) for row in pwm)
    return dict(status='scored',start1=start,end1=start+w-1,strand=strand,delta=b-a,relative_strength=strength,strong=strength>=.5)


def main():
    ap=argparse.ArgumentParser()
    for name in ['metadata','zip','old','out']:
        ap.add_argument('--'+name,type=Path,required=True)
    a=ap.parse_args()
    sites,seq={},{}
    for folder in [a.old,a.old/'proxy_check']:
        for r in csv.DictReader((folder/'sites.tsv').open(),delimiter='\t'):
            sites[r['rsid']]=r
        lines=(folder/'regions.fa').read_text().splitlines()
        seq.update({k[1:]:s for k,s in zip(lines[::2],lines[1::2])})
    rows,elig=[],[]
    with zipfile.ZipFile(a.zip) as z:
        for r in csv.DictReader(a.metadata.open(),delimiter='\t'):
            tf=r['HGNC symbol']
            if tf not in TFS or r['Motif evidence']!='Direct' or r['Motif type']!='HT-SELEX':
                continue
            key=r['CIS-BP ID']
            content=z.read('PWMs/'+key+'.txt')
            probs=[[float(q[b]) for b in DNA] for q in csv.DictReader(io.StringIO(content.decode()),delimiter='\t')]
            assert all(abs(sum(v)-1)<.001 for v in probs)
            independent=not (tf=='KLF16' and r['Motif source']=='Jolma2013')
            record=dict(TF=tf,source=r['Motif source'],matrix=key,label=r['Motif ID'],width=len(probs),independent=independent,sha256=hashlib.sha256(content).hexdigest())
            elig.append(record)
            if not independent:
                continue
            # Probability matrices have no site counts. Uniform 1% shrinkage bounds log odds at zero-frequency cells.
            pwm=[[math.log2(4*(.99*v+.01*.25)) for v in row] for row in probs]
            primary='rs4783187' if tf.startswith('E2F') else 'rs4783186'
            for rs in ['rs4783187','rs4783186']:
                core=CORE[tf] if rs==primary else ((85382127,85382137) if rs=='rs4783186' else (85382224,85382236))
                rows.append(dict(rsid=rs,primary=rs==primary,**record,**scan(rs,record,pwm,sites[rs],seq[rs+'_REF'],core)))
    missing=TFS-{r['TF'] for r in elig if r['independent']}
    for tf in sorted(missing):
        elig.append(dict(TF=tf,source='no eligible direct HT-SELEX in v1.01',matrix='',label='',width='',independent='',sha256=''))
    write(a.out/'selex_sources.tsv',elig)
    write(a.out/'selex_direction.tsv',rows)
    receipt={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [a.zip,a.metadata,Path(__file__),a.out/'selex_sources.tsv',a.out/'selex_direction.tsv']}
    (a.out/'selex_inputs.json').write_text(json.dumps(receipt,indent=2))
if __name__=='__main__':
    main()
