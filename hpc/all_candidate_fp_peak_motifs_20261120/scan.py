"""Run FIMO on footprints, same-TF whole peaks, and both alleles at covered variants."""
import csv
import gzip
import json
import os
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path
base=Path(__file__).resolve().parent
task=int(sys.argv[1]); shards=64
bg=('nrdb','uniform')[task//shards]
profiles=json.loads((base/'profiles.json').read_text());ctx=json.loads((base/'contexts.json').read_text())
ids=sorted(profiles)[task%shards::shards]
groups=defaultdict(lambda:[set(),set()])
for r in json.loads((base/'pairs.json').read_text()):
    groups[r['tf']][0].add(r['peak']);groups[r['tf']][1].add(r['center'])
limit=1e-5
def geometry(c,al,s,e):
    # Map allele-space half-open boundaries to the original reference assembly.
    a=c['origin']+s;b=c['origin']+e;t=c['edit'];n=c['ref_len'];m=c['alt_len']
    w=n if al=='R' else m
    cross=(a<t+w and t<b) if w else a<t<b
    if al=='R' or n==m:return a,b,cross
    start=a if a<=t else (a+n-m if a>=t+m else t)
    end=b if b<=t else (b+n-m if b>=t+m else t+n)
    return start,end,cross
def fasta(path,records):
    with path.open('w') as f:
        for name,s in records:print('>'+name,s,sep='\n',file=f)
def fimo(matrix,fa,cut):
    cmd=['fimo','--text','--bfile','--'+bg+'--','--thresh',str(cut),str(matrix),str(fa)]
    with subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True) as p:
        for r in csv.DictReader(p.stdout,delimiter='\t'):
            if r.get('sequence_name'):yield r
        if p.wait():raise RuntimeError(cmd)
def value(r):
    return (r['motif_id'],r['sequence_name'][:-1],r['sequence_name'][-1],
            int(r['start'])-1,int(r['stop']),r['strand'],float(r['p-value']),float(r['score']))
rounded='--reported-p' in sys.argv
parts=base/('parts_reported_p' if rounded else 'parts');parts.mkdir(exist_ok=True);done=parts/f'{task}.tsv.gz';tmp=done.with_suffix('.inprogress')
if done.exists():sys.exit()
head='stage ctx profile allele start0 end0 strand p score direct allele_start0 allele_end0'.split()
with tempfile.TemporaryDirectory() as td,gzip.open(tmp,'wt',compresslevel=3) as out:
    w=csv.writer(out,delimiter='\t',lineterminator='\n');w.writerow(head)
    td=Path(td); mat=td/'set.meme';fa=td/'seq.fa'
    header=profiles[ids[0]]['meme'].split('\nMOTIF ')[0]
    mat.write_text(header+''.join('\nMOTIF '+profiles[m]['meme'].split('\nMOTIF ',1)[1] for m in ids))
    for r in fimo(mat,base/'fp.fa',.0000101 if rounded else .00001001):
        m,c,al,s,e,strand,p,score=value(r)
        if p>limit:continue
        loc=ctx[c];a,b,direct=geometry(loc,al,s,e)
        touching=(a<loc['hi'] and b>loc['lo']) or (a==b and loc['lo']<a<loc['hi'])
        if touching:w.writerow(['fp',c,m,al,a,b,strand,p,score,int(direct),s,e])
    for m in ids:
        pk,vc=groups[profiles[m]['tf']]
        if not pk:continue
        mat.write_text(profiles[m]['meme'])
        fasta(fa,((k+'R',ctx[k]['ref']) for k in sorted(pk)))
        for r in fimo(mat,fa,.0000101 if rounded else .00001001):
            _,c,al,s,e,strand,p,score=value(r)
            if p<=limit:
                w.writerow(['peak',c,m,al,ctx[c]['origin']+s,ctx[c]['origin']+e,strand,p,score,'',s,e])
        if rounded:continue
        width=profiles[m]['width']
        # Crop to windows that can overlap the changed bases on each allele.
        slices={}
        def centered():
            for k in sorted(vc):
                v=ctx[k]
                for al,seq_key,n in [('R','ref',v['ref_len']),('A','alt',v['alt_len'])]:
                    if v[seq_key] is None:continue
                    off=v['edit']-v['origin'];s=max(0,off-width+1);e=off+n+width-1
                    slices[k,al]=s
                    yield k+al,v[seq_key][s:e]
        fasta(fa,centered())
        pairs=defaultdict(dict)
        for r in fimo(mat,fa,1):
            _,c,al,s,e,strand,p,score=value(r);s+=slices[c,al];e+=slices[c,al]
            v=ctx[c];a,b,direct=geometry(v,al,s,e)
            if direct:
                # Indel placements can share projected coordinates; retain each allele-space match.
                key=(a,b,strand) if v['alt_len']==v['ref_len'] else (a,b,strand,al,s,e)
                pairs[c].setdefault(key,{})[al]=['center',c,m,al,a,b,strand,p,score,1,s,e]
        for c,d in pairs.items():
            best=min(min(v[7] for v in als.values()) for als in d.values())
            for als in d.values():
                p=min(v[7] for v in als.values())
                if p<=.01 or p==best:
                    w.writerows(als.values())
    if rounded:
        with gzip.open(base/'parts'/f'{task}.tsv.gz','rt') as old:
            for row in csv.reader(old,delimiter='\t'):
                if row[0]=='center':w.writerow(row)
os.replace(tmp,done)
