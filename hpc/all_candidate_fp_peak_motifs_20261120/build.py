"""Index contexts, oriented alleles, frozen matrices and exact cell-matched assay targets on HPC."""
import csv
import json
import re
from collections import defaultdict
from pathlib import Path

base=Path(__file__).resolve().parent
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(name,obj):
    (base/name).write_text(json.dumps(obj,separators=(',',':')))
prior=base.parent/'foodie23_hocomoco_jaspar_20261120'
human={};syn=defaultdict(set)
for r in read(prior/'masterlist.tsv'):
    if r['curated:uniprot_id'].endswith('_HUMAN'):
        gene=r['auto:gene_symbol']
        human[r['curated:uniprot_id'][:-6]]=gene
        for a in re.split('[,;|\\s]+',r['auto:gene_synonyms']):
            if a:syn[a].add(gene)
symbols=set(human.values())
def canon(label):
    if label in symbols:return label
    if len(syn[label])==1:return next(iter(syn[label]))
    return label
species=defaultdict(set)
for r in read((prior/'jaspar.meme').resolve().parent/'ultimate_metadata_table_CORE.tsv'):
    species[r['matrix_id']].add(r['species'])
profiles={}
for db in ['jaspar','hoco']:
    file=prior/(db+'.meme')
    header,*blocks=file.read_text().split('\nMOTIF ')
    for block in blocks:
        line=block.splitlines()[0].split(); m=line[0]
        tf=human[m.split('.')[0]] if db=='hoco' else canon(' '.join(line[1:]).upper())
        profiles[m]=dict(tf=tf,db=db,species='human_TF_mapping' if db=='hoco' else ';'.join(sorted(species[m])),
                         width=int(re.search(r'\bw=\s*(\d+)',block)[1]),meme=header+'\nMOTIF '+block+'\n')
write('profiles.json',profiles)
fa=Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')
idx={a[0]:tuple(map(int,a[1:5])) for a in (s.split() for s in Path(str(fa)+'.fai').read_text().splitlines())}
f=fa.open('rb')
def seq(c,s,e):
    n,o,w,l=idx[c];assert 0<=s<e<=n
    f.seek(o+s//w*l+s%w);return f.read((e-s)+(e-s)//w+3).replace(b'\n',b'')[:e-s].decode().upper()
fp=read(base/'input/footprints.tsv')
pairs=read(base/'input/peak_pairs.tsv')+read(base/'input/legacy_pairs.tsv')
vcenters={};peaks={};contexts={};mapping={}
maxw=max(x['width'] for x in profiles.values())
def allele(k,start,end):
    c,p,r,a=k.split('_');c='chr'+c;pos=int(p)-1
    st=seq(c,start,end);off=pos-start
    assert st[off:off+len(r)]==r
    l=0
    while l<min(len(r),len(a)) and r[l]==a[l]:l+=1
    z=0
    while z<min(len(r),len(a))-l and r[-1-z]==a[-1-z]:z+=1
    return dict(id=k,origin=start,ref=st,alt=None if a=='NA' else st[:off]+a+st[off+len(r):],
                edit=pos if a=='NA' else pos+l,ref_len=len(r) if a=='NA' else len(r)-l-z,alt_len=len(r) if a=='NA' else len(a)-l-z)
for row in fp:
    k=row['id'];s,e=int(row['start']),int(row['end']);_,p,r,a=k.split('_');pos=int(p)-1
    key=(k,s,e)
    if key not in mapping:
        fid='F'+str(len(contexts));mapping[key]=fid
        contexts[fid]=dict(**allele(k,min(s,pos)-maxw,max(e,pos+len(r))+maxw),lo=s,hi=e)
    row['context']=mapping[key]
    if k not in vcenters:
        vcenters[k]='V'+str(len(vcenters))
        contexts[vcenters[k]]=allele(k,pos-maxw,pos+len(r)+maxw)
for row in pairs:
    key=(row['chrom'],int(row['start']),int(row['end']))
    if key not in peaks:
        pid='P'+str(len(peaks));peaks[key]=pid
        contexts[pid]=dict(origin=key[1],ref=seq(*key))
    row['peak']=peaks[key];row['center']=vcenters[row['id']]
    row['tf']=canon(row['TF'])
    row['context']=mapping[row['id'],int(row['fp_start']),int(row['fp_end'])]
for row in fp:row['center']=vcenters[row['id']]
write('contexts.json',contexts);write('pairs.json',pairs);write('sites.json',fp)
with (base/'fp.fa').open('w') as out:
    for fid,c in contexts.items():
        if fid.startswith('F'):
            for allele,al in [('ref','R'),('alt','A')]:
                if c[allele] is not None:print('>'+fid+al,c[allele],sep='\n',file=out)
print(len(profiles),len(fp),len(pairs),len(contexts),maxw)
