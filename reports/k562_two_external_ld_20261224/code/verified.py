from common import *
import pysam,collections
root=Path('/__vartfbridge__/shared')
ped=root/'1000G/20130606_g1k_3202_samples_ped_population.txt'
fam=root/'LDSC_files/script/1000G_EUR_Phase3_plink'
def sample_ids(c):return [r.split()[1] for r in (fam/f'1000G.EUR.QC.{c}.fam').read_text().splitlines()]
s=sample_ids(14)
assert s==sample_ids(19) and len(set(s))==len(s)==489
assert Path('work/ped.ebi').read_bytes().split()==ped.read_bytes().split()
ped=Path('work/ped.ebi')
meta=[r.split() for r in ped.read_text().splitlines()[1:] if r.split()[1] in s]
parents=[x for r in meta for x in r[2:4] if x!='0']
assert len(meta)==len(s) and all(x[-1]=='EUR' for x in meta) and not set(parents)&set(s) and len(set(parents))==len(parents)
ti=ids.index(t)
ch=g[ti]['chromosome']
pos=int(g[ti]['position'])
chrom='chr'+ch
file=next((root/'1000G').glob(f'*Illumina.{chrom}.*panel.vcf.gz'))
start,end=map(int,a['locus'].split('_')[-2:])
import gzip,struct
folder=Path('work/ebi'+ch)
assert (folder/'downloaded').exists()
file=(folder/'url').read_text().strip()
vcfsha=sha(folder/'body.bin')
index=folder/'index.tbi'
with gzip.open(index,'rb') as f:
    assert f.read(4)==b'TBI\x01'
    args=struct.unpack('<8i',f.read(32))
    assert args[0]==1 and f.read(args[-1])==chrom.encode()+b'\0'
    for _ in range(struct.unpack('<i',f.read(4))[0]):
        key,count=struct.unpack('<Ii',f.read(8))
        f.read(16*count)
    size=struct.unpack('<i',f.read(4))[0]
    ix=struct.unpack('<%dQ'%size,f.read(8*size))
    lo,hi=ix[start//16384-4]>>16,ix[end//16384+4]>>16
assert hi-lo==(folder/'body.bin').stat().st_size
assert f'bytes {lo}-{hi-1}/' in (folder/'body.headers').read_text()
def etag(path):
    return [l.split()[1] for l in path.read_text().splitlines() if l.lower().startswith('etag:')][0]
assert etag(folder/'body.headers')==etag(folder/'head.headers')
with gzip.open(folder/'head.bin','rt') as f:
    for line in f:
        if line.startswith('#CHROM'):
            header=line.rstrip().split('\t')[9:]
            break
def records():
    global bounds
    bounds=[None,0,0]
    with gzip.open(folder/'body.bin','rb') as f:
        next(f)
        for raw in f:
            if not raw.endswith(b'\n'):continue
            cc,base,_=raw.split(b'\t',2)
            loc=int(base)
            assert cc==chrom.encode() and loc>=bounds[1]
            if bounds[0] is None:bounds[0]=loc
            bounds[1]=loc
            bounds[2]+=1
            if loc in lookup:yield raw.rstrip().decode()
    assert bounds[0]<start and bounds[1]>end
assert len(set(header))==len(header)==3202 and set(s)<=set(header)
sel=[header.index(x)+9 for x in s]
lookup=collections.defaultdict(list)
for j,r in enumerate(g):
    assert start<=int(r['position'])<=end
    lookup[int(r['position'])].append(j)
candidates={}; seen=collections.Counter()
gt={b'0|0':0,b'1|0':1,b'0|1':1,b'1|1':2,b'0/0':0,b'1/1':2,b'1/0':1,b'0/1':1}
print('extract',flush=True)
for line in records():
    f=line.split('\t',9)
    bp=int(f[1])
    if bp not in lookup:continue
    seen[bp]+=1
    ref,alt=f[3:5]
    if ',' in alt or not re.fullmatch('[ACGT]+',ref+alt) or f[6] not in ('.','PASS') or f[8]!='GT':continue
    for j in lookup[bp]:
        if {ref,alt}!={g[j]['allele1'],g[j]['allele2']}:continue
        v=line.encode().split(b'\t')
        dose=np.array([gt.get(v[k],-1) for k in sel],dtype='i1')
        if ref==g[j]['allele1']:dose=np.where(dose<0,-1,2-dose)
        candidates[j]=(ref,alt,dose)
assert f"{ch}:{pos}:{candidates[ti][0]}>{candidates[ti][1]}"==a['variant_key']
print('target',t,seen[pos],candidates[ti][:2],int(candidates[ti][2].sum()),flush=True)
excluded=collections.Counter()
D=[]; J=[]
with open(f'work/verified.{i}.ledger.tsv','x') as h:
    print('index','rsid','bp','a1','a2','ukMAC','extMAC','status',sep='\t',file=h)
    for j,r in enumerate(g):
        p=int(r['position']); k=ids[j]; b=None
        if seen[p]==0:why='absent_position'
        elif seen[p]>1:why='multiple_records'
        elif j not in candidates:why='no_exact_biallelic_match'
        elif (candidates[j][2]<0).any():why='missing_genotypes'
        else:
            row=candidates[j][2]; b=int(row.sum());b=min(b,2*len(s)-b)
            if min(mac[k],b)==0:why='monomorphic'
            else:
                J.append(j);D.append(row)
                why='primary' if min(mac[k],b)>=10 else 'broad_only'
        excluded[why]+=1
        print(j+1,k,p,r['allele1'],r['allele2'],mac[k],b,why,sep='\t',file=h)
np.savez(f'work/verified.{i}.dose.npz',J=J,D=D)
print(excluded,flush=True)
assert ti in J and min(sum(candidates[ti][2]),978-sum(candidates[ti][2]))>=10
out=dict(verified_flanks=bounds,etag=etag(folder/'body.headers'),byte_range=[lo,hi-1],header_sha=sha(folder/'head.bin'),task=i,rsid=t,variant=a['variant_key'],N=N,n=n,vcf=str(file),vcf_sha=vcfsha,index_sha=sha(index),pysam=pysam.__version__,ped_sha=sha(ped),sample_list=str(fam),sample_sha=hashlib.sha256('\n'.join(s).encode()).hexdigest(),pop=dict(collections.Counter(r[5] for r in meta)),nref=len(s),seen=len(seen),counts=excluded,ledger_sha=sha(Path(f'work/verified.{i}.ledger.tsv')),A1=g[ti]['allele1'],UKB_AF=af[t],ext_AF=float(np.mean(D[J.index(ti)])/2),UKB_MAC=mac[t],gt_counts=np.bincount(D[J.index(ti)],minlength=3).tolist(),GWAS_AF=float(g[ti]['effect_allele_frequency']))
save('source',out)
