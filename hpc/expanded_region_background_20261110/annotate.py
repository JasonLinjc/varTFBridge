"""Frozen-domain annotation and exploratory matching; no AI inference or QC edits."""
import hashlib
import json
import re
from collections import defaultdict, Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
from pyfaidx import Fasta
from scipy.stats import norm

B = Path('/__vartfbridge__/work/varTFBridge')
R = B / 'expanded_region_background_20261110'
G = B / 'foodie210_gpn_alphagenome_20261106'
S = R / 'summary'
E = R / 'evidence'
assert S.is_dir() and E.is_dir()
sources = {}


def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for v in iter(lambda: f.read(8*1024*1024), b''):
            h.update(v)
    return h.hexdigest()


def track(p):
    p = Path(p)
    sources[str(p)] = dict(sha256=sha(p), bytes=p.stat().st_size)
    return p


def read(p, **kwargs):
    return pd.read_csv(track(p), sep='\t', low_memory=False, **kwargs)


def write(df, name, small=False):
    df.to_csv((S if small else E)/name, sep='\t', index=False)



x=read(E/'seed.tsv.gz')
keys=set(x.key)
assert x.key.is_unique and x.FP.sum()==142
# Actual LD-panel frequencies and independently prepared LD units; exact allele keys.
freq, units = [], []
for chrom in range(1,23):
    root = B/'foodie_genomewide_background_20261021'
    v = read(root/f'prepared/chr{chrom}/variants.tsv.gz')
    freq.append(v.loc[v.variant_key.isin(keys), ['variant_key','ld_a1_frequency_actual','missing_rate','mac_actual']])
    u = read(root/f'ld/chr{chrom}/variant_units.tsv.gz')
    units.append(u.loc[u.variant_key.isin(keys), ['variant_key','unit_r2_0.1','unit_r2_0.2']])
f = pd.concat(freq); u = pd.concat(units)
assert f.variant_key.is_unique and u.variant_key.is_unique
# AI variant_key is missing for unscored variants: use the genetic key for every join.
for table in (f,u):
    x = x.merge(table.rename(columns={'variant_key':'key'}), on='key', how='left', validate='one_to_one')
x['LD_MAF'] = np.minimum(x.ld_a1_frequency_actual, 1-x.ld_a1_frequency_actual)

# Reference and quantitative accessibility in fixed 101/501 bp windows.
fa_path = Path('/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa')
fa = Fasta(str(fa_path), as_raw=True, sequence_always_upper=True, rebuild=False)
track(str(fa_path)+'.fai')
sources[str(fa_path)] = dict(bytes=fa_path.stat().st_size,mtime_ns=fa_path.stat().st_mtime_ns,verification='indexed_reference; all focal REF bases checked; full FASTA not rehashed')
receipt_path = B/'mch_dnase_exchangeability_20261102/resources/signal_receipt.json'
receipt = json.loads(track(receipt_path).read_text())
bws = []
for rec in receipt['files']:
    p = track(rec['path']); assert sources[str(p)]['sha256']==rec['sha256']
    assert rec['assembly']=='GRCh38' and rec['biosample']=='K562'
    bws.append((rec['accession'],pyBigWig.open(str(p))))
seqrows=[]
for r in x.itertuples():
    row={'key':r.key};pos=r.pos0_new;chrom=r.chrom_new
    assert fa[chrom][pos:pos+1] == r.REF_new
    for width in (101,501):
        start,end=pos-width//2,pos+width//2+1
        seq=fa[chrom][start:end]
        row[f'GC_{width}']=(seq.count('C')+seq.count('G'))/width if len(seq)==width and not set(seq)-set('ACGT') else np.nan
        for acc,bw in bws:
            v=np.asarray(bw.values(chrom,start,end));finite=np.isfinite(v)
            row[f'{acc}_{width}_coverage']=finite.mean()
            # Missing bigWig bases remain missing; never silently imputed to zero.
            row[f'{acc}_{width}_mean']=float(v.mean()) if finite.all() else np.nan
    seqrows.append(row)
for _,bw in bws:bw.close()
fa.close()
x=x.merge(pd.DataFrame(seqrows),on='key',validate='one_to_one')
for width in (101,501):
    cols=[f'{acc}_{width}_mean' for acc,_ in bws]
    x[f'DNase_{width}_mean']=x[cols].mean(axis=1).where(x[cols].notna().all(axis=1))

# Current protein-coding TSS proximity independent of rE2G/FOODIE selection.
gtf=track('/__vartfbridge__/shared/databases/gencode/v49_hg38/gencode.v49.annotation.gtf')
tss=defaultdict(set)
with gtf.open() as handle:
    for line in handle:
        if line.startswith('#'):continue
        a=line.rstrip().split('\t')
        if a[2]!='transcript':continue
        attr=dict(re.findall(r'(\w+) "([^"]*)"',a[8]))
        if attr.get('gene_type')=='protein_coding':
            tss[a[0]].add(int(a[3])-1 if a[6]=='+' else int(a[4])-1)
tss={c:np.array(sorted(v)) for c,v in tss.items()}
dist=[]
for r in x.itertuples():
    v=tss[r.chrom_new];i=np.searchsorted(v,r.pos0_new)
    dist.append(min(abs(int(v[j])-r.pos0_new) for j in (i-1,i) if 0<=j<len(v)))
x['nearest_pc_TSS_distance']=dist
x['promoter_1kb']=x.nearest_pc_TSS_distance.le(1000)

# Uniform direct SNP overlap with all released DNase-only thresholded edges.
meta=json.loads(track(B/'agent_ai_cre_test_20261106/evidence/re2g_metadata.json').read_text())
assert meta['assembly']=='GRCh38' and meta['status']=='released' and any('DNaseOnly' in a for a in meta['aliases'])
path=B/'foodie_three_cell_20261020/resources_v2/input/ENCFF976OKL.bed.gz'
assert hashlib.md5(path.read_bytes()).hexdigest()==meta['md5sum']
links=read(path);n_raw=len(links);links=links.drop_duplicates()
index=defaultdict(list)
for i,r in links.iterrows():
    for binid in range(int(r.start)//1000,(int(r.end)-1)//1000+1): index[(r['#chr'],binid)].append(i)
edge_rows=[];annotations=[]
for r in x.itertuples():
    ids=[i for i in index[(r.chrom_new,r.pos0_new//1000)] if links.at[i,'start']<=r.pos0_new<links.at[i,'end']]
    z=links.loc[ids]
    annotations.append(dict(key=r.key,re2g_edges=len(z),re2g_genes=z.TargetGeneEnsemblID.nunique(),
        re2g_classes=';'.join(sorted(set(z['class']))),re2g_elements=z['name'].nunique(),
        re2g_status='released_links_overlap' if len(z) else 'no_direct_overlap_in_thresholded_release_not_no_gene'))
    for i in ids:edge_rows.append(dict(key=r.key,direct_variant_overlap=True,**links.loc[i].to_dict()))
write(pd.DataFrame(edge_rows),'uniform_direct_DNaseOnly_rE2G_edges.tsv.gz')
x=x.merge(pd.DataFrame(annotations),on='key',validate='one_to_one')


write(x,'comparison_variants_noAI.tsv.gz')
(S/'ANNOTATION_SOURCES.json').write_text(json.dumps(sources,indent=2)+'\n')
(S/'ANNOTATION_COMPLETE.json').write_text(json.dumps(dict(status='complete',variants=len(x),LD_MAF_measured=int(x.LD_MAF.notna().sum()),LD_units_measured=int(x['unit_r2_0.1'].notna().sum()),direct_edges=len(edge_rows),all_REF_match=True),indent=2)+'\n')
print('Annotation complete',len(x),flush=True)
