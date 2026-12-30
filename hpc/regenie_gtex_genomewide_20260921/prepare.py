#!/usr/bin/env python3
"""Prepare every source variant and every GTEx cis gene without significance filters."""
import argparse
import csv
import gzip
import json
import os
import re
import shutil
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl

from common import TRAITS, TISSUES, TABIX, normalize_variants, save_json, sha256

OLD = Path('/__vartfbridge__/work/varTFBridge/regenie_gtex_coloc_20260921')
FOODIE = OLD.parent/'latest_hg38_gwfm_foodie_tf_gene_20260920/output'
GTF = Path('/__vartfbridge__/shared/databases/gencode/v49_hg38/gencode.v49.genes.gtf')
GWAS_FIELDS = ['key','pos','beta','se','n','maf','source_id']
EQTL_FIELDS = ['key','pos','beta','se','n','maf','rsid']
GTEX_FIELDS = ['variant','r2','pvalue','molecular_trait_object_id','molecular_trait_id','maf','gene_id','median_tpm','beta','se','an','ac','chromosome','position','ref','alt','type','rsid']


def init(root):
    if (root/'metadata/design.json').exists():
        raise FileExistsError('Run already initialized; do not overwrite')
    for name in ['metadata','downloads','gwas','eqtl','logs','qc','results','scratch']:
        (root/name).mkdir(parents=True,exist_ok=True)
    shutil.copy2(OLD/'metadata/sources.tsv',root/'metadata/sources.tsv')
    shutil.copy2(FOODIE/'latest_gwfm_pip01_foodie_tf_gene_priority.tsv',root/'metadata/foodie702.tsv')
    shutil.copy2(FOODIE/'latest_gwfm_pip01_foodie_tf_gene_links.tsv.gz',root/'metadata/foodie_gene_links.tsv.gz')
    candidates = pd.read_csv(root/'metadata/foodie702.tsv',sep='\t',dtype={'chrom':str})
    assert len(candidates) == 702 and candidates.variant_key.nunique() == 702
    candidates['chrom'] = candidates.chrom.str.removeprefix('chr')
    candidates[['variant_key','chrom','pos','ref','alt','gwfm_ids','foodie_id','max_pip']].to_csv(root/'metadata/candidates.tsv',sep='\t',index=False)
    links = pd.read_csv(root/'metadata/foodie_gene_links.tsv.gz',sep='\t')
    pairs = links[['variant_key','target_gene_ensembl']].dropna().rename(columns={'target_gene_ensembl':'gene_id'})
    pairs = pairs.loc[pairs.gene_id.str.match('^ENSG')].drop_duplicates()
    # Include experimentally measured alternatives from the completed shortlist.
    older = pd.read_csv(OLD/'metadata/pairs.tsv',sep='\t')[['variant_key','gene_id']]
    pd.concat([pairs,older],ignore_index=True).drop_duplicates().to_csv(root/'metadata/linked_genes.tsv',sep='\t',index=False)
    genes = []
    with GTF.open() as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            x = line.rstrip().split('\t')
            if x[2] != 'gene' or x[0] not in ['chr'+str(i) for i in range(1,23)]+['chrX','chrY']:
                continue
            attrs = dict(re.findall(r'(\w+) "([^"]+)"',x[8]))
            genes.append(dict(gene_id=attrs['gene_id'].split('.')[0],gene=attrs.get('gene_name',''),chrom=x[0][3:],
                              tss=int(x[3] if x[6]=='+' else x[4])))
    pd.DataFrame(genes).drop_duplicates(['gene_id','chrom']).to_csv(root/'metadata/genes.tsv',sep='\t',index=False)
    save_json(root/'metadata/design.json',dict(traits=TRAITS,tissues=TISSUES,foodie_variants=702,
        scope='All valid additive variants in the 14 REGENIE sources; all available GTEx cis genes; no FOODIE/PIP/P-value/MAF selection of analysis inputs',
        primary_region='Full available cis-eQTL region per gene',sensitivity_region='500kb each side of GENCODE49 TSS when within available cis region, otherwise region midpoint',
        priority='Genes whose available cis interval contains a FOODIE candidate, or has a FOODIE/rE2G/CRISPR link; exact variant inclusion reported separately',
        method='Official coloc.abf, quantitative beta/SE, estimated sdY from per-variant N and MAF',
        requested_priors=dict(p1=1e-4,p2=1e-4,p12=[1e-6,1e-5,1e-4]),
        all_variant_output='Per-source-variant coverage and best within-comparison shared-variant support; source exclusions and absence from GTEx are explicit',
        limitations='Single-signal exploratory genome-wide screen; selected maxima are not calibrated genome-wide causal probabilities or independent replication; multi-signal validation remains separate'))


def write_gzip(frame, path):
    with gzip.open(path,'wb',compresslevel=3) as handle:
        frame.write_csv(handle,separator='\t')


def unique_associations(frame, subset):
    stats = subset+['beta','se','n','maf']
    unique = frame.unique(subset=stats,keep='first',maintain_order=True)
    conflicts = unique.filter(pl.struct(subset).is_duplicated())
    return unique.filter(~pl.struct(subset).is_duplicated()), conflicts


def prepare_gwas(root, trait):
    final = root/'gwas'/trait
    if (final/'success').exists():
        return
    sources = pd.read_csv(root/'metadata/sources.tsv',sep='\t').set_index('trait')
    source = Path(sources.loc[trait,'path'])
    assert source.stat().st_size == sources.loc[trait,'bytes']
    build = root/'gwas'/f'{trait}.build.{os.getpid()}'
    build.mkdir()
    counts = Counter()
    seen = set()
    columns = ['CHROM','GENPOS','ID','ALLELE0','ALLELE1','A1FREQ','N','TEST','BETA','SE']
    for chunk_id, raw in enumerate(pd.read_csv(source,sep='\t',usecols=columns,dtype=str,chunksize=250000)):
        counts['source_rows'] += len(raw)
        counts['non_additive_rows'] += int(raw.TEST.ne('ADD').sum())
        d = raw.loc[raw.TEST.eq('ADD')].rename(columns=dict(CHROM='chrom',GENPOS='pos',ID='source_id',ALLELE0='ref',ALLELE1='alt',A1FREQ='af',N='n',BETA='beta',SE='se')).copy()
        for col in ['pos','af','n','beta','se']:
            d[col] = pd.to_numeric(d[col],errors='coerce')
        valid = np.isfinite(d[['pos','af','n','beta','se']]).all(axis=1) & d.af.gt(0) & d.af.lt(1) & d.n.gt(2) & d.se.gt(0) & d.pos.ge(1)
        counts['invalid_or_monomorphic_statistic_rows'] += int((~valid).sum())
        if (~valid).any():
            d.loc[~valid].to_csv(build/f'invalid_stats.{chunk_id}.tsv.gz',sep='\t',index=False)
        d = d.loc[valid].copy()
        d['pos'] = d.pos.astype(np.int64)
        d['maf'] = np.minimum(d.af,1-d.af)
        with tempfile.TemporaryDirectory(dir=root/'scratch',prefix=f'{trait}_{chunk_id}_') as tmp:
            normalized, rejected = normalize_variants(d,Path(tmp))
        counts['reference_or_allele_rejected_rows'] += len(rejected)
        if len(rejected):
            rejected.to_csv(build/f'allele_rejected.{chunk_id}.tsv.gz',sep='\t',index=False)
        normalized['pos'] = normalized.normalized_pos
        for chrom, group in normalized.groupby('chrom',sort=False):
            path = build/f'chr{chrom}.parts.tsv.gz'
            with gzip.open(path,'at',compresslevel=1) as handle:
                group[GWAS_FIELDS].to_csv(handle,sep='\t',index=False,header=chrom not in seen)
            seen.add(chrom)
        counts['normalized_rows'] += len(normalized)
        print(trait,'chunk',chunk_id,'source_rows',counts['source_rows'],flush=True)
    chromosome_counts = {}
    for chrom in sorted(seen):
        part = build/f'chr{chrom}.parts.tsv.gz'
        frame = pl.read_csv(part,separator='\t',null_values=['NA'])
        frame, conflicts = unique_associations(frame,['key'])
        counts['conflicting_normalized_association_rows'] += conflicts.height
        if conflicts.height:
            write_gzip(conflicts,build/f'chr{chrom}.conflicting_duplicates.tsv.gz')
        frame = frame.sort('pos')
        write_gzip(frame,build/f'chr{chrom}.tsv.gz')
        chromosome_counts[chrom] = frame.height
        part.unlink()  # Disposable run-generated staging file, not a source copy.
    save_json(build/'qc.json',dict(trait=trait,source=str(source),source_sha256=sha256(source),
        counts=dict(counts),chromosome_rows=chromosome_counts))
    (build/'success').write_text('All source chromosomes normalized; association conflicts excluded and recorded.\n')
    if final.exists():
        raise FileExistsError(final)
    build.rename(final)


def prepare_eqtl(root, tissue, chrom):
    final = root/'eqtl'/tissue/f'chr{chrom}'
    if (final/'success').exists():
        return
    final.parent.mkdir(parents=True,exist_ok=True)
    build = final.parent/f'chr{chrom}.build.{os.getpid()}'
    build.mkdir()
    source = root/'downloads'/f'{tissue}.tsv.gz'
    assert Path(str(source)+'.complete.json').exists()
    raw = build/'regional.raw.tsv'
    with raw.open('w') as handle:
        handle.write('\t'.join(GTEX_FIELDS)+'\n')
        handle.flush()
        subprocess.run([TABIX,str(source),str(chrom)],stdout=handle,check=True)
    data = pl.read_csv(raw,separator='\t',null_values=['NA','nan','NaN'],
        columns=['variant','gene_id','beta','se','maf','an','chromosome','position','ref','alt','rsid'],
        schema_overrides={'chromosome':pl.String,'gene_id':pl.String,'ref':pl.String,'alt':pl.String,'rsid':pl.String,
                          'beta':pl.Float64,'se':pl.Float64,'maf':pl.Float64,'an':pl.Float64})
    initial = data.height
    data = data.with_columns(pl.col('gene_id').str.split('.').list.first(),
        (pl.col('an').cast(pl.Float64)/2).alias('n'),
        pl.col('beta','se','maf').cast(pl.Float64),pl.col('position').cast(pl.Int64).alias('pos'),
        pl.col('chromosome').alias('chrom'))
    data = data.filter(pl.all_horizontal([pl.col(c).is_finite() for c in ['beta','se','maf','n']]) &
        (pl.col('se')>0) & (pl.col('maf')>0) & (pl.col('maf')<=.5) & (pl.col('n')>2))
    variants = data.select('variant','chrom','pos','ref','alt').unique(subset=['variant'])
    mapping_input = pd.DataFrame(variants.to_dict(as_series=False))
    normalized,rejected = normalize_variants(mapping_input,build/'normalization')
    mapping = pl.DataFrame({c:normalized[c].tolist() for c in ['variant','key','normalized_pos']})
    data = data.join(mapping,on='variant',how='inner').with_columns(pl.col('normalized_pos').alias('pos'))
    data, conflicts = unique_associations(data,['gene_id','key'])
    if conflicts.height:
        write_gzip(conflicts,build/'conflicting_duplicates.tsv.gz')
    if len(rejected):
        rejected.to_csv(build/'allele_rejected.tsv.gz',sep='\t',index=False)
    annotation = pd.read_csv(root/'metadata/genes.tsv',sep='\t',dtype={'chrom':str})
    annotation = annotation.loc[annotation.chrom.eq(str(chrom))].set_index('gene_id')
    candidates = pd.read_csv(root/'metadata/candidates.tsv',sep='\t',dtype={'chrom':str})
    candidates = candidates.loc[candidates.chrom.eq(str(chrom))]
    linked = pd.read_csv(root/'metadata/linked_genes.tsv',sep='\t')
    linked = linked.loc[linked.variant_key.isin(candidates.variant_key)]
    genes = []
    (build/'genes').mkdir()
    for key, group in data.partition_by('gene_id',as_dict=True,maintain_order=False).items():
        gene_id = key[0]
        start,end = int(group['pos'].min()),int(group['pos'].max())
        ann = annotation.loc[gene_id] if gene_id in annotation.index else None
        symbol = ann.gene if ann is not None else gene_id
        annotated_tss = int(ann.tss) if ann is not None else None
        use_tss = annotated_tss is not None and start <= annotated_tss <= end
        center = annotated_tss if use_tss else (start+end)//2
        related = candidates.loc[candidates.pos.between(start,end) | candidates.variant_key.isin(linked.loc[linked.gene_id.eq(gene_id),'variant_key'])]
        genes.append(dict(gene_id=gene_id,gene=symbol,chrom=str(chrom),region_start=start,region_end=end,
            center=center,center_source='GENCODE49_TSS' if use_tss else 'available_region_midpoint',
            variants=group.height,priority=int(len(related)>0),foodie_candidates=len(related)))
        write_gzip(group.select(EQTL_FIELDS).sort('pos'),build/'genes'/f'{gene_id}.tsv.gz')
    pd.DataFrame(genes,columns=['gene_id','gene','chrom','region_start','region_end','center','center_source','variants','priority','foodie_candidates']).sort_values(['priority','region_start'],ascending=[False,True]).to_csv(build/'genes.tsv',sep='\t',index=False)
    save_json(build/'qc.json',dict(tissue=tissue,chrom=chrom,source_rows=initial,valid_association_rows=data.height,
        unique_variants=variants.height,rejected_variants=len(rejected),conflicting_association_rows=conflicts.height,
        genes=len(genes),priority_genes=sum(x['priority'] for x in genes)))
    raw.unlink()  # The downloaded bgzip source and normalized gene tables persist.
    (build/'success').write_text('All available cis genes processed.\n')
    if final.exists():
        raise FileExistsError(final)
    build.rename(final)
    print(tissue,chrom,len(genes),'genes',flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['init','gwas','eqtl'])
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--trait',choices=TRAITS)
    p.add_argument('--tissue',choices=TISSUES)
    p.add_argument('--chrom',type=str)
    a = p.parse_args()
    if a.stage == 'init': init(a.root)
    elif a.stage == 'gwas': prepare_gwas(a.root,a.trait)
    else: prepare_eqtl(a.root,a.tissue,a.chrom)
