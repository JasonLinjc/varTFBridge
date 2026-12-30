#!/usr/bin/env python3
"""Extract strict PIP>0.1 GWFM candidates and audit hg38 allele-specific coverage."""
import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import json
from pathlib import Path
import time

TRAITS = ['HC', 'HP', 'RBC', 'MCH', 'MCHC', 'MCV', 'RBCDW', 'MSCV',
          'MRV', 'IRF', 'RC', 'RP', 'HLDRC', 'HLSRP']


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(8*1024*1024), b''):
            h.update(b)
    return h.hexdigest()


def extract_trait(item):
    panel, out, trait = item
    source = panel / 'traits' / trait / 'results' / (trait + '_hg38.forward.snpRes.gz')
    stat = source.stat()
    path = out / (trait + '.pip_gt_0_1.tsv')
    tmp = path.with_suffix('.tmp')
    rows = selected = equal = 0
    with gzip.open(source, 'rt') as f, tmp.open('w') as dst:
        header = next(f).rstrip('\n').split('\t')
        col = header.index('PIP')
        dst.write('trait\t' + '\t'.join(header) + '\n')
        for line in f:
            fields = line.rstrip('\n').split('\t')
            assert len(fields) == len(header)
            pip = float(fields[col])
            assert 0 <= pip <= 1
            rows += 1
            equal += pip == 0.1
            if pip > 0.1:
                dst.write(trait + '\t' + line)
                selected += 1
    assert stat.st_size == source.stat().st_size and stat.st_mtime_ns == source.stat().st_mtime_ns
    tmp.replace(path)
    result = dict(trait=trait, source=str(source), resolved_source=str(source.resolve()),
                  source_bytes=stat.st_size, source_mtime_ns=stat.st_mtime_ns,
                  scanned_rows=rows, pip_gt_0_1=selected, pip_equal_0_1_excluded=equal,
                  output=path.name, sha256=digest(path))
    print(json.dumps(result), flush=True)
    return result


def extract(args):
    args.output.mkdir(parents=True, exist_ok=True)
    with concurrent.futures.ProcessPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(extract_trait, [(args.panel, args.output, t) for t in TRAITS]))
    (args.output/'extraction.json').write_text(json.dumps(dict(build='hg38', threshold='PIP > 0.1',
                                                              sources=records, completed_at=time.time()), indent=2)+'\n')


def compare(args):
    import numpy as np
    import polars as pl
    import pysam

    extraction = json.loads((args.output/'extraction.json').read_text())
    frames = []
    for record in extraction['sources']:
        path = args.output/record['output']
        assert digest(path) == record['sha256']
        frame = pl.read_csv(path, separator='\t', schema_overrides={'Chrom':pl.String,'Name':pl.String,'A1':pl.String,'A2':pl.String})
        assert frame.height == record['pip_gt_0_1'] and frame['PIP'].gt(.1).all()
        frames.append(frame)
    candidates = pl.concat(frames, how='diagonal_relaxed')
    assert candidates.select(['trait','Name']).unique().height == candidates.height
    fasta = pysam.FastaFile(str(args.fasta))
    keys = []
    for row in candidates.iter_rows(named=True):
        chrom = str(row['Chrom']).removeprefix('chr')
        pos, a1, a2 = int(row['Position']), row['A1'].upper(), row['A2'].upper()
        ref = alt = None
        effect_alt = None
        state = 'non_snv'
        if len(a1) == len(a2) == 1 and a1 in 'ACGT' and a2 in 'ACGT' and a1 != a2:
            reference = fasta.fetch('chr'+chrom, pos-1, pos).upper()
            if reference == a1:
                ref, alt, effect_alt, state = a1, a2, False, 'resolved_snv'
            elif reference == a2:
                ref, alt, effect_alt, state = a2, a1, True, 'resolved_snv'
            else:
                state = 'reference_mismatch'
        identity = f'{chrom}:{pos}:' + (f'{ref}>{alt}' if ref else '/'.join(sorted([a1,a2])))
        keys.append(dict(chrom=chrom,pos=pos,ref=ref,alt=alt,variant_key=identity,
                         allele_resolution=state,effect_allele_is_alt=effect_alt))
    candidates = candidates.hstack(pl.DataFrame(keys))
    source = pl.read_parquet(args.annotations)
    cols = ['chrom','pos','ref','alt']
    assert source.select(cols).unique().height == source.height
    score_cols = [c for c in source.columns if c.startswith('alphagenome_local_k562_') and c.endswith('_raw')]
    assert len(score_cols) == 4
    keep = cols + score_cols + ['alphagenome_local_status','avi_raw','avi_phred','avi_status']
    joined = candidates.join(source.select(keep), on=cols, how='left', validate='m:1', maintain_order='left')
    joined = joined.with_columns(pl.col('alphagenome_local_status').eq('complete').fill_null(False).alias('has_local_alphagenome'))
    available = joined.filter('has_local_alphagenome')
    for c, n in [('atac',1),('dnase',1),('chip_tf',306),('chip_histone',10)]:
        values = available['alphagenome_local_k562_'+c+'_raw']
        assert values.list.len().eq(n).all()
        assert np.isfinite(values.explode().to_numpy()).all()
    # Prior common-SNV union distinguishes candidates excluded by the significance
    # selection from variants outside that prior input set. No inferred P values.
    lookup = pl.scan_parquet(args.common).select(cols).join(
        joined.select(cols).drop_nulls().unique().lazy(),on=cols,how='semi').collect()
    joined = joined.join(lookup.with_columns(pl.lit(True).alias('in_prior_common_snv_union')),
                         on=cols,how='left',validate='m:1',maintain_order='left')
    joined = joined.with_columns(pl.col('in_prior_common_snv_union').fill_null(False))
    joined = joined.with_columns(
        pl.when(pl.col('has_local_alphagenome')).then(pl.lit('scored'))
        .when(pl.col('allele_resolution')=='non_snv').then(pl.lit('non_snv_not_in_snv_scoring_run'))
        .when(pl.col('allele_resolution')=='reference_mismatch').then(pl.lit('hg38_reference_mismatch'))
        .when(pl.col('in_prior_common_snv_union')).then(pl.lit('common_snv_outside_significant_scoring_set'))
        .otherwise(pl.lit('snv_outside_prior_common_input_union')).alias('coverage_status'),
        pl.min_horizontal(pl.col('A1Frq'),1-pl.col('A1Frq')).alias('gwfm_maf'))
    assert joined.height == candidates.height
    joined.write_parquet(args.output/'pip_gt_0_1_with_alphagenome.parquet',compression='zstd')
    flat = joined.drop(score_cols)
    flat.write_csv(args.output/'variant_trait_coverage.tsv',separator='\t')
    flat.filter(~pl.col('has_local_alphagenome')).write_csv(args.output/'missing_variant_trait_scores.tsv',separator='\t')
    summary = joined.group_by('trait').agg(pl.len().alias('pip_gt_0_1'),
        pl.col('has_local_alphagenome').sum().alias('with_alphagenome'),
        (~pl.col('has_local_alphagenome')).sum().alias('without_alphagenome'),
        (pl.col('allele_resolution')=='resolved_snv').sum().alias('snvs'),
        (pl.col('allele_resolution')=='non_snv').sum().alias('non_snvs'),
        (pl.col('coverage_status')=='common_snv_outside_significant_scoring_set').sum().alias('common_outside_significant'),
        (pl.col('coverage_status')=='snv_outside_prior_common_input_union').sum().alias('outside_common_union'),
        pl.col('GelmanRubin_R').gt(1.2).sum().alias('rhat_gt_1_2')).sort('trait')
    summary = summary.with_columns((100*pl.col('with_alphagenome')/pl.col('pip_gt_0_1')).alias('coverage_percent'))
    summary.write_csv(args.output/'trait_summary.tsv',separator='\t')
    assert flat.group_by('variant_key').agg(pl.col('has_local_alphagenome').n_unique()).get_column('has_local_alphagenome').max()==1
    unique = flat.group_by('variant_key', maintain_order=True).agg(
        *[pl.col(c).first() for c in ['chrom','pos','ref','alt','allele_resolution',
                                    'has_local_alphagenome','coverage_status','in_prior_common_snv_union']],
        pl.col('trait').unique().sort().str.join(';').alias('traits'),
        pl.col('trait').n_unique().alias('n_traits'),
        pl.col('Name').unique().sort().str.join(';').alias('gwfm_ids'),
        pl.col('A1').first().alias('representative_A1'),
        pl.col('A2').first().alias('representative_A2'),
        pl.col('PIP').max().alias('max_pip'),
        pl.col('gwfm_maf').min().alias('min_gwfm_maf'),
        pl.col('gwfm_maf').max().alias('max_gwfm_maf'),
        pl.col('GelmanRubin_R').max().alias('max_rhat'))
    unique.write_csv(args.output/'unique_variant_coverage.tsv',separator='\t')
    unique.filter(~pl.col('has_local_alphagenome')).write_csv(args.output/'missing_unique_variants.tsv',separator='\t')
    result = dict(build='hg38',threshold='PIP > 0.1',traits=14,
                  variant_trait_rows=joined.height,variant_trait_scored=int(joined['has_local_alphagenome'].sum()),
                  unique_variants=unique.height,unique_scored=int(unique['has_local_alphagenome'].sum()),
                  row_status_counts=dict(flat.group_by('coverage_status').len().iter_rows()),
                  unique_status_counts=dict(unique.group_by('coverage_status').len().iter_rows()),
                  annotation_source=str(args.annotations.resolve()),annotation_sha256=digest(args.annotations),
                  prior_common_union=str(args.common.resolve()),reference=str(args.fasta.resolve()),
                  finite_all_four_assays_checked=True,completed_at=time.time())
    (args.output/'coverage_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2));print(summary)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['extract','compare'])
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--panel',type=Path)
    p.add_argument('--annotations',type=Path)
    p.add_argument('--common',type=Path)
    p.add_argument('--fasta',type=Path)
    a=p.parse_args()
    {'extract':extract,'compare':compare}[a.mode](a)
