#!/usr/bin/env python3
"""Annotate common variant linkage table with GTEx eQTL and footprint types.

Reads the existing K562_comvar2grn.csv linkage table, enriches each variant with:
  1. GTEx SuSiE eQTL data (tissues, genes, PIP)
  2. Individual footprint type overlaps (ATAC_FP, DNase_FP, sc_FP, etc.)

Outputs:
  - K562_comvar2grn_annotated.csv  (full linkage table + new columns)
  - K562_comvar_variant_summary.csv (one row per variant, aggregated)

Usage:
    python scripts/annotate_comvar_gtex_footprints.py
    python scripts/annotate_comvar_gtex_footprints.py --gtex-pip-threshold 0.01
"""

import argparse
import gzip
import os
import re
import subprocess
import tempfile

import pandas as pd


# ── Footprint BED files and labels ──────────────────────────────────────────

FOOTPRINT_FILES = [
    ('K562.merged.hg38.bed', 'K562_FOODIE_merged'),
    ('K562.sc.hg38.bed', 'K562_FOODIE_sc'),
    ('GM12878.merged.hg38.bed', 'GM12878_FOODIE_merged'),
    ('K562.ATACFP.Foodie.hg38.bed', 'ATAC_FP'),
    ('K562.DNaseFP.ENCFF771QAQ.hg38.bed', 'DNase_FP'),
    ('K562.DNase.ENCFF274YGF.hg38.bed', 'DNase_peak'),
    ('K562.ATAC.ENCFF333TAT.bed.gz', 'ATAC_peak'),
    ('K562_Foodie_ATAC_merged_peaks.bed', 'ATAC_merged_peak'),
]

# FOODIE footprints only (for report display)
FOODIE_LABELS = ['K562_FOODIE_merged', 'K562_FOODIE_sc', 'GM12878_FOODIE_merged']


# ── GTEx varID parser ───────────────────────────────────────────────────────

_VARID_RE = re.compile(r'^(chr\w+)_(\d+)_([ACGTN]+)_([ACGTN]+)_b38$')


def parse_gtex_varid(var_id):
    """Parse GTEx varID_hg38 -> (chrom, pos_1based, ref, alt) or None."""
    m = _VARID_RE.match(var_id)
    if m:
        return m.group(1), int(m.group(2)), m.group(3), m.group(4)
    return None


# ── Load and filter GTEx ────────────────────────────────────────────────────

def load_gtex(gtex_path, variant_positions, pip_threshold=0.0):
    """Load GTEx eQTL data, filter to variant positions.

    Args:
        gtex_path: path to GTEx TSV (gzipped)
        variant_positions: set of (chrom, start_0based) tuples
        pip_threshold: minimum GTEx PIP to include

    Returns:
        DataFrame with columns: chr, start, varID_hg38, tissue, pip, gene_hgnc
    """
    print(f'  Reading GTEx eQTL data (filtering to {len(variant_positions)} positions)...')

    rows = []
    with gzip.open(gtex_path, 'rt') as f:
        header = f.readline().strip().split('\t')
        col_idx = {col: i for i, col in enumerate(header)}
        i_chr = col_idx['chr']
        i_start = col_idx['start']
        i_varid = col_idx['varID_hg38']
        i_tissue = col_idx['tissue']
        i_pip = col_idx['pip']
        i_gene = col_idx['gene_hgnc']

        for line in f:
            fields = line.strip().split('\t')
            chrom = fields[i_chr]
            start = int(fields[i_start])
            if (chrom, start) not in variant_positions:
                continue
            pip = float(fields[i_pip])
            if pip < pip_threshold:
                continue
            rows.append({
                'chr': chrom,
                'start': start,
                'varID_hg38': fields[i_varid],
                'tissue': fields[i_tissue],
                'gtex_pip': pip,
                'gtex_gene': fields[i_gene],
            })

    gtex = pd.DataFrame(rows)
    print(f'  GTEx: {len(gtex):,} entries matching {gtex["start"].nunique() if len(gtex) > 0 else 0} variant positions')
    return gtex


def aggregate_gtex(gtex_df, linkage_genes):
    """Aggregate GTEx per variant position into summary columns.

    Args:
        gtex_df: filtered GTEx DataFrame
        linkage_genes: dict mapping (chrom, start) -> set of TargetGene names

    Returns:
        DataFrame with one row per (chr, start), summary columns
    """
    if len(gtex_df) == 0:
        return pd.DataFrame(columns=[
            'Chromosome', 'Start', 'gtex_n_tissues', 'gtex_tissues',
            'gtex_max_pip', 'gtex_genes', 'gtex_n_genes', 'gtex_shared_gene'
        ])

    agg = gtex_df.groupby(['chr', 'start']).agg(
        gtex_n_tissues=('tissue', 'nunique'),
        gtex_tissues=('tissue', lambda x: ';'.join(sorted(x.unique()))),
        gtex_max_pip=('gtex_pip', 'max'),
        gtex_genes=('gtex_gene', lambda x: ';'.join(sorted(x.unique()))),
        gtex_n_genes=('gtex_gene', 'nunique'),
    ).reset_index()

    # Check gene concordance with ABC-FP linkage
    def check_shared(row):
        key = (row['chr'], row['start'])
        abc_genes = linkage_genes.get(key, set())
        if not abc_genes:
            return False
        gtex_gene_set = set(row['gtex_genes'].split(';'))
        return bool(abc_genes & gtex_gene_set)

    agg['gtex_shared_gene'] = agg.apply(check_shared, axis=1)
    agg = agg.rename(columns={'chr': 'Chromosome', 'start': 'Start'})
    return agg


# ── Footprint annotation ───────────────────────────────────────────────────

def annotate_footprint_types(variants_df, footprint_dir):
    """Annotate each variant with which footprint files it overlaps.

    Args:
        variants_df: DataFrame with Chromosome, Start, End, rsID (unique variants)
        footprint_dir: path to FOODIE footprints directory

    Returns:
        DataFrame with rsID + boolean columns per footprint type + footprint_types summary
    """
    result = variants_df[['rsID', 'Chromosome', 'Start', 'End']].copy()

    with tempfile.TemporaryDirectory() as tmpdir:
        # Write variant BED
        var_bed = os.path.join(tmpdir, 'variants.bed')
        bed_df = variants_df[['Chromosome', 'Start', 'End', 'rsID']].copy()
        bed_df = bed_df.sort_values(['Chromosome', 'Start'])
        bed_df.to_csv(var_bed, sep='\t', header=False, index=False)

        for fp_file, label in FOOTPRINT_FILES:
            fp_path = os.path.join(footprint_dir, fp_file)
            if not os.path.exists(fp_path):
                print(f'  Warning: {fp_file} not found, skipping')
                result[f'fp_{label}'] = False
                continue

            # bedtools intersect -a variants.bed -b footprint.bed -wa
            cmd = ['bedtools', 'intersect', '-a', var_bed, '-b', fp_path, '-wa']
            proc = subprocess.run(cmd, capture_output=True, text=True)

            if proc.returncode != 0:
                print(f'  Warning: bedtools failed for {fp_file}: {proc.stderr.strip()}')
                result[f'fp_{label}'] = False
                continue

            # Parse overlapping rsIDs
            overlapping = set()
            for line in proc.stdout.strip().split('\n'):
                if line:
                    fields = line.split('\t')
                    overlapping.add(fields[3])  # rsID column

            result[f'fp_{label}'] = result['rsID'].isin(overlapping)
            n_overlap = len(overlapping)
            print(f'  {label:20s}: {n_overlap:>4} / {len(result)} variants overlap')

    # Summary column
    fp_cols = [c for c in result.columns if c.startswith('fp_')]
    def make_fp_summary(row):
        types = [c.replace('fp_', '') for c in fp_cols if row[c]]
        return ';'.join(types) if types else 'merged_only'
    result['footprint_types'] = result.apply(make_fp_summary, axis=1)

    return result.drop(columns=['Chromosome', 'Start', 'End'])


# ── Main ────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--project-root', default='.', help='Project root directory')
    parser.add_argument('--linkage-table', default=None,
                        help='Input linkage table (default: results/K562_comvar2grn.csv)')
    parser.add_argument('--gtex-file', default=None,
                        help='GTEx eQTL file (default: data/GTEx/...)')
    parser.add_argument('--footprint-dir', default=None,
                        help='FOODIE footprints directory')
    parser.add_argument('--out-dir', default=None,
                        help='Output directory (default: results/comvar_gtex_footprint_annot)')
    parser.add_argument('--gtex-pip-threshold', type=float, default=0.0,
                        help='Minimum GTEx PIP to include (default: 0.0)')
    args = parser.parse_args()

    root = args.project_root
    linkage_path = args.linkage_table or os.path.join(root, 'results', 'K562_comvar2grn.csv')
    gtex_path = args.gtex_file or os.path.join(
        root, 'data', 'GTEx', 'GTEx_30tissues_hg38.SUSIE.cs.expressedTPM1.tsv.gz')
    fp_dir = args.footprint_dir or os.path.join(root, 'data', 'FOODIE_footprints')
    out_dir = args.out_dir or os.path.join(root, 'results', 'comvar_gtex_footprint_annot')
    os.makedirs(out_dir, exist_ok=True)

    # ── Step 1: Load linkage table ──────────────────────────────────────────
    print('=' * 62)
    print('  Annotate Common Variants with GTEx eQTL & Footprint Types')
    print('=' * 62)

    print('\nStep 1: Loading linkage table...')
    linkage = pd.read_csv(linkage_path)
    print(f'  Linkage table: {len(linkage):,} rows, {linkage["rsID"].nunique():,} unique variants')

    # Extract unique variants
    var_cols = ['rsID', 'Chromosome', 'Start', 'End', 'A1', 'A2']
    unique_vars = linkage[var_cols].drop_duplicates().reset_index(drop=True)
    print(f'  Unique variants: {len(unique_vars):,}')

    # ── Step 2: GTEx eQTL annotation ────────────────────────────────────────
    print('\nStep 2: GTEx eQTL annotation...')
    variant_positions = set(zip(unique_vars['Chromosome'], unique_vars['Start']))

    gtex = load_gtex(gtex_path, variant_positions, args.gtex_pip_threshold)

    # Allele matching
    if len(gtex) > 0:
        # Build allele lookup from linkage table
        allele_lookup = {}
        for _, row in unique_vars.iterrows():
            key = (row['Chromosome'], row['Start'])
            allele_lookup[key] = {row['A1'], row['A2']}

        # Parse GTEx alleles and filter for allele match
        def allele_match(row):
            parsed = parse_gtex_varid(row['varID_hg38'])
            if parsed is None:
                return False
            _, _, ref, alt = parsed
            key = (row['chr'], row['start'])
            expected = allele_lookup.get(key)
            if expected is None:
                return False
            return {ref, alt} == expected

        n_before = len(gtex)
        gtex = gtex[gtex.apply(allele_match, axis=1)].reset_index(drop=True)
        n_dropped = n_before - len(gtex)
        if n_dropped > 0:
            print(f'  Dropped {n_dropped} entries with allele mismatch')
        print(f'  After allele matching: {len(gtex):,} entries, '
              f'{gtex["start"].nunique() if len(gtex) > 0 else 0} variants')

    # Build linkage gene lookup for concordance check
    linkage_genes = {}
    for _, row in linkage[['Chromosome', 'Start', 'TargetGene']].dropna().iterrows():
        key = (row['Chromosome'], int(row['Start']))
        linkage_genes.setdefault(key, set()).add(row['TargetGene'])

    gtex_agg = aggregate_gtex(gtex, linkage_genes)

    # ── Step 3: Footprint type annotation ───────────────────────────────────
    print('\nStep 3: Footprint type annotation...')
    fp_annot = annotate_footprint_types(unique_vars, fp_dir)

    # ── Step 4: Merge onto linkage table ────────────────────────────────────
    print('\nStep 4: Merging annotations...')

    # GTEx: merge on Chromosome + Start (variant-level)
    if len(gtex_agg) > 0:
        linkage = linkage.merge(gtex_agg, on=['Chromosome', 'Start'], how='left')
    else:
        for col in ['gtex_n_tissues', 'gtex_tissues', 'gtex_max_pip',
                     'gtex_genes', 'gtex_n_genes', 'gtex_shared_gene']:
            linkage[col] = None

    # Footprint types: merge on rsID
    linkage = linkage.merge(fp_annot, on='rsID', how='left')

    # ── Step 5: Save outputs ────────────────────────────────────────────────
    print('\nStep 5: Saving outputs...')

    # Output 1: Annotated linkage table
    out_linkage = os.path.join(out_dir, 'K562_comvar2grn_annotated.csv')
    linkage.to_csv(out_linkage, index=False)
    print(f'  Annotated linkage table: {out_linkage}')
    print(f'    {len(linkage):,} rows, {linkage.shape[1]} columns')

    # Output 2: Variant-level summary
    fp_cols = [c for c in linkage.columns if c.startswith('fp_')]
    gtex_cols = ['gtex_n_tissues', 'gtex_tissues', 'gtex_max_pip',
                 'gtex_genes', 'gtex_n_genes', 'gtex_shared_gene']

    # Get all traits for per-trait PIP columns
    all_traits = sorted(linkage['trait'].unique())

    summary_rows = []
    for rsid, grp in linkage.groupby('rsID'):
        row = grp.iloc[0]
        traits = sorted(grp['trait'].unique())
        tfs = sorted(grp[['TF', 'TF_change']].drop_duplicates().apply(
            lambda r: f"{r['TF']}({r['TF_change']})", axis=1))
        gene = row.get('TargetGene', None)

        # Per-trait PIP (max PIP per trait for this variant)
        trait_pips = grp.groupby('trait')['PIP'].max()

        entry = {
            'rsID': rsid,
            'Chromosome': row['Chromosome'],
            'Start': int(row['Start']),
            'End': int(row['End']),
            'A1': row['A1'],
            'A2': row['A2'],
            'freq': row['freq'],
            'n_traits': len(traits),
            'max_PIP': grp['PIP'].max(),
            'traits': ';'.join(traits),
            'n_TFs': grp['TF'].nunique(),
            'TFs': ';'.join(tfs),
            'TargetGene': gene,
            'footprint_region': row['footprint_region'],
            'footprint_types': row.get('footprint_types', ''),
        }

        # Add per-trait PIP columns
        for trait in all_traits:
            entry[f'PIP_{trait}'] = trait_pips.get(trait, None)

        for col in fp_cols:
            entry[col] = row.get(col, False)
        for col in gtex_cols:
            entry[col] = row.get(col, None)

        summary_rows.append(entry)

    summary = pd.DataFrame(summary_rows)

    # Natural chromosome sort
    chrom_order = {f'chr{i}': i for i in range(1, 23)}
    chrom_order['chrX'] = 23
    chrom_order['chrY'] = 24
    summary['_sort'] = summary['Chromosome'].map(chrom_order)
    summary = summary.sort_values(['_sort', 'Start']).drop(columns=['_sort']).reset_index(drop=True)

    out_summary = os.path.join(out_dir, 'K562_comvar_variant_summary.csv')
    summary.to_csv(out_summary, index=False)
    print(f'  Variant summary: {out_summary}')
    print(f'    {len(summary):,} variants')

    # ── Step 6: Summary ─────────────────────────────────────────────────────
    print('\n' + '=' * 62)
    print('  Summary')
    print('=' * 62)

    # GTEx
    has_gtex = linkage['gtex_n_tissues'].notna()
    n_vars_gtex = linkage.loc[has_gtex, 'rsID'].nunique()
    print(f'\nGTEx eQTL:')
    print(f'  Variants with GTEx eQTL: {n_vars_gtex} / {linkage["rsID"].nunique()}')

    if n_vars_gtex > 0:
        gtex_summary = summary[summary['gtex_n_tissues'].notna()]
        print(f'  Median tissues per variant: {gtex_summary["gtex_n_tissues"].median():.0f}')
        print(f'  Max tissues per variant: {gtex_summary["gtex_n_tissues"].max():.0f}')
        n_shared = gtex_summary['gtex_shared_gene'].sum()
        print(f'  Gene concordance (GTEx gene = ABC-FP gene): {n_shared} / {len(gtex_summary)}')

        # Top tissues
        tissue_counts = {}
        for tissues in gtex_summary['gtex_tissues'].dropna():
            for t in tissues.split(';'):
                tissue_counts[t] = tissue_counts.get(t, 0) + 1
        top_tissues = sorted(tissue_counts.items(), key=lambda x: x[1], reverse=True)[:10]
        print(f'\n  Top GTEx tissues (by variant count):')
        for t, c in top_tissues:
            print(f'    {t:45s} {c:>4} variants')

    # Footprints
    print(f'\nFootprint types:')
    for _, label in FOOTPRINT_FILES:
        col = f'fp_{label}'
        if col in summary.columns:
            n = summary[col].sum()
            print(f'  {label:20s}: {n:>4} / {len(summary)} variants')

    # Footprint type combinations
    fp_type_counts = summary['footprint_types'].value_counts()
    print(f'\n  Footprint type combinations:')
    for combo, count in fp_type_counts.items():
        print(f'    {combo:50s} {count:>4}')

    # Spot check rs112233623
    rs_check = summary[summary['rsID'] == 'rs112233623']
    if len(rs_check) > 0:
        r = rs_check.iloc[0]
        print(f'\nSpot check rs112233623:')
        print(f'  Footprint types: {r["footprint_types"]}')
        print(f'  GTEx eQTL: {r.get("gtex_n_tissues", "N/A")} tissues')
        if pd.notna(r.get('gtex_genes')):
            print(f'  GTEx genes: {r["gtex_genes"]}')
            print(f'  Gene concordance: {r["gtex_shared_gene"]}')

    print(f'\nDone.')


if __name__ == '__main__':
    main()
