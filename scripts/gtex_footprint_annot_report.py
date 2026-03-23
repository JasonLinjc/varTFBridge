#!/usr/bin/env python3
"""Generate interactive HTML report for GTEx eQTL + Open Targets + footprint annotation."""

import ast
import json
import os
from collections import Counter

import pandas as pd

INPUT_SUMMARY = "results/comvar_gtex_footprint_annot/K562_comvar_variant_summary.csv"
INPUT_ANNOTATED = "results/comvar_gtex_footprint_annot/K562_comvar2grn_annotated.csv"
INPUT_OT_GWAS = "results/opentargets/K562_comvar_opentargets_gwas.csv"
INPUT_OT_INFO = "results/opentargets/K562_comvar_opentargets_info.csv"
INPUT_FULL957_OT_INFO = "results/opentargets/full_839_opentargets_info.csv"
INPUT_FULL957_GTEX = "results/opentargets/full_839_gtex_annotated.csv"
INPUT_RELIABLE_LINKS = "results/comvar_gtex_footprint_annot/K562_comvar_reliable_links.csv"
OUTPUT = "results/comvar_gtex_footprint_annot/gtex_footprint_annot_report.html"


def main():
    print("Loading data...")
    summary = pd.read_csv(INPUT_SUMMARY)
    annotated = pd.read_csv(INPUT_ANNOTATED)

    n_variants = len(summary)
    n_with_gtex = int(summary['gtex_n_tissues'].notna().sum())
    n_without_gtex = n_variants - n_with_gtex
    # GTEx with PIP > 0.1 (matching GWFM credible set threshold)
    n_with_gtex_pip01 = int((summary['gtex_max_pip'] > 0.1).sum())

    # ── Footprint data ──────────────────────────────────────────────────────
    # Only show FOODIE footprints (K562 merged, K562 sc, GM12878 merged)
    fp_labels = ['K562_FOODIE_merged', 'K562_FOODIE_sc', 'GM12878_FOODIE_merged']
    fp_counts = [int(summary[f'fp_{lbl}'].sum()) if f'fp_{lbl}' in summary.columns else 0 for lbl in fp_labels]
    fp_display = ['K562 FOODIE Merged', 'K562 FOODIE Single-cell', 'GM12878 FOODIE Merged']

    # Footprint type combinations (FOODIE only)
    def foodie_fp_types(row):
        types = [lbl for lbl in fp_labels if row.get(f'fp_{lbl}', False)]
        return ';'.join(types) if types else 'none'
    summary['foodie_fp_types'] = summary.apply(foodie_fp_types, axis=1)
    fp_combo_counts = summary['foodie_fp_types'].value_counts()
    fp_combo_labels = list(fp_combo_counts.index)
    fp_combo_vals = [int(v) for v in fp_combo_counts.values]

    # ── GTEx data ───────────────────────────────────────────────────────────
    gtex_vars = summary[summary['gtex_n_tissues'].notna()].copy()

    # Tissue distribution
    tissue_counter = Counter()
    for tissues in gtex_vars['gtex_tissues'].dropna():
        for t in tissues.split(';'):
            tissue_counter[t] += 1
    tissue_sorted = sorted(tissue_counter.items(), key=lambda x: x[1], reverse=True)
    tissue_names = [t.replace('_', ' ') for t, _ in tissue_sorted]
    tissue_vals = [c for _, c in tissue_sorted]

    # Tissue count distribution (how many tissues per variant)
    tissue_count_dist = gtex_vars['gtex_n_tissues'].value_counts().sort_index()
    tc_x = [int(x) for x in tissue_count_dist.index]
    tc_y = [int(y) for y in tissue_count_dist.values]

    # GTEx PIP distribution
    gtex_pip_vals = list(gtex_vars['gtex_max_pip'].dropna())

    # Gene concordance
    n_concordant = int(gtex_vars['gtex_shared_gene'].sum())
    n_discordant = len(gtex_vars) - n_concordant

    # Gene concordance details
    concordance_details = []
    for _, row in gtex_vars.iterrows():
        abc_gene = row.get('TargetGene', '')
        gtex_genes = row.get('gtex_genes', '')
        shared = row.get('gtex_shared_gene', False)
        concordance_details.append({
            'rsID': row['rsID'],
            'ABC_gene': abc_gene if pd.notna(abc_gene) else 'N/A',
            'GTEx_genes': gtex_genes if pd.notna(gtex_genes) else 'N/A',
            'concordant': shared,
            'n_tissues': int(row['gtex_n_tissues']),
            'max_pip': round(row['gtex_max_pip'], 4),
        })
    concordance_details.sort(key=lambda x: -x['max_pip'])

    # ── Open Targets data ──────────────────────────────────────────────────
    ot_info = pd.read_csv(INPUT_OT_INFO)
    ot_gwas = pd.read_csv(INPUT_OT_GWAS) if os.path.exists(INPUT_OT_GWAS) else pd.DataFrame()

    # Counts from full OT info file (250 variants, pre-credible-set filter)
    n_ot_found_all = int((ot_info['flag'] == 1).sum())
    n_ot_no_gwas_all = int((ot_info['flag'] == 0).sum())
    n_ot_not_found_all = int((ot_info['flag'] == -1).sum())

    # Counts restricted to the 224 summary variants
    ot_info_224 = ot_info[ot_info['rsID'].isin(summary['rsID'])]
    n_ot_found = int((ot_info_224['flag'] == 1).sum())
    n_ot_no_gwas = int((ot_info_224['flag'] == 0).sum())
    n_ot_not_found = int((ot_info_224['flag'] == -1).sum())
    n_ot_in_catalog = n_ot_found + n_ot_no_gwas  # found in OT regardless of GWAS CS
    # Note: n_ot_found counts variants present in any OT GWAS credible set (no PIP threshold)

    # OT group details for report annotation (restricted to 224 summary variants)
    # Merge allele frequency from linkage table
    linkage_freq = pd.read_csv("results/K562_comvar2grn.csv").groupby('rsID')['freq'].max().reset_index()
    ot_info_freq = ot_info_224.merge(linkage_freq, on='rsID', how='left')
    ot_info_freq['MAF'] = ot_info_freq['freq'].apply(lambda x: min(x, 1 - x) if pd.notna(x) else None)

    nf = ot_info_freq[ot_info_freq['flag'] == -1]
    nf_maf_median = round(float(nf['MAF'].median()), 4) if len(nf) > 0 else 0
    nf_n_rare = int((nf['MAF'] < 0.01).sum())
    nf_n_indel = int(nf.apply(lambda r: len(str(r['A1'])) > 1 or len(str(r['A2'])) > 1, axis=1).sum())

    nocs = ot_info_freq[ot_info_freq['flag'] == 0]
    nocs_maf_median = round(float(nocs['MAF'].median()), 4) if len(nocs) > 0 else 0

    found_maf_median = round(float(ot_info_freq[ot_info_freq['flag'] == 1]['MAF'].median()), 4)

    # Parse L2G genes and posterior probability from OT GWAS results
    def _parse_l2g_gene(val):
        try:
            rows = ast.literal_eval(val)
            if rows:
                return rows[0]['target']['approvedSymbol']
        except Exception:
            pass
        return None

    def _parse_pp(val):
        try:
            rows = ast.literal_eval(val)
            if rows:
                return rows[0]['posteriorProbability']
        except Exception:
            pass
        return None

    def _parse_l2g_score(val):
        try:
            rows = ast.literal_eval(val)
            if rows:
                return rows[0]['score']
        except Exception:
            pass
        return None

    # Filter OT GWAS to 224 summary variants only
    if len(ot_gwas) > 0:
        ot_gwas = ot_gwas[ot_gwas['rsID'].isin(summary['rsID'])].copy()
        ot_gwas['l2g_gene'] = ot_gwas['l2GPredictions.rows'].apply(_parse_l2g_gene)
        ot_gwas['l2g_score'] = ot_gwas['l2GPredictions.rows'].apply(_parse_l2g_score)
        ot_gwas['ot_pip'] = ot_gwas['locus.rows'].apply(_parse_pp)

        # Per-variant OT summary
        ot_per_var = ot_gwas.groupby('rsID').agg(
            ot_n_studies=('study.id', 'nunique'),
            ot_n_traits=('study.traitFromSource', 'nunique'),
            ot_max_pip=('ot_pip', 'max'),
            ot_l2g_genes=('l2g_gene', lambda x: ';'.join(sorted(set(str(v) for v in x.dropna())))),
        ).reset_index()
        summary = summary.merge(ot_per_var, on='rsID', how='left')
    else:
        summary['ot_n_studies'] = None
        summary['ot_n_traits'] = None
        summary['ot_max_pip'] = None
        summary['ot_l2g_genes'] = None

    # OT with PIP > 0.1 (matching GWFM credible set threshold)
    n_ot_found_pip01 = int((summary['ot_max_pip'] > 0.1).sum()) if 'ot_max_pip' in summary.columns else 0

    # Venn-style: GWFM vs GTEx vs OT overlap
    has_gtex_bool = summary['gtex_n_tissues'].notna()
    has_ot_bool = summary['ot_n_studies'].notna()
    n_gwfm_only = int((~has_gtex_bool & ~has_ot_bool).sum())
    n_gtex_only = int((has_gtex_bool & ~has_ot_bool).sum())
    n_ot_only = int((~has_gtex_bool & has_ot_bool).sum())
    n_gwfm_gtex = int((has_gtex_bool & ~has_ot_bool).sum())
    n_gwfm_ot = int((~has_gtex_bool & has_ot_bool).sum())
    n_gtex_ot = int((has_gtex_bool & has_ot_bool).sum())
    n_all_three = int((has_gtex_bool & has_ot_bool).sum())
    # Exclusive counts for Venn
    n_only_gwfm = int((~has_gtex_bool & ~has_ot_bool).sum())
    n_only_gtex = int((has_gtex_bool & ~has_ot_bool).sum())
    n_only_ot = int((~has_gtex_bool & has_ot_bool).sum())
    n_gtex_and_ot = int((has_gtex_bool & has_ot_bool).sum())
    n_with_any_external = int((has_gtex_bool | has_ot_bool).sum())

    # PIP > 0.1 filtered overlap counts
    has_gtex_pip01 = summary['gtex_max_pip'] > 0.1
    has_ot_pip01 = summary['ot_max_pip'] > 0.1 if 'ot_max_pip' in summary.columns else pd.Series(False, index=summary.index)
    n_with_any_external_pip01 = int((has_gtex_pip01 | has_ot_pip01).sum())

    # L2G gene concordance with ABC-FP
    ot_vars_with_gene = summary[(summary['ot_l2g_genes'].notna()) & (summary['TargetGene'].notna())].copy()
    def _ot_gene_match(row):
        abc_gene = str(row['TargetGene'])
        ot_genes = set(row['ot_l2g_genes'].split(';'))
        return abc_gene in ot_genes
    if len(ot_vars_with_gene) > 0:
        ot_vars_with_gene['ot_gene_match'] = ot_vars_with_gene.apply(_ot_gene_match, axis=1)
        n_ot_gene_concordant = int(ot_vars_with_gene['ot_gene_match'].sum())
        n_ot_gene_total = len(ot_vars_with_gene)
    else:
        n_ot_gene_concordant = 0
        n_ot_gene_total = 0

    # Top OT traits
    if len(ot_gwas) > 0:
        ot_trait_counts = ot_gwas['study.traitFromSource'].value_counts().head(15)
        ot_trait_names = [str(t)[:50] for t in ot_trait_counts.index]
        ot_trait_vals = [int(v) for v in ot_trait_counts.values]
    else:
        ot_trait_names = []
        ot_trait_vals = []

    # OT PIP distribution
    ot_pip_vals = list(summary['ot_max_pip'].dropna())

    # ── Chromosome distribution ─────────────────────────────────────────────
    chr_order = [f'chr{i}' for i in range(1, 23)] + ['chrX']
    chr_counts_s = summary['Chromosome'].value_counts()
    chr_x = [c for c in chr_order if c in chr_counts_s.index]
    chr_y = [int(chr_counts_s[c]) for c in chr_x]

    # GTEx per chromosome
    chr_gtex = gtex_vars['Chromosome'].value_counts()
    chr_y_gtex = [int(chr_gtex.get(c, 0)) for c in chr_x]

    # ── PIP comparison ──────────────────────────────────────────────────────
    # For variants with both erythroid and GTEx PIP
    pip_compare = gtex_vars[['rsID', 'max_PIP', 'gtex_max_pip']].dropna()
    pip_ery = list(pip_compare['max_PIP'])
    pip_gtex = list(pip_compare['gtex_max_pip'])
    pip_rsids = list(pip_compare['rsID'])

    # ── Footprint vs GTEx cross-tab ─────────────────────────────────────────
    # For each footprint type, how many variants have GTEx eQTL
    fp_gtex_cross = []
    for lbl, display in zip(fp_labels, fp_display):
        col = f'fp_{lbl}'
        has_fp = summary[col]
        has_gtex = summary['gtex_n_tissues'].notna()
        both = (has_fp & has_gtex).sum()
        fp_only = (has_fp & ~has_gtex).sum()
        gtex_only = (~has_fp & has_gtex).sum()
        neither = (~has_fp & ~has_gtex).sum()
        fp_gtex_cross.append({
            'label': display,
            'both': int(both), 'fp_only': int(fp_only),
            'gtex_only': int(gtex_only), 'neither': int(neither),
            'total_fp': int(has_fp.sum()),
            'pct_gtex': round(both / has_fp.sum() * 100, 1) if has_fp.sum() > 0 else 0,
        })

    # ── TF change distribution by footprint type ────────────────────────────
    tf_change_counts = annotated['TF_change'].value_counts()
    tf_change_labels = list(tf_change_counts.index)
    tf_change_vals = [int(v) for v in tf_change_counts.values]

    # ── Top target genes ────────────────────────────────────────────────────
    gene_counts = summary['TargetGene'].value_counts().head(20)
    gene_names = list(gene_counts.index)
    gene_vals = [int(v) for v in gene_counts.values]

    # ── Erythroid PIP distribution ───────────────────────────────────────────
    ery_pip_vals = list(summary['max_PIP'].dropna())

    # Per-trait PIP data
    pip_trait_cols = [c for c in summary.columns if c.startswith('PIP_')]
    all_traits = [c.replace('PIP_', '') for c in pip_trait_cols]

    # Per-trait variant counts (how many variants in each trait)
    trait_var_counts = {t: int(summary[f'PIP_{t}'].notna().sum()) for t in all_traits}
    trait_names_sorted = sorted(all_traits, key=lambda t: trait_var_counts[t], reverse=True)
    trait_counts_sorted = [trait_var_counts[t] for t in trait_names_sorted]

    # Per-trait mean PIP (among variants present in that trait)
    trait_mean_pips = {}
    for t in all_traits:
        vals = summary[f'PIP_{t}'].dropna()
        trait_mean_pips[t] = round(float(vals.mean()), 4) if len(vals) > 0 else 0

    # ── Full TFBS-altering set comparison data ────────────────────────────────
    full957_ot_info = pd.read_csv(INPUT_FULL957_OT_INFO) if os.path.exists(INPUT_FULL957_OT_INFO) else None
    full957_gtex = pd.read_csv(INPUT_FULL957_GTEX) if os.path.exists(INPUT_FULL957_GTEX) else None

    # Derive full set size from OT info file (covers all TFBS-altering variants)
    n_full957 = len(full957_ot_info) if full957_ot_info is not None else 0
    if full957_ot_info is not None:
        n_full_ot_found = int((full957_ot_info['flag'] == 1).sum())
        n_full_ot_no_cs = int((full957_ot_info['flag'] == 0).sum())
        n_full_ot_not_found = int((full957_ot_info['flag'] == -1).sum())
        pct_full_ot = round(n_full_ot_found / n_full957 * 100, 1)
    else:
        n_full_ot_found = n_full_ot_no_cs = n_full_ot_not_found = 0
        pct_full_ot = 0

    if full957_gtex is not None:
        n_full_gtex = int(full957_gtex['gtex_n_tissues'].notna().sum())
        pct_full_gtex = round(n_full_gtex / n_full957 * 100, 1)
    else:
        n_full_gtex = 0
        pct_full_gtex = 0

    pct_cs_ot = round(n_ot_found / n_variants * 100, 1)
    pct_cs_gtex = round(n_with_gtex / n_variants * 100, 1)

    # ── ABC.Score > 0.015 filter (paper-matching) ────────────────────────────
    abc_path = "results/var2gene_results/K562_comvar_ABC-FP-Max.csv"
    if os.path.exists(abc_path):
        abc_fp = pd.read_csv(abc_path)
        abc_pass = set(abc_fp[abc_fp['ABC.Score'] > 0.015]['rsID'].unique())
        n_abc_filtered = len(abc_pass & set(summary['rsID']))
        n_abc_genes = summary[summary['rsID'].isin(abc_pass)]['TargetGene'].nunique()
        n_abc_lost = n_variants - n_abc_filtered
    else:
        n_abc_filtered = n_variants
        n_abc_genes = 0
        n_abc_lost = 0

    # ── Variant–TF pair stats (paper-matching) ─────────────────────────────
    n_vartf_pairs = len(annotated[['rsID', 'TF']].drop_duplicates())

    # ── Variant description stats ────────────────────────────────────────────
    n_unique_tfs = annotated['TF'].nunique()
    n_unique_genes = summary['TargetGene'].nunique()
    n_footprints = annotated['footprint_region'].nunique()
    n_erythroid_traits = annotated['trait'].nunique()
    median_n_traits = summary['n_traits'].median()
    median_pip = round(float(summary['max_PIP'].median()), 3)

    # ── Reliable links data ──────────────────────────────────────────────────
    reliable_links = pd.read_csv(INPUT_RELIABLE_LINKS) if os.path.exists(INPUT_RELIABLE_LINKS) else None
    if reliable_links is not None:
        rl_tier_counts = reliable_links['tier'].value_counts()
        n_tier_gold = int(rl_tier_counts.get('Tier 1 (Gold)', 0))
        n_tier_silver = int(rl_tier_counts.get('Tier 2 (Silver)', 0))
        n_tier_bronze = int(rl_tier_counts.get('Tier 3 (Bronze)', 0))
        n_tier_untiered = int(rl_tier_counts.get('Untiered', 0))
        n_tiered_total = n_tier_gold + n_tier_silver + n_tier_bronze

        # Build table data for all tiered variants
        rl_table_data = []
        for _, r in reliable_links[reliable_links['tier'] != 'Untiered'].iterrows():
            conc_parts = []
            if r.get('gtex_gene_concordant'):
                conc_parts.append(f"GTEx({int(r['gtex_n_tissues'])}t)")
            if r.get('ot_gene_concordant'):
                s = r.get('ot_l2g_score')
                conc_parts.append(f"OT(L2G={s:.2f})" if pd.notna(s) else "OT")
            conc_str = ', '.join(conc_parts) if conc_parts else '-'

            tier_short = r['tier'].split('(')[1].rstrip(')') if '(' in r['tier'] else r['tier']
            tier_color = {'Gold': '#f39c12', 'Silver': '#95a5a6', 'Bronze': '#cd7f32'}.get(tier_short, '#bdc3c7')

            rl_table_data.append({
                'rsID': r['rsID'],
                'chr': r['Chromosome'],
                'pos': int(r['Position']),
                'gene': r['TargetGene'] if pd.notna(r['TargetGene']) else '-',
                'pip': round(r['max_PIP'], 4),
                'n_traits': int(r['n_traits']),
                'n_func_tfs': int(r['n_functional_TFs']),
                'func_tfs': r['functional_TFs'] if pd.notna(r['functional_TFs']) else '-',
                'gwfm_traits': r['GWFM_traits'] if pd.notna(r.get('GWFM_traits')) else '-',
                'abc': round(r['ABC_max'], 4) if pd.notna(r['ABC_max']) else '-',
                'gtex_n_tissues': int(r['gtex_n_tissues']) if pd.notna(r['gtex_n_tissues']) else 0,
                'gtex_tissues': r['gtex_tissues'].replace(';', '; ') if pd.notna(r.get('gtex_tissues')) and r.get('gtex_tissues') else '-',
                'gtex_conc': bool(r.get('gtex_gene_concordant', False)),
                'ot_l2g_gene': r['ot_l2g_gene'] if pd.notna(r.get('ot_l2g_gene')) else '-',
                'ot_l2g_score': round(float(r['ot_l2g_score']), 2) if pd.notna(r.get('ot_l2g_score')) else '-',
                'ot_conc': bool(r.get('ot_gene_concordant', False)),
                'ot_traits': r['ot_traits'] if pd.notna(r.get('ot_traits')) and r.get('ot_traits') else '-',
                'concordance': conc_str,
                'tier': tier_short,
                'tier_color': tier_color,
            })
    else:
        n_tier_gold = n_tier_silver = n_tier_bronze = n_tier_untiered = 0
        n_tiered_total = 0
        rl_table_data = []

    # ── Variant table data (top 30 by PIP) ──────────────────────────────────
    top_vars = summary.nlargest(30, 'max_PIP')
    table_data = []
    for _, row in top_vars.iterrows():
        # Per-trait PIPs for this variant
        trait_pips = {}
        for t in all_traits:
            v = row.get(f'PIP_{t}')
            trait_pips[t] = round(float(v), 4) if pd.notna(v) else None

        table_data.append({
            'rsID': row['rsID'],
            'chr': row['Chromosome'],
            'pos': int(row['Start']),
            'gene': row['TargetGene'] if pd.notna(row['TargetGene']) else '-',
            'pip': round(row['max_PIP'], 4),
            'n_traits': int(row['n_traits']),
            'n_tfs': int(row['n_TFs']),
            'fp_types': row['foodie_fp_types'],
            'gtex_tissues': int(row['gtex_n_tissues']) if pd.notna(row['gtex_n_tissues']) else 0,
            'gtex_genes': row['gtex_genes'] if pd.notna(row['gtex_genes']) else '-',
            'gtex_shared': bool(row['gtex_shared_gene']) if pd.notna(row['gtex_shared_gene']) else False,
            'trait_pips': trait_pips,
            'ot_studies': int(row['ot_n_studies']) if pd.notna(row.get('ot_n_studies')) else 0,
            'ot_l2g': row['ot_l2g_genes'] if pd.notna(row.get('ot_l2g_genes')) else '-',
            'ot_pip': round(float(row['ot_max_pip']), 4) if pd.notna(row.get('ot_max_pip')) else 0,
        })

    # ── Helper: PIP heatmap color ────────────────────────────────────────────
    def _pip_color(val):  # noqa: E301
        if val is None:
            return '#f5f5f5'
        if val >= 0.9:
            return '#1a5276'
        if val >= 0.7:
            return '#2980b9'
        if val >= 0.5:
            return '#5dade2'
        if val >= 0.3:
            return '#aed6f1'
        if val >= 0.1:
            return '#d6eaf8'
        return '#ebf5fb'

    # Pre-build PIP cells HTML for each table row
    for r in table_data:
        pip_cells = []
        for t in all_traits:
            val = r['trait_pips'].get(t)
            color = _pip_color(val)
            text_color = '#fff' if val is not None and val >= 0.7 else '#333'
            display = '' if val is None else f'{val:.2f}'
            title = f'{t}: {val if val is not None else "-"}'
            pip_cells.append(
                f'<td style="background:{color};color:{text_color};text-align:center;'
                f'font-size:10px;padding:2px" title="{title}">{display}</td>'
            )
        r['pip_cells_html'] = ''.join(pip_cells)

    # ── Build HTML ──────────────────────────────────────────────────────────
    print("Generating HTML report...")

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>GTEx eQTL & Footprint Annotation Report</title>
    <script src="https://cdn.plot.ly/plotly-latest.min.js"></script>
    <style>
        body {{
            font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif;
            margin: 0; padding: 20px; background: #f5f6fa; color: #2c3e50;
        }}
        .container {{ max-width: 1400px; margin: 0 auto; }}
        h1 {{ text-align: center; color: #2c3e50; margin-bottom: 5px; font-size: 26px; }}
        .subtitle {{ text-align: center; color: #7f8c8d; margin-bottom: 30px; font-size: 13px; }}
        .stats-grid {{
            display: grid; grid-template-columns: repeat(auto-fit, minmax(180px, 1fr));
            gap: 12px; margin-bottom: 25px;
        }}
        .stat-card {{
            background: white; border-radius: 10px; padding: 18px;
            box-shadow: 0 2px 8px rgba(0,0,0,0.07); text-align: center;
        }}
        .stat-card .value {{ font-size: 26px; font-weight: 700; }}
        .stat-card .label {{ font-size: 12px; color: #7f8c8d; margin-top: 4px; }}
        .stat-card.green .value {{ color: #27ae60; }}
        .stat-card.blue .value {{ color: #2980b9; }}
        .stat-card.orange .value {{ color: #e67e22; }}
        .stat-card.red .value {{ color: #c0392b; }}
        .stat-card.purple .value {{ color: #8e44ad; }}
        .plot-box {{
            background: white; border-radius: 10px; padding: 20px;
            box-shadow: 0 2px 8px rgba(0,0,0,0.07); margin-bottom: 18px;
        }}
        .plot-title {{ font-size: 17px; font-weight: 600; margin-bottom: 6px; }}
        .plot-desc {{ font-size: 12px; color: #7f8c8d; margin-bottom: 12px; }}
        .row {{ display: grid; grid-template-columns: 1fr 1fr; gap: 18px; }}
        .row3 {{ display: grid; grid-template-columns: 1fr 1fr 1fr; gap: 18px; }}
        table.data-table {{
            width: 100%; border-collapse: collapse; font-size: 12px; margin-top: 10px;
        }}
        table.data-table th {{
            background: #f8f9fa; padding: 8px 6px; text-align: left;
            border-bottom: 2px solid #dee2e6; font-weight: 600; position: sticky; top: 0;
        }}
        table.data-table td {{
            padding: 6px; border-bottom: 1px solid #ecf0f1; white-space: nowrap;
        }}
        table.data-table tr:hover {{ background: #f0f7ff; }}
        .badge {{
            display: inline-block; padding: 2px 6px; border-radius: 4px;
            font-size: 10px; font-weight: 600;
        }}
        .badge-yes {{ background: #d5f5e3; color: #196f3d; }}
        .badge-no {{ background: #fadbd8; color: #922b21; }}
        .scrollable {{ max-height: 500px; overflow-y: auto; }}
        @media (max-width: 900px) {{ .row, .row3 {{ grid-template-columns: 1fr; }} }}
    </style>
</head>
<body>
<div class="container">
    <h1>GTEx eQTL, Open Targets & Footprint Annotation Report</h1>
    <p class="subtitle">varTFBridge K562 Common Variants | {n_variants} variants | GTEx SuSiE 30 tissues | Open Targets GWAS</p>

    <!-- Variant description -->
    <div class="plot-box" style="margin-bottom:18px;">
        <div class="plot-title">Variant Set Description</div>
        <div style="font-size:13px;line-height:1.8;color:#34495e;">
            <b>{n_variants} common variants</b> from genome-wide fine-mapping (GWFM) of
            <b>{n_erythroid_traits} erythroid traits</b> (HC, HLDRC, HLSRP, HP, IRF, MCH, MCHC, MCV, MSCV, RBC, RBCDW, RC, RP)
            in the UK Biobank (<a href="https://doi.org/10.1101/2024.07.18.24310667" target="_blank">Wu et al. 2024</a>).
            <br><b>Filtering chain:</b>
            <span style="color:#7f8c8d">1,087 variants in K562 FOODIE footprints</span>
            &rarr; <span style="color:#7f8c8d">{n_full957} with predicted TFBS alteration (JASPAR 2024, FIMO p&lt;10<sup>-4</sup>)</span>
            &rarr; <span style="color:#7f8c8d">{n_variants} in erythroid credible sets</span> (PEP_cs not NaN + TF_change &ne; Unchange)
            &rarr; <b>{n_abc_filtered} with ABC.Score &gt; 0.015</b> ({n_abc_lost} weak enhancer-gene links removed).<br>
            The final <b>{n_abc_filtered}</b> variants alter <b>{n_vartf_pairs:,} predicted binding sites</b>
            across <b>{n_unique_tfs} TFs</b>, linked to <b>{n_abc_genes} target genes</b> via ABC-FP-Max.
            Each variant is associated with a median of {median_n_traits:.0f} erythroid traits
            (max&nbsp;PIP median&nbsp;=&nbsp;{median_pip}).
            This report uses the pre-ABC-filter set ({n_variants} variants) for annotation;
            the ABC-filtered set ({n_abc_filtered} variants, {n_abc_genes} genes) matches the manuscript.
        </div>
    </div>

    <!-- Summary cards -->
    <div class="stats-grid">
        <div class="stat-card blue" title="Variants in erythroid credible sets (PEP_cs not NaN) that overlap K562 FOODIE footprints and alter TF binding">
            <div class="value">{n_variants}</div><div class="label">Credible Set at Footprints</div>
            <div style="font-size:10px;color:#7f8c8d;margin-top:4px">GWFM credible set variants with TFBS alteration at K562 FOODIE footprints (pre-ABC filter; {n_abc_filtered} after ABC.Score&gt;0.015)</div>
        </div>
        <div class="stat-card green" title="Variants that are also eQTLs in at least one GTEx tissue (SuSiE fine-mapping, 30 tissues)">
            <div class="value">{n_with_gtex_pip01}<span style="font-size:14px;color:#7f8c8d"> / {n_variants}</span></div><div class="label">With GTEx eQTL (PIP&gt;0.1)</div>
            <div style="font-size:10px;color:#7f8c8d;margin-top:4px">{n_with_gtex_pip01} of {n_variants} are GTEx eQTLs with PIP&gt;0.1 ({n_with_gtex} at any PIP)</div>
        </div>
        <div class="stat-card purple" title="Variants found in Open Targets in at least one GWAS credible set with posterior probability > 0.1">
            <div class="value">{n_ot_found_pip01}<span style="font-size:14px;color:#7f8c8d"> / {n_variants}</span></div><div class="label">In OT GWAS CS (PIP&gt;0.1)</div>
            <div style="font-size:10px;color:#7f8c8d;margin-top:4px">{n_ot_found_pip01} of {n_variants} in OT GWAS credible set with PIP&gt;0.1 ({n_ot_found} at any PIP)</div>
        </div>
        <div class="stat-card orange" title="Variants with at least one form of external evidence at PIP > 0.1 (GTEx eQTL or Open Targets GWAS credible set)">
            <div class="value">{n_with_any_external_pip01}<span style="font-size:14px;color:#7f8c8d"> / {n_variants}</span></div><div class="label">GTEx or OT (PIP&gt;0.1)</div>
            <div style="font-size:10px;color:#7f8c8d;margin-top:4px">{n_with_any_external_pip01} of {n_variants} with external evidence at PIP&gt;0.1 ({n_with_any_external} at any PIP)</div>
        </div>
        <div class="stat-card green" title="Among GTEx eQTL variants, the number where the GTEx target gene matches the ABC-FP-Max target gene">
            <div class="value">{n_concordant}<span style="font-size:14px;color:#7f8c8d"> / {n_with_gtex}</span></div><div class="label">GTEx Gene Conc.</div>
            <div style="font-size:10px;color:#7f8c8d;margin-top:4px">{n_concordant} of {n_with_gtex} eQTL variants: GTEx target gene matches ABC-FP-Max gene</div>
        </div>
        <div class="stat-card purple" title="Among OT variants with L2G predictions, the number where the OT Locus2Gene top gene matches the ABC-FP-Max target gene">
            <div class="value">{n_ot_gene_concordant}<span style="font-size:14px;color:#7f8c8d"> / {n_ot_gene_total}</span></div><div class="label">OT L2G Gene Conc.</div>
            <div style="font-size:10px;color:#7f8c8d;margin-top:4px">{n_ot_gene_concordant} of {n_ot_gene_total} OT variants: L2G top gene matches ABC-FP-Max gene</div>
        </div>
    </div>

    <!-- Plot 1: Footprint type coverage -->
    <div class="plot-box">
        <div class="plot-title">1. FOODIE Footprint Coverage</div>
        <div class="plot-desc">How many of the {n_variants} credible-set variants overlap each FOODIE footprint type. K562 FOODIE Merged = bulk ATAC/DNase footprints; K562 FOODIE SC = single-cell footprints; GM12878 FOODIE Merged = lymphoblastoid bulk footprints. A variant can overlap multiple types.</div>
        <div id="plot-fp-coverage" style="height:350px;"></div>
    </div>

    <!-- Plot 2: GWFM vs GTEx vs OT overlap -->
    <div class="row">
        <div class="plot-box">
            <div class="plot-title">2. External Evidence Overlap</div>
            <div class="plot-desc">Breakdown of {n_variants} variants by external evidence. "GWFM only" = no GTEx eQTL or OT GWAS CS support; "GTEx only" = eQTL in &ge;1 GTEx tissue but not in any OT GWAS CS; "OT only" = in OT GWAS CS but not a GTEx eQTL; "GTEx + OT" = both. All variants are already in GWFM erythroid credible sets.</div>
            <div id="plot-venn" style="height:350px;"></div>
            <div style="margin-top:12px;padding:12px 16px;background:#f8f9fa;border-radius:8px;font-size:12px;line-height:1.7">
                <b>Group descriptions:</b><br>
                <span style="color:#3498db;font-weight:600">GWFM only ({n_only_gwfm})</span>:
                Variant is in our erythroid GWFM credible set but has no independent external support &mdash;
                neither a GTEx eQTL nor in any Open Targets GWAS credible set. These rely solely on our fine-mapping.<br>
                <span style="color:#27ae60;font-weight:600">GTEx only ({n_only_gtex})</span>:
                Variant is a GTEx eQTL (SuSiE fine-mapped in &ge;1 of 30 tissues) but not found in any OT GWAS credible set.
                Supports a regulatory role via gene expression, even without independent GWAS replication.<br>
                <span style="color:#8e44ad;font-weight:600">OT only ({n_only_ot})</span>:
                Variant appears in &ge;1 Open Targets GWAS credible set (independently fine-mapped in other published GWAS)
                but is not a GTEx eQTL. External GWAS evidence without expression-level support.<br>
                <span style="color:#e67e22;font-weight:600">GTEx + OT ({n_gtex_and_ot})</span>:
                Variant has both GTEx eQTL evidence and OT GWAS credible set membership &mdash; the strongest external
                validation, supported by both expression and independent GWAS fine-mapping.<br>
                <b>Note:</b> &ldquo;OT&rdquo; here means present in an OT <b>GWAS credible set</b> (flag=1).
                Of {n_variants} variants, {n_ot_in_catalog} ({round(n_ot_in_catalog/n_variants*100, 1)}%) exist in the
                OT variant catalog ({n_ot_found} in a GWAS CS + {n_ot_no_gwas} with no CS);
                {n_ot_not_found} are absent from OT entirely.
            </div>
        </div>
        <div class="plot-box">
            <div class="plot-title">3. Open Targets Query Status</div>
            <div class="plot-desc">Results of querying each variant against the Open Targets platform. "GWAS Credible Set" = variant is independently fine-mapped in &ge;1 published GWAS study and placed in a credible set on OT. "No GWAS CS" = variant exists in OT but was not fine-mapped as potentially causal. "Not in OT" = variant absent from OT's catalog (often rare or indel variants).</div>
            <div id="plot-ot-status" style="height:350px;"></div>
            <div style="margin-top:12px;padding:12px 16px;background:#f8f9fa;border-radius:8px;font-size:12px;line-height:1.7">
                <b>Group descriptions:</b><br>
                <span style="color:#8e44ad;font-weight:600">GWAS Credible Set ({n_ot_found})</span>:
                Variant found in Open Targets AND included in at least one GWAS credible set from independent studies
                (median MAF = {found_maf_median}). Provides external validation of the GWFM fine-mapping signal.<br>
                <span style="color:#f39c12;font-weight:600">No GWAS CS ({n_ot_no_gwas})</span>:
                Variant exists in Open Targets but is not in any GWAS credible set &mdash; other GWAS studies did not
                fine-map it as potentially causal (median MAF = {nocs_maf_median}).<br>
                <span style="color:#95a5a6;font-weight:600">Not in OT ({n_ot_not_found})</span>:
                Variant not found in Open Targets by either variant ID or rsID search (median MAF = {nf_maf_median}).
                Includes {nf_n_rare} low-frequency variants (MAF&lt;1%) and {nf_n_indel} indels where allele representation
                may differ between databases. These variants are absent from OT&rsquo;s variant catalog entirely.
            </div>
        </div>
    </div>

    <!-- Plot 4 & 5: Gene concordance -->
    <div class="row">
        <div class="plot-box">
            <div class="plot-title">4. GTEx Gene Concordance</div>
            <div class="plot-desc">For {n_with_gtex} variants with GTEx eQTL evidence: does any GTEx target gene match the ABC-FP-Max predicted target gene? Concordance validates that the variant-to-gene link from our enhancer model is independently supported by expression QTL data.</div>
            <div id="plot-concordance" style="height:350px;"></div>
        </div>
        <div class="plot-box">
            <div class="plot-title">5. OT L2G Gene Concordance</div>
            <div class="plot-desc">For {n_ot_gene_total} variants with OT Locus2Gene (L2G) predictions: does the OT L2G top-scoring gene match our ABC-FP-Max target gene? L2G is OT's machine-learning model that maps GWAS loci to likely causal genes using functional genomics features.</div>
            <div id="plot-ot-concordance" style="height:350px;"></div>
        </div>
    </div>

    <!-- Plot 6 & 7: GTEx tissues -->
    <div class="row">
        <div class="plot-box">
            <div class="plot-title">6. GTEx Tissues per Variant</div>
            <div class="plot-desc">Among {n_with_gtex} eQTL variants: how many of the 30 GTEx tissues is each variant an eQTL in? Variants active in many tissues are likely ubiquitous regulatory variants, while tissue-specific eQTLs may reflect cell-type-specific mechanisms.</div>
            <div id="plot-tissue-count" style="height:380px;"></div>
        </div>
        <div class="plot-box">
            <div class="plot-title">7. GTEx Max PIP Distribution</div>
            <div class="plot-desc">Distribution of the maximum GTEx SuSiE posterior inclusion probability (PIP) across all tissues for each eQTL variant. Higher PIP indicates stronger fine-mapping evidence that the variant is a causal eQTL (PIP &gt; 0.1 used as threshold in summary cards).</div>
            <div id="plot-gtex-pip" style="height:380px;"></div>
        </div>
    </div>

    <!-- Plot 8: GTEx tissue breakdown -->
    <div class="plot-box">
        <div class="plot-title">8. GTEx Tissue Breakdown</div>
        <div class="plot-desc">Per-tissue breakdown: how many of the {n_with_gtex} eQTL variants are active in each of the 30 GTEx tissues (SuSiE fine-mapping). Blood and related tissues are expected to rank highest for erythroid GWAS variants.</div>
        <div id="plot-tissue-bar" style="height:650px;"></div>
    </div>

    <!-- Plot 9: OT top traits -->
    <div class="plot-box">
        <div class="plot-title">9. Open Targets Top GWAS Traits</div>
        <div class="plot-desc">Top 15 most frequently occurring GWAS traits in the Open Targets credible sets that contain our variants. Counts reflect the number of credible-set entries (a variant can appear in multiple studies/traits). Erythroid and blood-related traits are expected to dominate.</div>
        <div id="plot-ot-traits" style="height:500px;"></div>
    </div>

    <!-- Plot 10 & 11: PIP comparisons -->
    <div class="row">
        <div class="plot-box">
            <div class="plot-title">10. GWFM PIP vs GTEx PIP</div>
            <div class="plot-desc">Scatter plot comparing each variant's maximum GWFM erythroid PIP (x-axis) with its maximum GTEx eQTL PIP (y-axis). Points near the diagonal indicate concordant fine-mapping confidence between erythroid GWAS and eQTL studies. Dashed line = y=x.</div>
            <div id="plot-pip-scatter" style="height:400px;"></div>
        </div>
        <div class="plot-box">
            <div class="plot-title">11. GWFM PIP vs Open Targets PIP</div>
            <div class="plot-desc">Scatter plot comparing each variant's maximum GWFM erythroid PIP (x-axis) with its maximum Open Targets GWAS credible-set posterior probability (y-axis). Concordance here means the variant is consistently fine-mapped as causal across independent GWAS. Dashed line = y=x.</div>
            <div id="plot-pip-ot-scatter" style="height:400px;"></div>
        </div>
    </div>

    <!-- Plot 12 & 13: Erythroid PIP -->
    <div class="row">
        <div class="plot-box">
            <div class="plot-title">12. Erythroid Max PIP Distribution</div>
            <div class="plot-desc">Distribution of the maximum GWFM PIP across all 13 erythroid traits for each of the {n_variants} variants. Higher PIP = stronger statistical evidence of causality in the GWFM fine-mapping. Most variants entered via credible set membership (PEP_cs not NaN).</div>
            <div id="plot-ery-pip" style="height:380px;"></div>
        </div>
        <div class="plot-box">
            <div class="plot-title">13. Variants per Erythroid Trait</div>
            <div class="plot-desc">How many of the {n_variants} variants appear in each erythroid trait's credible set. Bar color encodes mean PIP for that trait's variants (darker blue = higher mean PIP). Traits with more variants contribute more to the multi-trait fine-mapping.</div>
            <div id="plot-trait-counts" style="height:380px;"></div>
        </div>
    </div>

    <!-- Plot 14: Footprint combinations -->
    <div class="plot-box">
        <div class="plot-title">14. FOODIE Footprint Combinations</div>
        <div class="plot-desc">How variants distribute across FOODIE footprint type combinations. Each slice shows a unique combination (e.g., K562 merged only, K562 merged + SC, all three types). Variants in multiple footprint types have stronger evidence of open chromatin at that locus.</div>
        <div id="plot-fp-combo" style="height:420px;"></div>
    </div>

    <!-- Plot 15: Chromosome distribution -->
    <div class="plot-box">
        <div class="plot-title">15. Chromosome Distribution</div>
        <div class="plot-desc">Chromosome distribution of all {n_variants} variants (blue), those with GTEx eQTL evidence (green), and those in OT GWAS credible sets (purple). Overlaid bars show how external evidence coverage varies across chromosomes.</div>
        <div id="plot-chr" style="height:380px;"></div>
    </div>

    <!-- Plot 16: Footprint x GTEx cross-tabulation -->
    <div class="plot-box">
        <div class="plot-title">16. FOODIE Footprint vs GTEx eQTL Overlap</div>
        <div class="plot-desc">For each FOODIE footprint type: stacked bars showing variants with both footprint + GTEx eQTL evidence (green) vs footprint only (blue). Higher green proportion = stronger eQTL enrichment for that footprint type.</div>
        <div id="plot-fp-gtex" style="height:350px;"></div>
    </div>

    <!-- Table: Top 30 variants -->
    <div class="plot-box">
        <div class="plot-title">Top 30 Variants by Erythroid PIP</div>
        <div class="plot-desc">Variant-level summary with per-trait PIP, GTEx, and footprint annotations. Hover over PIP cells for exact values.</div>
        <div class="scrollable" style="overflow-x:auto;">
            <table class="data-table">
                <thead>
                    <tr>
                        <th>rsID</th><th>Chr</th><th>Pos</th><th>Gene</th>
                        <th>Max PIP</th><th>Traits</th><th>TFs</th>
                        {"".join(f'<th style="font-size:10px;writing-mode:vertical-lr;text-align:center;padding:4px 2px;min-width:22px">{t}</th>' for t in all_traits)}
                        <th>FP Types</th><th>GTEx</th><th>GTEx Genes</th><th>Conc.</th>
                        <th>OT Studies</th><th>OT L2G</th><th>OT PIP</th>
                    </tr>
                </thead>
                <tbody>
                    {"".join(f'''<tr>
                        <td><b>{r["rsID"]}</b></td>
                        <td>{r["chr"]}</td>
                        <td>{r["pos"]:,}</td>
                        <td>{r["gene"]}</td>
                        <td>{r["pip"]}</td>
                        <td>{r["n_traits"]}</td>
                        <td>{r["n_tfs"]}</td>
                        {r["pip_cells_html"]}
                        <td style="font-size:10px">{r["fp_types"]}</td>
                        <td>{r["gtex_tissues"]}</td>
                        <td style="font-size:10px;max-width:150px;overflow:hidden;text-overflow:ellipsis" title="{r["gtex_genes"]}">{r["gtex_genes"]}</td>
                        <td><span class="badge {"badge-yes" if r["gtex_shared"] else "badge-no"}">{("Yes" if r["gtex_shared"] else "No") if r["gtex_tissues"] > 0 else "-"}</span></td>
                        <td>{r["ot_studies"] if r["ot_studies"] > 0 else "-"}</td>
                        <td style="font-size:10px;max-width:120px;overflow:hidden;text-overflow:ellipsis" title="{r["ot_l2g"]}">{r["ot_l2g"]}</td>
                        <td>{r["ot_pip"] if r["ot_pip"] > 0 else "-"}</td>
                    </tr>''' for r in table_data)}
                </tbody>
            </table>
        </div>
    </div>

    <!-- Reliable Links Section -->
    <div class="plot-box" style="margin-top:18px;">
        <div class="plot-title">17. Reliable Variant&ndash;Gene&ndash;Tissue&ndash;Trait Links</div>
        <div class="plot-desc">Variants ranked by reliability tier based on multi-evidence convergence. Tier criteria:
            <b>Gold</b> = PIP&ge;0.5 + functional TF change + gene concordance (GTEx or OT&nbsp;L2G);
            <b>Silver</b> = PIP&ge;0.1 + functional TF change + ABC&gt;0.015;
            <b>Bronze</b> = PIP&ge;0.1 + any TF hit + ABC&gt;0.015.
            "Functional TF change" means Create, Disrupt, Increase, or Decrease (not Unchange).
            "Gene concordance" means the ABC-FP-Max target gene matches the GTEx eQTL target gene or OT Locus2Gene top gene.
        </div>

        <!-- Tier summary cards -->
        <div style="display:grid;grid-template-columns:repeat(4,1fr);gap:12px;margin-bottom:18px;">
            <div style="background:#fef9e7;border:2px solid #f39c12;border-radius:10px;padding:14px;text-align:center">
                <div style="font-size:24px;font-weight:700;color:#f39c12">{n_tier_gold}</div>
                <div style="font-size:12px;color:#7f8c8d;margin-top:4px">Tier 1 (Gold)</div>
                <div style="font-size:10px;color:#95a5a6">PIP&ge;0.5 + TF change + concordance</div>
            </div>
            <div style="background:#f8f9f9;border:2px solid #95a5a6;border-radius:10px;padding:14px;text-align:center">
                <div style="font-size:24px;font-weight:700;color:#7f8c8d">{n_tier_silver}</div>
                <div style="font-size:12px;color:#7f8c8d;margin-top:4px">Tier 2 (Silver)</div>
                <div style="font-size:10px;color:#95a5a6">PIP&ge;0.1 + TF change + ABC&gt;0.015</div>
            </div>
            <div style="background:#fbeee6;border:2px solid #cd7f32;border-radius:10px;padding:14px;text-align:center">
                <div style="font-size:24px;font-weight:700;color:#cd7f32">{n_tier_bronze}</div>
                <div style="font-size:12px;color:#7f8c8d;margin-top:4px">Tier 3 (Bronze)</div>
                <div style="font-size:10px;color:#95a5a6">PIP&ge;0.1 + any TF + ABC&gt;0.015</div>
            </div>
            <div style="background:#fff;border:2px solid #ecf0f1;border-radius:10px;padding:14px;text-align:center">
                <div style="font-size:24px;font-weight:700;color:#bdc3c7">{n_tier_untiered}</div>
                <div style="font-size:12px;color:#7f8c8d;margin-top:4px">Untiered</div>
                <div style="font-size:10px;color:#95a5a6">Does not meet tier criteria</div>
            </div>
        </div>

        <div id="plot-tier-dist" style="height:300px;margin-bottom:16px;"></div>

        <!-- Tier description -->
        <div style="padding:12px 16px;background:#f8f9fa;border-radius:8px;font-size:12px;line-height:1.7;margin-bottom:16px">
            <b>{n_tiered_total}</b> of {n_variants} variants ({round(n_tiered_total/n_variants*100,1)}%) meet at least one reliability tier.
            <b>Gold</b> variants have the strongest evidence: high fine-mapping confidence (PIP&ge;0.5),
            a predicted functional TF binding change at a FOODIE footprint, and independent gene assignment
            concordance from GTEx eQTL or Open Targets L2G. <b>Silver</b> variants have functional TF changes
            and pass ABC enhancer-gene linking (ABC&gt;0.015) but may lack external gene concordance or have
            moderate PIP. <b>Untiered</b> variants either have low PIP (&lt;0.1), only Unchange TF effects,
            or weak enhancer-gene links.
        </div>

        <!-- Reliable links table -->
        <div class="scrollable" style="overflow-x:auto;max-height:700px;">
            <table class="data-table" id="reliable-table">
                <thead>
                    <tr>
                        <th>Tier</th><th>rsID</th><th>Chr</th><th>Pos</th><th>Target Gene</th>
                        <th>Max PIP</th><th>GWFM Traits</th><th>Func. TFs</th><th>TF Changes</th>
                        <th>ABC Max</th><th>GTEx (#)</th><th>GTEx Tissues</th>
                        <th>OT L2G Gene</th><th>OT L2G Score</th><th>OT Traits</th><th>Concordance</th>
                    </tr>
                </thead>
                <tbody>
                    {"".join(f'''<tr>
                        <td><span style="display:inline-block;padding:2px 8px;border-radius:4px;font-size:10px;font-weight:700;background:{r["tier_color"]}22;color:{r["tier_color"]};border:1px solid {r["tier_color"]}">{r["tier"]}</span></td>
                        <td><b>{r["rsID"]}</b></td>
                        <td>{r["chr"]}</td>
                        <td>{r["pos"]:,}</td>
                        <td>{r["gene"]}</td>
                        <td>{r["pip"]}</td>
                        <td style="font-size:10px">{r["gwfm_traits"]}</td>
                        <td>{r["n_func_tfs"]}</td>
                        <td style="font-size:10px;max-width:200px;overflow:hidden;text-overflow:ellipsis" title="{r["func_tfs"]}">{r["func_tfs"][:50]}{"..." if len(str(r["func_tfs"])) > 50 else ""}</td>
                        <td>{r["abc"]}</td>
                        <td>{r["gtex_n_tissues"]}</td>
                        <td style="font-size:10px;max-width:220px;overflow:hidden;text-overflow:ellipsis;white-space:normal" title="{r["gtex_tissues"]}">{r["gtex_tissues"][:60]}{"..." if len(str(r["gtex_tissues"])) > 60 else ""}</td>
                        <td>{r["ot_l2g_gene"]}</td>
                        <td>{r["ot_l2g_score"]}</td>
                        <td style="font-size:10px;max-width:220px;overflow:hidden;text-overflow:ellipsis;white-space:normal" title="{r["ot_traits"]}">{r["ot_traits"][:60]}{"..." if len(str(r["ot_traits"])) > 60 else ""}</td>
                        <td><span class="badge {"badge-yes" if r["concordance"] != "-" else "badge-no"}">{r["concordance"]}</span></td>
                    </tr>''' for r in rl_table_data)}
                </tbody>
            </table>
        </div>
    </div>
</div>

<script>
const cfg = {{responsive: true, displayModeBar: true, displaylogo: false}};

// 1. Footprint coverage
Plotly.newPlot('plot-fp-coverage', [{{
    x: {json.dumps(fp_display)},
    y: {json.dumps(fp_counts)},
    type: 'bar', name: 'Variants in footprint',
    marker: {{color: ['#3498db','#e74c3c','#2ecc71']}},
    text: {json.dumps(fp_counts)},
    textposition: 'outside',
    hovertemplate: '%{{x}}<br>%{{y}} / {n_variants} variants<br>(%{{customdata:.1f}}%)<extra></extra>',
    customdata: {json.dumps([round(c/n_variants*100, 1) for c in fp_counts])},
}}], {{
    yaxis: {{title: 'Variants', range: [0, {max(fp_counts)*1.15}]}},
    margin: {{t: 20, b: 80}}, bargap: 0.25,
    showlegend: true, legend: {{x: 0.65, y: 0.95}},
}}, cfg);

// 2. External evidence overlap (stacked bar)
Plotly.newPlot('plot-venn', [{{
    x: ['GWFM only', 'GTEx only', 'OT only', 'GTEx + OT'],
    y: [{n_only_gwfm}, {n_only_gtex}, {n_only_ot}, {n_gtex_and_ot}],
    type: 'bar', name: 'Evidence category',
    marker: {{color: ['#3498db', '#27ae60', '#8e44ad', '#e67e22']}},
    text: [{n_only_gwfm}, {n_only_gtex}, {n_only_ot}, {n_gtex_and_ot}],
    textposition: 'outside',
    hovertemplate: '%{{x}}<br>%{{y}} variants<extra></extra>',
}}], {{
    yaxis: {{title: 'Variants'}},
    margin: {{t: 20, b: 80}}, bargap: 0.25,
    showlegend: true, legend: {{x: 0.7, y: 0.95}},
    annotations: [{{
        text: 'All {n_variants} variants are in GWFM credible sets',
        xref: 'paper', yref: 'paper', x: 0.5, y: 1.02,
        showarrow: false, font: {{size: 11, color: '#7f8c8d'}},
    }}],
}}, cfg);

// 3. OT query status
Plotly.newPlot('plot-ot-status', [{{
    values: [{n_ot_found}, {n_ot_no_gwas}, {n_ot_not_found}],
    labels: ['GWAS Credible Set', 'No GWAS CS', 'Not in OT'],
    type: 'pie',
    marker: {{colors: ['#8e44ad', '#f39c12', '#bdc3c7']}},
    textinfo: 'label+value+percent',
    hole: 0.4,
}}], {{margin: {{t: 20, b: 20}}, showlegend: true}}, cfg);

// 4. GTEx Gene concordance
Plotly.newPlot('plot-concordance', [{{
    values: [{n_concordant}, {n_discordant}],
    labels: ['Same Gene (Concordant)', 'Different Gene (Discordant)'],
    type: 'pie',
    marker: {{colors: ['#27ae60', '#e74c3c']}},
    textinfo: 'label+value+percent',
    hole: 0.4,
}}], {{margin: {{t: 20, b: 20}}, showlegend: true}}, cfg);

// 5. OT L2G Gene concordance
Plotly.newPlot('plot-ot-concordance', [{{
    values: [{n_ot_gene_concordant}, {n_ot_gene_total - n_ot_gene_concordant}],
    labels: ['L2G Gene Matches ABC-FP', 'Different Gene'],
    type: 'pie',
    marker: {{colors: ['#8e44ad', '#e74c3c']}},
    textinfo: 'label+value+percent',
    hole: 0.4,
}}], {{margin: {{t: 20, b: 20}}, showlegend: true}}, cfg);

// 6. Tissues per variant
Plotly.newPlot('plot-tissue-count', [{{
    x: {json.dumps(tc_x)},
    y: {json.dumps(tc_y)},
    type: 'bar', name: 'eQTL variants',
    marker: {{color: '#8e44ad'}},
    text: {json.dumps(tc_y)},
    textposition: 'outside',
    hovertemplate: '%{{x}} tissues<br>%{{y}} variants<extra></extra>',
}}], {{
    xaxis: {{title: 'Number of GTEx Tissues', dtick: 2}},
    yaxis: {{title: 'Variants'}},
    margin: {{t: 20, b: 50}}, bargap: 0.15,
    showlegend: true, legend: {{x: 0.7, y: 0.95}},
}}, cfg);

// 7. GTEx PIP histogram
Plotly.newPlot('plot-gtex-pip', [{{
    x: {json.dumps(gtex_pip_vals)},
    type: 'histogram', name: 'GTEx max PIP',
    nbinsx: 20,
    marker: {{color: '#e67e22'}},
    hovertemplate: 'PIP: %{{x:.2f}}<br>Count: %{{y}}<extra></extra>',
}}], {{
    xaxis: {{title: 'GTEx Max PIP'}},
    yaxis: {{title: 'Variants'}},
    margin: {{t: 20, b: 50}},
    showlegend: true, legend: {{x: 0.7, y: 0.95}},
}}, cfg);

// 8. GTEx tissue bar
Plotly.newPlot('plot-tissue-bar', [{{
    y: {json.dumps(tissue_names)},
    x: {json.dumps(tissue_vals)},
    type: 'bar', orientation: 'h', name: 'GTEx eQTL variants',
    marker: {{color: '#27ae60'}},
    text: {json.dumps(tissue_vals)},
    textposition: 'outside',
    hovertemplate: '%{{y}}<br>%{{x}} variants<extra></extra>',
}}], {{
    yaxis: {{autorange: 'reversed', tickfont: {{size: 11}}}},
    xaxis: {{title: 'Number of Variants'}},
    margin: {{l: 280, t: 10, b: 50, r: 60}}, bargap: 0.2,
    showlegend: true, legend: {{x: 0.7, y: 0.02}},
}}, cfg);

// 9. OT top traits
Plotly.newPlot('plot-ot-traits', [{{
    y: {json.dumps(ot_trait_names)},
    x: {json.dumps(ot_trait_vals)},
    type: 'bar', orientation: 'h', name: 'OT GWAS credible sets',
    marker: {{color: '#8e44ad'}},
    text: {json.dumps(ot_trait_vals)},
    textposition: 'outside',
    hovertemplate: '%{{y}}<br>%{{x}} credible sets<extra></extra>',
}}], {{
    yaxis: {{autorange: 'reversed', tickfont: {{size: 11}}}},
    xaxis: {{title: 'Number of Credible Sets'}},
    margin: {{l: 350, t: 10, b: 50, r: 60}}, bargap: 0.2,
    showlegend: true, legend: {{x: 0.7, y: 0.02}},
}}, cfg);

// 10. GWFM PIP vs GTEx PIP scatter
Plotly.newPlot('plot-pip-scatter', [{{
    x: {json.dumps(pip_ery)},
    y: {json.dumps(pip_gtex)},
    mode: 'markers',
    type: 'scatter', name: 'Variants ({n_with_gtex})',
    text: {json.dumps(pip_rsids)},
    marker: {{size: 8, color: '#27ae60', opacity: 0.7}},
    hovertemplate: '%{{text}}<br>GWFM PIP: %{{x:.4f}}<br>GTEx PIP: %{{y:.4f}}<extra></extra>',
}}, {{
    x: [0, 1], y: [0, 1], mode: 'lines', type: 'scatter',
    line: {{dash: 'dash', color: '#bdc3c7'}}, name: 'y = x', showlegend: true,
}}], {{
    xaxis: {{title: 'Max GWFM PIP', range: [-0.05, 1.05]}},
    yaxis: {{title: 'Max GTEx PIP', range: [-0.05, 1.05]}},
    margin: {{t: 20, b: 50}},
    showlegend: true, legend: {{x: 0.02, y: 0.98}},
}}, cfg);

// 11. GWFM PIP vs OT PIP scatter
const otPipVars = {json.dumps(
    [{'rsID': row['rsID'], 'gwfm': round(float(row['max_PIP']), 4), 'ot': round(float(row['ot_max_pip']), 4)}
     for _, row in summary[summary['ot_max_pip'].notna()].iterrows()]
)};
Plotly.newPlot('plot-pip-ot-scatter', [{{
    x: otPipVars.map(d => d.gwfm),
    y: otPipVars.map(d => d.ot),
    mode: 'markers',
    type: 'scatter', name: 'Variants ({n_ot_found})',
    text: otPipVars.map(d => d.rsID),
    marker: {{size: 8, color: '#8e44ad', opacity: 0.7}},
    hovertemplate: '%{{text}}<br>GWFM PIP: %{{x:.4f}}<br>OT PIP: %{{y:.4f}}<extra></extra>',
}}, {{
    x: [0, 1], y: [0, 1], mode: 'lines', type: 'scatter',
    line: {{dash: 'dash', color: '#bdc3c7'}}, name: 'y = x', showlegend: true,
}}], {{
    xaxis: {{title: 'Max GWFM PIP', range: [-0.05, 1.05]}},
    yaxis: {{title: 'Max OT Posterior Prob.', range: [-0.05, 1.05]}},
    margin: {{t: 20, b: 50}},
    showlegend: true, legend: {{x: 0.02, y: 0.98}},
}}, cfg);

// 12. Erythroid PIP distribution
Plotly.newPlot('plot-ery-pip', [{{
    x: {json.dumps(ery_pip_vals)},
    type: 'histogram', name: 'Max erythroid PIP',
    nbinsx: 20,
    marker: {{color: '#2c3e50'}},
    hovertemplate: 'PIP: %{{x:.2f}}<br>Count: %{{y}}<extra></extra>',
}}], {{
    xaxis: {{title: 'Max Erythroid PIP'}},
    yaxis: {{title: 'Variants'}},
    margin: {{t: 20, b: 50}},
    showlegend: true, legend: {{x: 0.55, y: 0.95}},
}}, cfg);

// 13. Variants per trait
Plotly.newPlot('plot-trait-counts', [{{
    y: {json.dumps(trait_names_sorted)},
    x: {json.dumps(trait_counts_sorted)},
    type: 'bar', orientation: 'h', name: 'Variants per trait',
    marker: {{
        color: {json.dumps([trait_mean_pips[t] for t in trait_names_sorted])},
        colorscale: 'Blues', cmin: 0, cmax: 1,
        colorbar: {{title: 'Mean PIP', len: 0.6}},
    }},
    text: {json.dumps(trait_counts_sorted)},
    textposition: 'outside',
    hovertemplate: '%{{y}}<br>%{{x}} variants<br>Mean PIP: %{{marker.color:.3f}}<extra></extra>',
}}], {{
    yaxis: {{autorange: 'reversed'}},
    xaxis: {{title: 'Number of Variants'}},
    margin: {{l: 80, t: 10, b: 50, r: 20}}, bargap: 0.15,
    showlegend: true, legend: {{x: 0.65, y: 0.02}},
}}, cfg);

// 14. Footprint combinations
Plotly.newPlot('plot-fp-combo', [{{
    labels: {json.dumps(fp_combo_labels)},
    values: {json.dumps(fp_combo_vals)},
    type: 'pie',
    textinfo: 'percent',
    textposition: 'inside',
    hovertemplate: '%{{label}}<br>%{{value}} variants (%{{percent}})<extra></extra>',
    marker: {{colors: ['#3498db','#2ecc71','#e74c3c','#9b59b6','#f39c12','#1abc9c',
                        '#e67e22','#c0392b','#2980b9','#27ae60','#8e44ad','#d35400',
                        '#16a085','#f1c40f','#95a5a6','#34495e','#7f8c8d']}},
}}], {{margin: {{t: 20, b: 20}}, showlegend: true}}, cfg);

// 15. Chromosome distribution (with OT)
Plotly.newPlot('plot-chr', [{{
    x: {json.dumps(chr_x)},
    y: {json.dumps(chr_y)},
    type: 'bar', name: 'All GWFM',
    marker: {{color: '#3498db', opacity: 0.5}},
    hovertemplate: '%{{x}}<br>All: %{{y}}<extra></extra>',
}}, {{
    x: {json.dumps(chr_x)},
    y: {json.dumps(chr_y_gtex)},
    type: 'bar', name: 'GTEx eQTL',
    marker: {{color: '#27ae60', opacity: 0.7}},
    hovertemplate: '%{{x}}<br>GTEx: %{{y}}<extra></extra>',
}}, {{
    x: {json.dumps(chr_x)},
    y: {json.dumps([int(summary[summary['Chromosome']==c]['ot_n_studies'].notna().sum()) for c in chr_x])},
    type: 'bar', name: 'OT GWAS CS',
    marker: {{color: '#8e44ad', opacity: 0.7}},
    hovertemplate: '%{{x}}<br>OT: %{{y}}<extra></extra>',
}}], {{
    xaxis: {{tickangle: -45}},
    yaxis: {{title: 'Variants'}},
    barmode: 'overlay',
    margin: {{t: 20, b: 60}}, bargap: 0.15,
    legend: {{x: 0.75, y: 0.95}},
}}, cfg);

// 16. Footprint x GTEx cross-tab
const fpGtex = {json.dumps(fp_gtex_cross)};
Plotly.newPlot('plot-fp-gtex', [{{
    x: fpGtex.map(d => d.label.replace(/_/g, ' ')),
    y: fpGtex.map(d => d.both),
    type: 'bar', name: 'FP + GTEx',
    marker: {{color: '#27ae60'}},
    text: fpGtex.map(d => d.both),
    textposition: 'auto',
}}, {{
    x: fpGtex.map(d => d.label.replace(/_/g, ' ')),
    y: fpGtex.map(d => d.fp_only),
    type: 'bar', name: 'FP only',
    marker: {{color: '#3498db'}},
    text: fpGtex.map(d => d.fp_only),
    textposition: 'auto',
}}], {{
    barmode: 'stack',
    yaxis: {{title: 'Variants'}},
    margin: {{t: 20, b: 80}}, bargap: 0.25,
    legend: {{x: 0.7, y: 0.95}},
}}, cfg);

// 17. Reliability tier distribution
Plotly.newPlot('plot-tier-dist', [{{
    x: ['Tier 1 (Gold)', 'Tier 2 (Silver)', 'Tier 3 (Bronze)', 'Untiered'],
    y: [{n_tier_gold}, {n_tier_silver}, {n_tier_bronze}, {n_tier_untiered}],
    type: 'bar',
    marker: {{color: ['#f39c12', '#95a5a6', '#cd7f32', '#ecf0f1']}},
    text: [{n_tier_gold}, {n_tier_silver}, {n_tier_bronze}, {n_tier_untiered}],
    textposition: 'outside',
    hovertemplate: '%{{x}}<br>%{{y}} variants<extra></extra>',
}}], {{
    yaxis: {{title: 'Variants'}},
    margin: {{t: 20, b: 80}}, bargap: 0.25,
    annotations: [{{
        text: '{n_tiered_total} of {n_variants} variants ({round(n_tiered_total/n_variants*100,1)}%) meet a reliability tier',
        xref: 'paper', yref: 'paper', x: 0.5, y: 1.05,
        showarrow: false, font: {{size: 12, color: '#7f8c8d'}},
    }}],
}}, cfg);
</script>
</body>
</html>"""

    with open(OUTPUT, 'w') as f:
        f.write(html)
    print(f"Report saved to {OUTPUT}")


if __name__ == '__main__':
    main()
