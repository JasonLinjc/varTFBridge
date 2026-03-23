#!/usr/bin/env python
"""Generate interactive HTML report for GTEx SuSiE credible set eQTL data."""

import gzip
import csv
from collections import defaultdict, Counter
import json
import sys

INPUT = "data/GTEx/GTEx_30tissues_hg38.SUSIE.cs.expressedTPM1.tsv.gz"
OUTPUT = "results/gtex_eqtl_report.html"


def main():
    print("Reading data...")
    # Accumulators
    tissue_counts = Counter()
    tissue_pip05 = Counter()
    tissue_pip09 = Counter()
    chr_counts = Counter()
    gene_counts = Counter()
    gene_pip05 = Counter()
    pip_bins = Counter()
    total = 0
    unique_variants = set()
    unique_genes = set()
    tissue_sharing = Counter()  # variant-gene -> set of tissues
    vg_tissues = defaultdict(set)

    pip_thresholds = {
        'pip01': 0, 'pip05': 0, 'pip10': 0,
        'pip50': 0, 'pip90': 0, 'pip99': 0
    }

    # Per-tissue per-chromosome counts for heatmap
    tissue_chr = defaultdict(Counter)

    with gzip.open(INPUT, 'rt') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            total += 1
            tissue = row['tissue']
            pip = float(row['pip'])
            chrom = row['chr']
            gene = row['gene_hgnc']
            var_id = row['varID_hg38']

            tissue_counts[tissue] += 1
            chr_counts[chrom] += 1
            gene_counts[gene] += 1
            unique_variants.add(var_id)
            unique_genes.add(gene)
            tissue_chr[tissue][chrom] += 1

            if pip > 0.01: pip_thresholds['pip01'] += 1
            if pip > 0.05: pip_thresholds['pip05'] += 1
            if pip > 0.1: pip_thresholds['pip10'] += 1
            if pip > 0.5:
                pip_thresholds['pip50'] += 1
                tissue_pip05[tissue] += 1
                gene_pip05[gene] += 1
                vg_key = f"{var_id}|{gene}"
                vg_tissues[vg_key].add(tissue)
            if pip > 0.9:
                pip_thresholds['pip90'] += 1
                tissue_pip09[tissue] += 1
            if pip > 0.99: pip_thresholds['pip99'] += 1

            # PIP bin
            if pip < 0.01: pip_bins['<0.01'] += 1
            elif pip < 0.05: pip_bins['0.01-0.05'] += 1
            elif pip < 0.1: pip_bins['0.05-0.1'] += 1
            elif pip < 0.2: pip_bins['0.1-0.2'] += 1
            elif pip < 0.3: pip_bins['0.2-0.3'] += 1
            elif pip < 0.5: pip_bins['0.3-0.5'] += 1
            elif pip < 0.7: pip_bins['0.5-0.7'] += 1
            elif pip < 0.9: pip_bins['0.7-0.9'] += 1
            elif pip < 0.99: pip_bins['0.9-0.99'] += 1
            else: pip_bins['>=0.99'] += 1

            if total % 500000 == 0:
                print(f"  Processed {total:,} rows...")

    print(f"Total: {total:,} rows")

    # Tissue sharing distribution
    sharing_dist = Counter()
    for vg, ts in vg_tissues.items():
        sharing_dist[len(ts)] += 1

    # Sort tissues by total count
    tissues_sorted = sorted(tissue_counts.keys(), key=lambda t: tissue_counts[t], reverse=True)

    # Sort chromosomes naturally
    chr_order = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']
    chr_order = [c for c in chr_order if c in chr_counts]

    # Top genes
    top_genes_total = sorted(gene_counts.items(), key=lambda x: x[1], reverse=True)[:30]
    top_genes_pip = sorted(gene_pip05.items(), key=lambda x: x[1], reverse=True)[:30]

    # Tissue categories for coloring
    tissue_categories = {}
    for t in tissues_sorted:
        tl = t.lower()
        if 'brain' in tl: tissue_categories[t] = 'Brain'
        elif 'artery' in tl: tissue_categories[t] = 'Cardiovascular'
        elif 'heart' in tl: tissue_categories[t] = 'Cardiovascular'
        elif 'esophagus' in tl: tissue_categories[t] = 'Digestive'
        elif 'colon' in tl: tissue_categories[t] = 'Digestive'
        elif 'stomach' in tl: tissue_categories[t] = 'Digestive'
        elif 'liver' in tl: tissue_categories[t] = 'Digestive'
        elif 'pancreas' in tl: tissue_categories[t] = 'Digestive'
        elif 'skin' in tl: tissue_categories[t] = 'Skin'
        elif 'adipose' in tl: tissue_categories[t] = 'Adipose'
        elif 'muscle' in tl: tissue_categories[t] = 'Musculoskeletal'
        elif 'nerve' in tl: tissue_categories[t] = 'Nervous'
        elif 'lung' in tl: tissue_categories[t] = 'Respiratory'
        elif 'blood' in tl or 'spleen' in tl or 'cell' in tl: tissue_categories[t] = 'Blood/Immune'
        elif 'breast' in tl: tissue_categories[t] = 'Breast'
        elif 'thyroid' in tl: tissue_categories[t] = 'Endocrine'
        elif 'adrenal' in tl: tissue_categories[t] = 'Endocrine'
        elif 'pituitary' in tl: tissue_categories[t] = 'Endocrine'
        elif 'testis' in tl: tissue_categories[t] = 'Reproductive'
        elif 'prostate' in tl: tissue_categories[t] = 'Reproductive'
        else: tissue_categories[t] = 'Other'

    cat_colors = {
        'Brain': '#F1C40F', 'Cardiovascular': '#E74C3C', 'Digestive': '#E67E22',
        'Skin': '#A569BD', 'Adipose': '#F39C12', 'Musculoskeletal': '#1ABC9C',
        'Nervous': '#3498DB', 'Respiratory': '#2ECC71', 'Blood/Immune': '#C0392B',
        'Breast': '#FF69B4', 'Endocrine': '#9B59B6', 'Reproductive': '#34495E',
        'Other': '#95A5A6'
    }

    # Build HTML
    print("Generating HTML report...")

    # Prepare data for plots
    # 1. PIP distribution
    pip_bin_order = ['<0.01', '0.01-0.05', '0.05-0.1', '0.1-0.2', '0.2-0.3',
                     '0.3-0.5', '0.5-0.7', '0.7-0.9', '0.9-0.99', '>=0.99']
    pip_vals = [pip_bins.get(b, 0) for b in pip_bin_order]

    # 2. Per-tissue bar chart
    tissue_labels = [t.replace('_', ' ') for t in tissues_sorted]
    tissue_total_vals = [tissue_counts[t] for t in tissues_sorted]
    tissue_pip05_vals = [tissue_pip05.get(t, 0) for t in tissues_sorted]
    tissue_pip09_vals = [tissue_pip09.get(t, 0) for t in tissues_sorted]
    tissue_colors = [cat_colors.get(tissue_categories.get(t, 'Other'), '#95A5A6') for t in tissues_sorted]
    tissue_cats = [tissue_categories.get(t, 'Other') for t in tissues_sorted]

    # 3. Chromosome distribution
    chr_vals = [chr_counts[c] for c in chr_order]

    # 4. Tissue sharing
    sharing_x = sorted(sharing_dist.keys())
    sharing_y = [sharing_dist[x] for x in sharing_x]

    # 5. Top genes
    top_gene_names = [g for g, _ in top_genes_total]
    top_gene_vals = [c for _, c in top_genes_total]
    top_gene_pip_names = [g for g, _ in top_genes_pip]
    top_gene_pip_vals = [c for _, c in top_genes_pip]

    # 6. Heatmap: tissue x chromosome (normalized by tissue total)
    heatmap_z = []
    for t in tissues_sorted:
        row = []
        for c in chr_order:
            count = tissue_chr[t].get(c, 0)
            # Normalize by tissue total
            row.append(round(count / tissue_counts[t] * 100, 2))
        heatmap_z.append(row)

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>GTEx SuSiE eQTL Credible Set Report</title>
    <script src="https://cdn.plot.ly/plotly-latest.min.js"></script>
    <style>
        body {{
            font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif;
            margin: 0; padding: 20px; background: #f5f6fa; color: #2c3e50;
        }}
        .container {{ max-width: 1400px; margin: 0 auto; }}
        h1 {{ text-align: center; color: #2c3e50; margin-bottom: 5px; font-size: 28px; }}
        .subtitle {{ text-align: center; color: #7f8c8d; margin-bottom: 30px; font-size: 14px; }}
        .stats-grid {{
            display: grid; grid-template-columns: repeat(auto-fit, minmax(200px, 1fr));
            gap: 15px; margin-bottom: 30px;
        }}
        .stat-card {{
            background: white; border-radius: 10px; padding: 20px;
            box-shadow: 0 2px 10px rgba(0,0,0,0.08); text-align: center;
        }}
        .stat-card .value {{ font-size: 28px; font-weight: 700; color: #2c3e50; }}
        .stat-card .label {{ font-size: 13px; color: #7f8c8d; margin-top: 5px; }}
        .plot-container {{
            background: white; border-radius: 10px; padding: 20px;
            box-shadow: 0 2px 10px rgba(0,0,0,0.08); margin-bottom: 20px;
        }}
        .plot-title {{ font-size: 18px; font-weight: 600; margin-bottom: 10px; color: #2c3e50; }}
        .plot-desc {{ font-size: 13px; color: #7f8c8d; margin-bottom: 15px; }}
        .row {{ display: grid; grid-template-columns: 1fr 1fr; gap: 20px; }}
        .pip-table {{
            width: 100%; border-collapse: collapse; margin-top: 10px;
        }}
        .pip-table th, .pip-table td {{
            padding: 8px 12px; text-align: right; border-bottom: 1px solid #ecf0f1;
        }}
        .pip-table th {{ background: #f8f9fa; font-weight: 600; text-align: left; }}
        .pip-table td:first-child {{ text-align: left; font-weight: 500; }}
        .legend-row {{ display: flex; flex-wrap: wrap; gap: 10px; margin: 10px 0; justify-content: center; }}
        .legend-item {{ display: flex; align-items: center; gap: 5px; font-size: 12px; }}
        .legend-dot {{ width: 12px; height: 12px; border-radius: 50%; }}
        @media (max-width: 900px) {{ .row {{ grid-template-columns: 1fr; }} }}
    </style>
</head>
<body>
<div class="container">
    <h1>GTEx SuSiE eQTL Credible Set Report</h1>
    <p class="subtitle">Data: GTEx_30tissues_hg38.SUSIE.cs.expressedTPM1.tsv.gz | Genes expressed TPM &ge; 1</p>

    <div class="stats-grid">
        <div class="stat-card">
            <div class="value">{total:,}</div>
            <div class="label">Total Entries</div>
        </div>
        <div class="stat-card">
            <div class="value">{len(unique_variants):,}</div>
            <div class="label">Unique Variants</div>
        </div>
        <div class="stat-card">
            <div class="value">{len(unique_genes):,}</div>
            <div class="label">Unique Genes</div>
        </div>
        <div class="stat-card">
            <div class="value">{len(tissue_counts)}</div>
            <div class="label">Tissues</div>
        </div>
        <div class="stat-card">
            <div class="value">{pip_thresholds['pip50']:,}</div>
            <div class="label">PIP &gt; 0.5</div>
        </div>
        <div class="stat-card">
            <div class="value">{pip_thresholds['pip99']:,}</div>
            <div class="label">PIP &gt; 0.99</div>
        </div>
    </div>

    <!-- PIP threshold summary table -->
    <div class="plot-container">
        <div class="plot-title">PIP Threshold Summary</div>
        <table class="pip-table">
            <tr><th>Threshold</th><th>Entries</th><th>% of Total</th></tr>
            <tr><td>All entries</td><td>{total:,}</td><td>100%</td></tr>
            <tr><td>PIP &gt; 0.01</td><td>{pip_thresholds['pip01']:,}</td><td>{pip_thresholds['pip01']/total*100:.1f}%</td></tr>
            <tr><td>PIP &gt; 0.05</td><td>{pip_thresholds['pip05']:,}</td><td>{pip_thresholds['pip05']/total*100:.1f}%</td></tr>
            <tr><td>PIP &gt; 0.1</td><td>{pip_thresholds['pip10']:,}</td><td>{pip_thresholds['pip10']/total*100:.1f}%</td></tr>
            <tr><td>PIP &gt; 0.5</td><td>{pip_thresholds['pip50']:,}</td><td>{pip_thresholds['pip50']/total*100:.1f}%</td></tr>
            <tr><td>PIP &gt; 0.9</td><td>{pip_thresholds['pip90']:,}</td><td>{pip_thresholds['pip90']/total*100:.1f}%</td></tr>
            <tr><td>PIP &gt; 0.99</td><td>{pip_thresholds['pip99']:,}</td><td>{pip_thresholds['pip99']/total*100:.1f}%</td></tr>
        </table>
    </div>

    <!-- Plot 1: PIP Distribution -->
    <div class="plot-container">
        <div class="plot-title">1. PIP Distribution</div>
        <div class="plot-desc">Distribution of posterior inclusion probabilities across all variant-tissue-gene entries</div>
        <div id="plot-pip" style="height:450px;"></div>
    </div>

    <!-- Plot 2: Per-tissue counts -->
    <div class="plot-container">
        <div class="plot-title">2. eQTL Entries per Tissue</div>
        <div class="plot-desc">Total credible set entries per tissue, colored by tissue category</div>
        <div class="legend-row">
            {"".join(f'<div class="legend-item"><div class="legend-dot" style="background:{c}"></div>{cat}</div>' for cat, c in sorted(cat_colors.items()))}
        </div>
        <div id="plot-tissue-total" style="height:700px;"></div>
    </div>

    <!-- Plot 3: High-PIP per tissue -->
    <div class="plot-container">
        <div class="plot-title">3. High-PIP Variants per Tissue</div>
        <div class="plot-desc">Number of entries with PIP &gt; 0.5 and PIP &gt; 0.9 per tissue</div>
        <div id="plot-tissue-pip" style="height:700px;"></div>
    </div>

    <!-- Plot 4 & 5: Chromosome and Sharing -->
    <div class="row">
        <div class="plot-container">
            <div class="plot-title">4. Chromosome Distribution</div>
            <div class="plot-desc">Total entries per chromosome</div>
            <div id="plot-chr" style="height:400px;"></div>
        </div>
        <div class="plot-container">
            <div class="plot-title">5. Tissue Sharing (PIP &gt; 0.5)</div>
            <div class="plot-desc">How many tissues share the same variant-gene eQTL</div>
            <div id="plot-sharing" style="height:400px;"></div>
        </div>
    </div>

    <!-- Plot 6 & 7: Top genes -->
    <div class="row">
        <div class="plot-container">
            <div class="plot-title">6. Top 30 Genes (Total Entries)</div>
            <div class="plot-desc">Genes with most credible set entries across all tissues</div>
            <div id="plot-top-genes" style="height:600px;"></div>
        </div>
        <div class="plot-container">
            <div class="plot-title">7. Top 30 Genes (PIP &gt; 0.5)</div>
            <div class="plot-desc">Genes with most high-confidence eQTL entries</div>
            <div id="plot-top-genes-pip" style="height:600px;"></div>
        </div>
    </div>

    <!-- Plot 8: Heatmap -->
    <div class="plot-container">
        <div class="plot-title">8. Tissue x Chromosome Heatmap</div>
        <div class="plot-desc">Percentage of each tissue's entries by chromosome (normalized per tissue)</div>
        <div id="plot-heatmap" style="height:800px;"></div>
    </div>
</div>

<script>
const plotConfig = {{responsive: true, displayModeBar: true, displaylogo: false}};

// Plot 1: PIP Distribution
Plotly.newPlot('plot-pip', [{{
    x: {json.dumps(pip_bin_order)},
    y: {json.dumps(pip_vals)},
    type: 'bar',
    marker: {{
        color: {json.dumps(pip_vals)},
        colorscale: [[0,'#3498db'],[0.5,'#e74c3c'],[1,'#c0392b']],
    }},
    text: {json.dumps(pip_vals)},
    textposition: 'outside',
    texttemplate: '%{{text:,}}',
    hovertemplate: 'PIP: %{{x}}<br>Count: %{{y:,}}<extra></extra>'
}}], {{
    xaxis: {{title: 'PIP Range', tickangle: -30}},
    yaxis: {{title: 'Number of Entries', type: 'log'}},
    margin: {{t: 20, b: 80}},
    bargap: 0.15,
}}, plotConfig);

// Plot 2: Per-tissue total
Plotly.newPlot('plot-tissue-total', [{{
    y: {json.dumps(tissue_labels)},
    x: {json.dumps(tissue_total_vals)},
    type: 'bar',
    orientation: 'h',
    marker: {{color: {json.dumps(tissue_colors)}}},
    text: {json.dumps(tissue_total_vals)},
    textposition: 'outside',
    texttemplate: '%{{text:,}}',
    hovertemplate: '%{{y}}<br>Entries: %{{x:,}}<extra></extra>'
}}], {{
    yaxis: {{autorange: 'reversed', tickfont: {{size: 11}}}},
    xaxis: {{title: 'Number of Entries'}},
    margin: {{l: 280, t: 10, b: 50, r: 80}},
    bargap: 0.2,
}}, plotConfig);

// Plot 3: High-PIP per tissue
Plotly.newPlot('plot-tissue-pip', [{{
    y: {json.dumps(tissue_labels)},
    x: {json.dumps(tissue_pip05_vals)},
    type: 'bar', orientation: 'h', name: 'PIP > 0.5',
    marker: {{color: '#e74c3c'}},
    hovertemplate: '%{{y}}<br>PIP>0.5: %{{x:,}}<extra></extra>'
}}, {{
    y: {json.dumps(tissue_labels)},
    x: {json.dumps(tissue_pip09_vals)},
    type: 'bar', orientation: 'h', name: 'PIP > 0.9',
    marker: {{color: '#c0392b'}},
    hovertemplate: '%{{y}}<br>PIP>0.9: %{{x:,}}<extra></extra>'
}}], {{
    yaxis: {{autorange: 'reversed', tickfont: {{size: 11}}}},
    xaxis: {{title: 'Number of Entries'}},
    margin: {{l: 280, t: 10, b: 50, r: 30}},
    barmode: 'overlay',
    bargap: 0.2,
    legend: {{x: 0.7, y: 0.98}},
}}, plotConfig);

// Plot 4: Chromosome
Plotly.newPlot('plot-chr', [{{
    x: {json.dumps(chr_order)},
    y: {json.dumps(chr_vals)},
    type: 'bar',
    marker: {{color: '#3498db'}},
    text: {json.dumps(chr_vals)},
    textposition: 'outside',
    texttemplate: '%{{text:,}}',
    hovertemplate: '%{{x}}<br>Entries: %{{y:,}}<extra></extra>'
}}], {{
    xaxis: {{tickangle: -45}},
    yaxis: {{title: 'Entries'}},
    margin: {{t: 20, b: 60}},
    bargap: 0.15,
}}, plotConfig);

// Plot 5: Tissue sharing
Plotly.newPlot('plot-sharing', [{{
    x: {json.dumps(sharing_x)},
    y: {json.dumps(sharing_y)},
    type: 'bar',
    marker: {{color: '#9b59b6'}},
    text: {json.dumps(sharing_y)},
    textposition: 'outside',
    texttemplate: '%{{text:,}}',
    hovertemplate: '%{{x}} tissues<br>%{{y:,}} variant-gene pairs<extra></extra>'
}}], {{
    xaxis: {{title: 'Number of Tissues', dtick: 2}},
    yaxis: {{title: 'Variant-Gene Pairs', type: 'log'}},
    margin: {{t: 20, b: 50}},
    bargap: 0.1,
}}, plotConfig);

// Plot 6: Top genes total
Plotly.newPlot('plot-top-genes', [{{
    y: {json.dumps(top_gene_names)},
    x: {json.dumps(top_gene_vals)},
    type: 'bar', orientation: 'h',
    marker: {{color: '#2ecc71'}},
    text: {json.dumps(top_gene_vals)},
    textposition: 'outside',
    texttemplate: '%{{text:,}}',
    hovertemplate: '%{{y}}<br>Entries: %{{x:,}}<extra></extra>'
}}], {{
    yaxis: {{autorange: 'reversed', tickfont: {{size: 11}}}},
    xaxis: {{title: 'Total Entries'}},
    margin: {{l: 120, t: 10, b: 50, r: 60}},
    bargap: 0.2,
}}, plotConfig);

// Plot 7: Top genes PIP>0.5
Plotly.newPlot('plot-top-genes-pip', [{{
    y: {json.dumps(top_gene_pip_names)},
    x: {json.dumps(top_gene_pip_vals)},
    type: 'bar', orientation: 'h',
    marker: {{color: '#e74c3c'}},
    text: {json.dumps(top_gene_pip_vals)},
    textposition: 'outside',
    texttemplate: '%{{text:,}}',
    hovertemplate: '%{{y}}<br>PIP>0.5 entries: %{{x:,}}<extra></extra>'
}}], {{
    yaxis: {{autorange: 'reversed', tickfont: {{size: 11}}}},
    xaxis: {{title: 'Entries with PIP > 0.5'}},
    margin: {{l: 120, t: 10, b: 50, r: 60}},
    bargap: 0.2,
}}, plotConfig);

// Plot 8: Heatmap
Plotly.newPlot('plot-heatmap', [{{
    z: {json.dumps(heatmap_z)},
    x: {json.dumps(chr_order)},
    y: {json.dumps(tissue_labels)},
    type: 'heatmap',
    colorscale: 'YlOrRd',
    colorbar: {{title: '% of tissue entries'}},
    hovertemplate: '%{{y}}<br>%{{x}}<br>%{{z:.2f}}%<extra></extra>'
}}], {{
    margin: {{l: 280, t: 10, b: 60, r: 80}},
    yaxis: {{tickfont: {{size: 10}}}},
    xaxis: {{tickangle: -45}},
}}, plotConfig);
</script>
</body>
</html>"""

    with open(OUTPUT, 'w') as f:
        f.write(html)
    print(f"Report saved to {OUTPUT}")


if __name__ == '__main__':
    main()
