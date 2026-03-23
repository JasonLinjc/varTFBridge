#!/usr/bin/env python3
"""Generate interactive HTML report for the varTFBridge credible resource.

Produces a single-page interactive Plotly HTML5 report with:
  - Summary KPI cards (total, credible, common, rare, genes, TFs)
  - Credible filter criteria
  - PIP vs ABC scatter (colored by credible status)
  - Trait breakdown bar chart
  - Top TFs table
  - TF change type distribution
  - Credible variant cards
  - Full sortable variant table
"""

import os
import textwrap

import pandas as pd
import plotly.graph_objects as go
import plotly.io as pio

# ── Inputs / Outputs ─────────────────────────────────────────────────────────
RESOURCE_CSV = "results/K562_varTFBridge_credible_resource.csv"
COMVAR_GRN = "results/K562_comvar2grn.csv"
RAREVAR_GRN = "results/K562_rarevar2grn.csv"
OUT_HTML = "results/K562_varTFBridge_credible_resource_report.html"

# ── Colors ────────────────────────────────────────────────────────────────────
CRED_COLORS = {True: "#27ae60", False: "#bbb"}
CRED_BG = {True: "#eafaf1", False: "#f9f9f9"}
VTYPE_COLORS = {"common": "#2980b9", "rare": "#e74c3c"}
CHANGE_COLORS = {
    "Disrupt": "#c0392b", "Create": "#27ae60",
    "Increase": "#e67e22", "Decrease": "#2980b9",
}


def fig_to_html(fig):
    return pio.to_html(
        fig, full_html=False, include_plotlyjs=False,
        config={"displayModeBar": True, "scrollZoom": True},
    )


def kpi_card(value, label, color="#3a506b"):
    return (
        f'<div class="kpi" style="border-top:4px solid {color}">'
        f'<div class="value">{value}</div>'
        f'<div class="label">{label}</div></div>\n'
    )


def build_summary_section(df):
    """Build KPI cards."""
    n_total = len(df)
    n_credible = df["credible"].sum()
    n_common = (df["variant_type"] == "common").sum()
    n_rare = (df["variant_type"] == "rare").sum()
    cred = df[df["credible"]]
    n_genes = cred["TargetGene"].nunique()
    n_tfs = cred["best_TF"].nunique()
    n_com_cred = ((df["variant_type"] == "common") & df["credible"]).sum()
    n_rare_cred = ((df["variant_type"] == "rare") & df["credible"]).sum()

    html = '<div class="kpi-grid">\n'
    html += kpi_card(n_total, "Total Variants", "#2c3e50")
    html += kpi_card(n_credible, "Credible", "#27ae60")
    html += kpi_card(f"{n_com_cred}/{n_common}", "Common (cred/all)", VTYPE_COLORS["common"])
    html += kpi_card(f"{n_rare_cred}/{n_rare}", "Rare (cred/all)", VTYPE_COLORS["rare"])
    html += kpi_card(n_genes, "Credible Genes", "#8e44ad")
    html += kpi_card(n_tfs, "Credible TFs", "#16a085")
    html += '</div>\n'
    return html


def build_filter_criteria():
    """Build HTML section explaining the credible filter criteria."""
    return textwrap.dedent("""\
    <div class="rules-box">
    <h2>Credible Filter Criteria</h2>
    <p>Variants passing <strong>all three</strong> filters are flagged as credible:</p>
    <table class="rules-table">
    <thead>
      <tr><th>Filter</th><th>Criterion</th><th>Rationale</th></tr>
    </thead>
    <tbody>
      <tr>
        <td style="font-weight:700;color:#762A83">AlphaGenome Epigenomic</td>
        <td>|quantile| &gt; 0.9 for any of 12 epigenomic markers</td>
        <td>AI-predicted chromatin effect independently confirms regulatory impact.<br>
            <span style="font-size:0.85em;color:#666">Markers: H2AFZ, H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me2, H3K4me3, H3K79me2, H3K9ac, H4K20me1, ATAC, DNase</span></td>
      </tr>
      <tr>
        <td style="font-weight:700;color:#D6604D">TF Expressed</td>
        <td>K562 RNA-seq TPM &ge; 1</td>
        <td>Confirms the predicted TF is biologically active in the cell type of interest</td>
      </tr>
      <tr>
        <td style="font-weight:700;color:#1B7837">TFBS Altered</td>
        <td>Disrupt, Create, Increase, or Decrease</td>
        <td>Variant must alter TF binding affinity (not Unchange)</td>
      </tr>
    </tbody>
    </table>
    </div>
    """)


def build_trait_breakdown(df_grn_com, trait_col="trait"):
    """Trait breakdown bar chart from comvar2grn."""
    trait_counts = df_grn_com.groupby(trait_col)["rsID"].nunique().sort_values(ascending=True)

    fig = go.Figure(go.Bar(
        x=trait_counts.values, y=trait_counts.index,
        orientation="h",
        marker_color="#4472C4",
        text=trait_counts.values, textposition="outside",
    ))

    fig.update_layout(
        title="Variant Count per Erythroid Trait (Common Variants)",
        xaxis=dict(title="Number of Unique Variants"),
        yaxis=dict(title=""),
        height=max(350, len(trait_counts) * 30 + 100),
        template="plotly_white",
        margin=dict(l=120),
    )
    return fig


def build_top_tfs_table(df):
    """Build HTML table of top 20 most frequently altered TFs."""
    tf_counts = df["best_TF"].value_counts().head(20)
    html = '<h2>Top 20 Most Frequently Altered TFs</h2>\n'
    html += '<table class="rules-table">\n<thead><tr>'
    html += '<th>TF</th><th>Variants</th><th>Disrupt</th><th>Create</th>'
    html += '<th>Inc/Dec</th><th>Credible</th></tr></thead>\n<tbody>\n'

    for tf, count in tf_counts.items():
        sub = df[df["best_TF"] == tf]
        n_dis = (sub["best_TF_change"] == "Disrupt").sum()
        n_cre = (sub["best_TF_change"] == "Create").sum()
        n_inc = ((sub["best_TF_change"] == "Increase") | (sub["best_TF_change"] == "Decrease")).sum()
        n_cred = sub["credible"].sum()
        html += f'<tr><td style="font-weight:600">{tf}</td>'
        html += f'<td class="num">{count}</td>'
        html += f'<td class="num" style="color:#c0392b">{n_dis}</td>'
        html += f'<td class="num" style="color:#27ae60">{n_cre}</td>'
        html += f'<td class="num">{n_inc}</td>'
        html += f'<td class="num" style="color:#27ae60;font-weight:700">{n_cred}</td></tr>\n'

    html += '</tbody></table>\n'
    return html


def build_scatter_pip_abc(df):
    """PIP vs ABC scatter plot colored by credible status (common variants only)."""
    com = df[df["variant_type"] == "common"].copy()
    fig = go.Figure()

    for cred_val, label in [(True, "Credible"), (False, "Not credible")]:
        sub = com[com["credible"] == cred_val]
        hover = [
            f"<b>{r['rsID']}</b><br>"
            f"Gene: {r['TargetGene']}<br>"
            f"TF: {r['best_TF']} ({r['best_TF_change']})<br>"
            f"PIP: {r['max_PIP']:.3f}<br>"
            f"ABC: {r['ABC_max']:.4f}<br>"
            f"Traits: {r['n_traits']}"
            for _, r in sub.iterrows()
        ]
        fig.add_trace(go.Scatter(
            x=sub["max_PIP"], y=sub["ABC_max"],
            mode="markers",
            marker=dict(
                size=sub["n_traits"] * 3 + 5,
                color=CRED_COLORS[cred_val], opacity=0.7,
                line=dict(width=0.5, color="#333"),
            ),
            text=hover, hoverinfo="text",
            name=f"{label} (n={len(sub)})",
        ))

    fig.update_layout(
        title="Common Variants: PIP vs ABC-FP-Max Score",
        xaxis=dict(title="Max PIP", range=[-0.02, 1.05]),
        yaxis=dict(title="ABC-FP-Max Score", type="log"),
        height=500,
        legend=dict(x=0.02, y=0.98),
        template="plotly_white",
    )
    return fig


def build_scatter_alphag(df):
    """AlphaGenome H3K27ac vs ATAC quantile scatter."""
    fig = go.Figure()

    for cred_val, label in [(True, "Credible"), (False, "Not credible")]:
        sub = df[df["credible"] == cred_val]
        hover = [
            f"<b>{r['rsID']}</b><br>"
            f"Gene: {r['TargetGene']}<br>"
            f"TF: {r['best_TF']} ({r['best_TF_change']})<br>"
            f"|H3K27ac|: {r['alphag_H3K27ac_quantile']:.3f}<br>"
            f"|ATAC|: {r['alphag_ATAC_quantile']:.3f}<br>"
            f"Max epi Q: {r['max_epigenomic_quantile']:.3f}<br>"
            f"Type: {r['variant_type']}"
            for _, r in sub.iterrows()
        ]
        fig.add_trace(go.Scatter(
            x=sub["alphag_H3K27ac_quantile"],
            y=sub["alphag_ATAC_quantile"],
            mode="markers",
            marker=dict(
                size=8, color=CRED_COLORS[cred_val], opacity=0.65,
                symbol=["circle" if v == "common" else "diamond"
                         for v in sub["variant_type"]],
                line=dict(width=0.5, color="#333"),
            ),
            text=hover, hoverinfo="text",
            name=f"{label} (n={len(sub)})",
        ))

    fig.add_hline(y=0.9, line_dash="dash", line_color="#aaa", opacity=0.5)
    fig.add_vline(x=0.9, line_dash="dash", line_color="#aaa", opacity=0.5)

    fig.update_layout(
        title="AlphaGenome Variant Effect: |H3K27ac| vs |ATAC| Quantile",
        xaxis=dict(title="|H3K27ac quantile|", range=[-0.02, 1.05]),
        yaxis=dict(title="|ATAC quantile|", range=[-0.02, 1.05]),
        height=500,
        legend=dict(x=0.02, y=0.98),
        template="plotly_white",
    )
    return fig


def build_tf_change_bar(df):
    """TF change type distribution: credible vs not."""
    fig = go.Figure()
    for change in ["Disrupt", "Create", "Increase", "Decrease"]:
        counts = []
        for cred_val in [True, False]:
            sub = df[(df["credible"] == cred_val) & (df["best_TF_change"] == change)]
            counts.append(len(sub))
        fig.add_trace(go.Bar(
            x=["Credible", "Not credible"], y=counts,
            name=change,
            marker_color=CHANGE_COLORS[change],
            text=counts, textposition="auto",
        ))

    fig.update_layout(
        title="TF Binding Change Type",
        xaxis=dict(title=""),
        yaxis=dict(title="Number of Variants"),
        barmode="stack", height=400,
        template="plotly_white",
    )
    return fig


def build_credible_cards(df):
    """Generate variant cards for credible variants."""
    cred = df[df["credible"]].copy()
    html = f'<h2>Credible Variants ({len(cred)})</h2>\n'
    html += '<div class="card-grid">\n'

    for _, r in cred.iterrows():
        vtype_tag = "COM" if r["variant_type"] == "common" else "RAR"
        vtype_color = VTYPE_COLORS[r["variant_type"]]
        change_color = CHANGE_COLORS.get(r["best_TF_change"], "#333")

        pip_str = f"PIP={r['max_PIP']:.2f}" if pd.notna(r["max_PIP"]) else "Rare driver"
        abc_str = f"ABC={r['ABC_max']:.3f}" if pd.notna(r["ABC_max"]) else "—"
        epi_q = r["max_epigenomic_quantile"]

        # Functional TFs (show up to 3)
        func_tfs = str(r["functional_TFs"]).split(";")[:3]
        tf_pills = ""
        for ft in func_tfs:
            if "Disrupt" in ft:
                tf_pills += f'<span class="tf-pill tf-disrupt">{ft}</span> '
            elif "Create" in ft:
                tf_pills += f'<span class="tf-pill tf-create">{ft}</span> '
            elif "Increase" in ft:
                tf_pills += f'<span class="tf-pill tf-increase">{ft}</span> '
            elif "Decrease" in ft:
                tf_pills += f'<span class="tf-pill tf-decrease">{ft}</span> '
        if r["n_functional_TFs"] > 3:
            tf_pills += f'<span class="tf-pill" style="background:#eee;color:#666">+{r["n_functional_TFs"]-3} more</span>'

        html += f'''<div class="variant-card" style="border-left:4px solid #27ae60">
  <div class="card-header">
    <span class="badge" style="background:{vtype_color};color:white">{vtype_tag}</span>
    <strong>{r["rsID"]}</strong> &rarr; <strong style="color:#8e44ad">{r["TargetGene"]}</strong>
  </div>
  <div class="card-body">
    <div class="card-row">
      <span class="card-label">Best TF:</span>
      <span style="color:{change_color};font-weight:600">{r["best_TF"]} ({r["best_TF_change"]})</span>
    </div>
    <div class="card-row">
      <span class="card-label">Evidence:</span>
      <span>{pip_str} &middot; {abc_str} &middot; {r["n_traits"]} traits</span>
    </div>
    <div class="card-row">
      <span class="card-label">AlphaGenome:</span>
      <span>max epi |Q|={epi_q:.3f} &middot; H3K27ac={r["alphag_H3K27ac_quantile"]:.3f} &middot; ATAC={r["alphag_ATAC_quantile"]:.3f}</span>
    </div>
    <div class="card-row">
      <span class="card-label">TF ChIP:</span>
      <span style="font-family:monospace;font-size:0.85em">{r["alphag_best_tf_chip"] if pd.notna(r.get("alphag_best_tf_chip")) and r.get("alphag_best_tf_chip") else "not in panel"}</span>
      <span class="badge" style="background:{'#27ae60' if r.get('tf_chip_direction') == 'concordant' else '#e74c3c' if r.get('tf_chip_direction') == 'discordant' else '#bbb'};color:white;font-size:0.75em;margin-left:6px">{r.get('tf_chip_direction', 'no_data')}</span>
    </div>
    <div class="card-row">
      <span class="card-label">Location:</span>
      <span>{r["Chromosome"]}:{r["Position"]:,} &middot; {r["enhancer_class"]} &middot; {r["distance"]:,} bp to TSS</span>
    </div>
    <div class="card-row tf-row">{tf_pills}</div>
  </div>
</div>\n'''

    html += '</div>\n'
    return html


def build_full_table(df):
    """Build full sortable HTML table."""
    html = '<h2>Full Resource Table</h2>\n'
    html += '<p style="color:#666;font-size:0.9em">Click column headers to sort. '
    html += f'All {len(df)} variant-TF-gene predictions.</p>\n'
    html += '<div style="overflow-x:auto">\n<table id="main-table">\n<thead><tr>\n'

    columns = [
        ("Credible", "str"), ("Type", "str"),
        ("rsID", "str"), ("Gene", "str"),
        ("Best TF", "str"), ("Change", "str"), ("TF ChIP Q", "str"),
        ("Direction", "str"),
        ("PIP", "num"), ("ABC", "num"),
        ("Max epi Q", "num"),
        ("Traits", "num"), ("GWFM Traits", "str"),
        ("|H3K27ac|", "num"), ("|ATAC|", "num"),
        ("Class", "str"), ("Distance", "num"),
        ("# TFs", "num"),
    ]

    for col_name, sort_type in columns:
        html += f'<th data-sort="{sort_type}">{col_name}</th>\n'
    html += '</tr></thead>\n<tbody>\n'

    for _, r in df.iterrows():
        is_cred = r["credible"]
        cred_color = CRED_COLORS[is_cred]
        cred_bg = CRED_BG[is_cred]
        change = r["best_TF_change"] if pd.notna(r["best_TF_change"]) else "—"
        change_color = CHANGE_COLORS.get(change, "#333")
        pip_val = f"{r['max_PIP']:.3f}" if pd.notna(r["max_PIP"]) else "—"
        abc_val = f"{r['ABC_max']:.4f}" if pd.notna(r["ABC_max"]) else "—"
        dist_val = f"{int(r['distance']):,}" if pd.notna(r["distance"]) else "—"
        best_tf = r["best_TF"] if pd.notna(r["best_TF"]) else "—"
        epi_q = r["max_epigenomic_quantile"]
        cred_label = "Yes" if is_cred else "No"

        html += f'''<tr>
<td style="background:{cred_bg};color:{cred_color};font-weight:700;text-align:center">{cred_label}</td>
<td>{r["variant_type"]}</td>
<td style="font-family:monospace;font-size:0.85em">{r["rsID"]}</td>
<td style="font-weight:600;color:#8e44ad">{r["TargetGene"]}</td>
<td>{best_tf}</td>
<td style="color:{change_color};font-weight:600">{change}</td>
<td style="font-family:monospace;font-size:0.8em">{r.get("alphag_best_tf_chip", "") if pd.notna(r.get("alphag_best_tf_chip")) and r.get("alphag_best_tf_chip") else "—"}</td>
<td style="color:{'#27ae60' if r.get('tf_chip_direction') == 'concordant' else '#e74c3c' if r.get('tf_chip_direction') == 'discordant' else '#999'};font-weight:600;font-size:0.85em">{r.get('tf_chip_direction', 'no_data')}</td>
<td class="num">{pip_val}</td>
<td class="num">{abc_val}</td>
<td class="num">{epi_q:.3f}</td>
<td class="num">{r["n_traits"]}</td>
<td style="font-size:0.8em;max-width:200px;overflow:hidden;text-overflow:ellipsis" title="{r["GWFM_traits"]}">{r["GWFM_traits"]}</td>
<td class="num">{r["alphag_H3K27ac_quantile"]:.3f}</td>
<td class="num">{r["alphag_ATAC_quantile"]:.3f}</td>
<td style="font-size:0.85em">{r["enhancer_class"]}</td>
<td class="num">{dist_val}</td>
<td class="num">{r["n_functional_TFs"]}</td>
</tr>\n'''

    html += '</tbody>\n</table>\n</div>\n'
    return html


CSS = textwrap.dedent("""\
:root {
  --bg: #ffffff; --fg: #1a1a2e; --accent: #3a506b;
  --border: #d0d7de; --light-bg: #f6f8fa; --stripe: #f0f4f8;
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
  color: var(--fg); background: var(--bg);
  max-width: 1400px; margin: 0 auto; padding: 20px 30px;
  line-height: 1.5;
}
h1 { color: var(--accent); border-bottom: 3px solid var(--accent); padding-bottom: 8px; }
h2 { color: var(--accent); margin-top: 32px; }
.subtitle { color: #666; font-size: 1.05em; margin-top: -8px; }
.kpi-grid {
  display: grid; grid-template-columns: repeat(auto-fit, minmax(140px, 1fr));
  gap: 12px; margin: 20px 0;
}
.kpi {
  background: var(--light-bg); border: 1px solid var(--border);
  border-radius: 8px; padding: 16px; text-align: center;
}
.kpi .value { font-size: 1.8rem; font-weight: 700; color: var(--fg); }
.kpi .label { font-size: 0.85rem; color: #666; margin-top: 4px; }
.card-grid {
  display: grid; grid-template-columns: repeat(auto-fill, minmax(420px, 1fr));
  gap: 12px; margin: 16px 0;
}
.variant-card {
  background: #fafafa; border: 1px solid var(--border);
  border-radius: 6px; padding: 12px 14px;
}
.card-header { margin-bottom: 8px; }
.card-body { font-size: 0.9em; }
.card-row { margin: 3px 0; }
.card-label { color: #888; font-size: 0.85em; display: inline-block; width: 90px; }
.badge {
  display: inline-block; padding: 1px 8px; border-radius: 10px;
  font-size: 0.75em; font-weight: 600; vertical-align: middle;
}
.badge-green { background: #d5f5e3; color: #1e8449; }
.badge-gray { background: #eee; color: #888; }
.badge-blue { background: #d6eaf8; color: #2471a3; }
.badge-orange { background: #fdebd0; color: #ca6f1e; }
.tf-pill {
  display: inline-block; padding: 2px 8px; border-radius: 12px;
  font-size: 0.78em; margin: 2px 2px 2px 0; font-weight: 500;
}
.tf-disrupt { background: #fadbd8; color: #922b21; }
.tf-create { background: #d5f5e3; color: #1e8449; }
.tf-increase { background: #fdebd0; color: #b9770e; }
.tf-decrease { background: #d6eaf8; color: #2471a3; }
.tf-row { margin-top: 6px !important; }
.rules-box {
  background: var(--light-bg); border: 1px solid var(--border);
  border-radius: 8px; padding: 16px 24px; margin: 20px 0;
}
.rules-table {
  width: 100%; border-collapse: collapse; margin-top: 12px; font-size: 0.9em;
}
.rules-table th {
  background: var(--accent); color: white; padding: 8px 12px; text-align: left;
}
.rules-table td {
  padding: 8px 12px; border: 1px solid var(--border);
}
.rules-table tr:nth-child(even) td { background: #f9f9f9; }
table#main-table {
  width: 100%; border-collapse: collapse; font-size: 0.85em;
  margin-top: 8px;
}
#main-table th {
  background: var(--accent); color: white; padding: 8px 10px;
  text-align: left; position: sticky; top: 0; cursor: pointer;
  white-space: nowrap; user-select: none;
}
#main-table th:hover { background: #2d4055; }
#main-table th::after { content: " \\21C5"; font-size: 0.7em; opacity: 0.5; }
#main-table td {
  padding: 5px 8px; border-bottom: 1px solid #eee; white-space: nowrap;
}
#main-table tr:nth-child(even) td { background: var(--stripe); }
#main-table tr:hover td { background: #e8f0fe; }
td.num { text-align: right; font-variant-numeric: tabular-nums; }
.plotly-fig { margin: 16px 0; }
.fig-caption { color: #666; font-size: 0.88em; margin-top: -8px; font-style: italic; }
footer {
  margin-top: 40px; padding-top: 16px; border-top: 1px solid var(--border);
  color: #999; font-size: 0.85em; text-align: center;
}
""")

SORT_JS = textwrap.dedent("""\
document.addEventListener("DOMContentLoaded", function(){
  document.querySelectorAll("#main-table th[data-sort]").forEach(function(th, colIdx){
    var asc = true;
    th.addEventListener("click", function(){
      var tbody = th.closest("table").querySelector("tbody");
      var rows = Array.from(tbody.querySelectorAll("tr"));
      var type = th.getAttribute("data-sort");
      rows.sort(function(a, b){
        var aVal = a.cells[colIdx].textContent.trim();
        var bVal = b.cells[colIdx].textContent.trim();
        if (type === "num") {
          aVal = aVal === "\\u2014" ? -Infinity : parseFloat(aVal.replace(/,/g, ""));
          bVal = bVal === "\\u2014" ? -Infinity : parseFloat(bVal.replace(/,/g, ""));
          return asc ? aVal - bVal : bVal - aVal;
        }
        return asc ? aVal.localeCompare(bVal) : bVal.localeCompare(aVal);
      });
      rows.forEach(function(r){ tbody.appendChild(r); });
      asc = !asc;
    });
  });
});
""")


def main():
    print("Loading data...")
    df = pd.read_csv(RESOURCE_CSV)
    print(f"  {len(df)} variants loaded")

    # Load GRN tables for trait-level stats
    df_grn_com = pd.read_csv(COMVAR_GRN) if os.path.exists(COMVAR_GRN) else None
    df_grn_rare = pd.read_csv(RAREVAR_GRN) if os.path.exists(RAREVAR_GRN) else None

    n_common = (df["variant_type"] == "common").sum()
    n_rare = (df["variant_type"] == "rare").sum()
    n_credible = df["credible"].sum()
    n_chains = 0
    if df_grn_com is not None:
        n_chains += len(df_grn_com)
    if df_grn_rare is not None:
        n_chains += len(df_grn_rare)

    # ── Build HTML ───────────────────────────────────────────────────────────
    parts = []
    parts.append("<!DOCTYPE html>")
    parts.append('<html lang="en"><head>')
    parts.append('<meta charset="UTF-8">')
    parts.append('<meta name="viewport" content="width=device-width, initial-scale=1.0">')
    parts.append("<title>varTFBridge Credible Resource Report</title>")
    parts.append('<script src="https://cdn.plot.ly/plotly-2.35.2.min.js" charset="utf-8"></script>')
    parts.append(f"<style>{CSS}</style>")
    parts.append(f"<script>{SORT_JS}</script>")
    parts.append("</head><body>")

    # Header
    parts.append("<h1>varTFBridge Credible Resource Report</h1>")
    parts.append(f'<p class="subtitle">K562 erythroid traits &mdash; {n_credible} credible variants '
                 f'from {n_common} common + {n_rare} rare ({n_chains:,} variant-TF-gene-trait chains)</p>')

    # KPI cards
    parts.append(build_summary_section(df))

    # Filter criteria
    parts.append(build_filter_criteria())

    # Trait breakdown (if GRN data available)
    trait_col = None
    if df_grn_com is not None:
        for c in df_grn_com.columns:
            if c.lower() == "trait":
                trait_col = c
                break
    if trait_col is not None:
        print("  Building trait breakdown...")
        fig_trait = build_trait_breakdown(df_grn_com, trait_col)
        parts.append('<div class="plotly-fig">')
        parts.append(fig_to_html(fig_trait))
        parts.append('</div>')
        parts.append('<p class="fig-caption">Number of unique common variants per erythroid trait. '
                     'Variants may appear in multiple traits (pleiotropic).</p>')

    # TF change type bar
    print("  Building TF change type chart...")
    fig_change = build_tf_change_bar(df)
    parts.append('<div class="plotly-fig">')
    parts.append(fig_to_html(fig_change))
    parts.append('</div>')

    # Top TFs table
    print("  Building top TFs table...")
    parts.append(build_top_tfs_table(df))

    # PIP vs ABC scatter (common only)
    print("  Building PIP vs ABC scatter...")
    fig_scatter = build_scatter_pip_abc(df)
    parts.append('<div class="plotly-fig">')
    parts.append(fig_to_html(fig_scatter))
    parts.append('</div>')
    parts.append('<p class="fig-caption">Marker size proportional to number of associated '
                 'erythroid traits. Common variants only.</p>')

    # AlphaGenome scatter
    print("  Building AlphaGenome scatter...")
    fig_alphag = build_scatter_alphag(df)
    parts.append('<div class="plotly-fig">')
    parts.append(fig_to_html(fig_alphag))
    parts.append('</div>')
    parts.append('<p class="fig-caption">Dashed lines indicate |quantile| = 0.9 threshold. '
                 'Circles = common, diamonds = rare.</p>')

    # Credible variant cards
    print("  Building credible variant cards...")
    parts.append(build_credible_cards(df))

    # Full table
    print("  Building full table...")
    parts.append(build_full_table(df))

    # Footer
    parts.append("<footer>Generated by <code>scripts/credible_resource_report.py</code> "
                 "&mdash; varTFBridge</footer>")
    parts.append("</body></html>")

    # ── Write ────────────────────────────────────────────────────────────────
    os.makedirs(os.path.dirname(OUT_HTML) or ".", exist_ok=True)
    with open(OUT_HTML, "w") as f:
        f.write("\n".join(parts))
    print(f"\nSaved: {OUT_HTML}")
    print("Done.")


if __name__ == "__main__":
    main()
