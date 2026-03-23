#!/usr/bin/env python3
"""Compare var2tfbs results across three motif databases: Old JASPAR, New JASPAR 2026, H14CORE.

Generates an interactive Plotly HTML report at results/motif_db_comparison_report.html
"""

import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import plotly.express as px
import numpy as np
from pathlib import Path
from collections import Counter

ROOT = Path(__file__).resolve().parent.parent

# ── Load data ──────────────────────────────────────────────────────────────────

def load_results():
    """Load all six result files."""
    files = {
        # Common variants
        "comvar_old":     ROOT / "results/comvar_var2tfbs_results/K562_var2tfbs.csv",
        "comvar_jaspar":  ROOT / "results/comvar_var2tfbs_jaspar/K562_var2tfbs.csv",
        "comvar_h14core": ROOT / "results/comvar_var2tfbs_h14core/K562_var2tfbs.csv",
        # Rare variants
        "rarevar_old":     ROOT / "results/rarevar_var2tfbs_results/K562_rarevar_var2tfbs.csv",
        "rarevar_jaspar":  ROOT / "results/rarevar_var2tfbs_jaspar/K562_rarevar_var2tfbs.csv",
        "rarevar_h14core": ROOT / "results/rarevar_var2tfbs_h14core/K562_rarevar_var2tfbs.csv",
    }
    dfs = {}
    for name, path in files.items():
        df = pd.read_csv(path)
        dfs[name] = df
        print(f"Loaded {name}: {len(df)} rows, {df['rsID'].nunique()} variants, {df['TF'].nunique()} TFs")
    return dfs


def tf_change_counts(df):
    """Count TF_change categories."""
    cats = ["Create", "Disrupt", "Increase", "Decrease", "Unchange"]
    counts = df["TF_change"].value_counts()
    return {c: counts.get(c, 0) for c in cats}


# ── Build report ───────────────────────────────────────────────────────────────

def build_report(dfs):
    figs = []

    # --- 1. Overview bar chart: row counts, variant counts, TF counts ---
    labels = ["Old JASPAR", "JASPAR 2026", "H14CORE"]
    comvar_keys = ["comvar_old", "comvar_jaspar", "comvar_h14core"]
    rarevar_keys = ["rarevar_old", "rarevar_jaspar", "rarevar_h14core"]

    fig1 = make_subplots(
        rows=1, cols=3,
        subplot_titles=["Total Variant-TF Pairs", "Unique Variants", "Unique TFs"],
        horizontal_spacing=0.08,
    )

    colors_com = ["#636EFA", "#636EFA", "#636EFA"]
    colors_rare = ["#EF553B", "#EF553B", "#EF553B"]
    patterns_db = ["", "/", "x"]

    for col_idx, (metric, fn) in enumerate([
        ("Rows", lambda df: len(df)),
        ("Variants", lambda df: df["rsID"].nunique()),
        ("TFs", lambda df: df["TF"].nunique()),
    ], 1):
        com_vals = [fn(dfs[k]) for k in comvar_keys]
        rare_vals = [fn(dfs[k]) for k in rarevar_keys]

        fig1.add_trace(go.Bar(
            name="Common" if col_idx == 1 else None,
            x=labels, y=com_vals,
            marker_color="#636EFA",
            marker_pattern_shape=patterns_db,
            text=com_vals, textposition="outside",
            legendgroup="Common", showlegend=(col_idx == 1),
        ), row=1, col=col_idx)

        fig1.add_trace(go.Bar(
            name="Rare" if col_idx == 1 else None,
            x=labels, y=rare_vals,
            marker_color="#EF553B",
            marker_pattern_shape=patterns_db,
            text=rare_vals, textposition="outside",
            legendgroup="Rare", showlegend=(col_idx == 1),
        ), row=1, col=col_idx)

    fig1.update_layout(
        title="Overview: Three Motif Databases Compared",
        barmode="group", height=450, width=1100,
        legend=dict(orientation="h", yanchor="bottom", y=-0.15, xanchor="center", x=0.5),
    )
    figs.append(("overview", fig1))

    # --- 2. TF_change distribution (common variants) ---
    cats = ["Create", "Disrupt", "Increase", "Decrease", "Unchange"]
    cat_colors = {"Create": "#00CC96", "Disrupt": "#EF553B", "Increase": "#636EFA",
                  "Decrease": "#FFA15A", "Unchange": "#AB63FA"}

    fig2 = make_subplots(
        rows=1, cols=2,
        subplot_titles=["Common Variants", "Rare Variants"],
        horizontal_spacing=0.12,
    )

    for col_idx, (var_type, keys) in enumerate([
        ("Common", comvar_keys), ("Rare", rarevar_keys)
    ], 1):
        for i, (key, label) in enumerate(zip(keys, labels)):
            counts = tf_change_counts(dfs[key])
            vals = [counts[c] for c in cats]
            fig2.add_trace(go.Bar(
                name=label if col_idx == 1 else None,
                x=cats, y=vals,
                text=vals, textposition="outside",
                marker_color=["#636EFA", "#00CC96", "#EF553B"][i],
                legendgroup=label, showlegend=(col_idx == 1),
                opacity=0.85,
            ), row=1, col=col_idx)

    fig2.update_layout(
        title="TF_change Distribution by Database",
        barmode="group", height=450, width=1100,
        legend=dict(orientation="h", yanchor="bottom", y=-0.15, xanchor="center", x=0.5),
    )
    figs.append(("tf_change", fig2))

    # --- 3. Variant coverage Venn-like comparison (common variants) ---
    # Since Plotly doesn't do Venn diagrams, use an UpSet-style bar chart
    old_vars = set(dfs["comvar_old"]["rsID"].unique())
    jaspar_vars = set(dfs["comvar_jaspar"]["rsID"].unique())
    h14core_vars = set(dfs["comvar_h14core"]["rsID"].unique())

    # Compute intersections
    all_three = old_vars & jaspar_vars & h14core_vars
    old_only = old_vars - jaspar_vars - h14core_vars
    jaspar_only = jaspar_vars - old_vars - h14core_vars
    h14core_only = h14core_vars - old_vars - jaspar_vars
    old_jaspar = (old_vars & jaspar_vars) - h14core_vars
    old_h14 = (old_vars & h14core_vars) - jaspar_vars
    jaspar_h14 = (jaspar_vars & h14core_vars) - old_vars

    upset_labels = [
        "All Three", "Old∩JASPAR only", "Old∩H14 only", "JASPAR∩H14 only",
        "Old only", "JASPAR only", "H14CORE only"
    ]
    upset_vals = [
        len(all_three), len(old_jaspar), len(old_h14), len(jaspar_h14),
        len(old_only), len(jaspar_only), len(h14core_only)
    ]

    fig3 = go.Figure(go.Bar(
        x=upset_labels, y=upset_vals,
        text=upset_vals, textposition="outside",
        marker_color=["#636EFA", "#00CC96", "#FFA15A", "#AB63FA", "#FF6692", "#19D3F3", "#B6E880"],
    ))
    fig3.update_layout(
        title="Common Variant Coverage: Intersection of Databases",
        yaxis_title="Number of variants",
        height=420, width=900,
    )
    figs.append(("variant_overlap", fig3))

    # --- 4. TF overlap: which TFs are shared vs unique across databases ---
    # Exclude Unchange to focus on functional TFs
    def get_functional_tfs(df):
        return set(df.loc[df["TF_change"] != "Unchange", "TF"].unique())

    old_tfs = get_functional_tfs(dfs["comvar_old"])
    jaspar_tfs = get_functional_tfs(dfs["comvar_jaspar"])
    h14core_tfs = get_functional_tfs(dfs["comvar_h14core"])

    tf_all = old_tfs & jaspar_tfs & h14core_tfs
    tf_jaspar_only = jaspar_tfs - old_tfs - h14core_tfs
    tf_h14_only = h14core_tfs - old_tfs - jaspar_tfs
    tf_old_only = old_tfs - jaspar_tfs - h14core_tfs
    tf_jaspar_h14 = (jaspar_tfs & h14core_tfs) - old_tfs
    tf_old_jaspar = (old_tfs & jaspar_tfs) - h14core_tfs
    tf_old_h14 = (old_tfs & h14core_tfs) - jaspar_tfs

    tf_upset_labels = [
        "All Three", "Old∩JASPAR", "Old∩H14", "JASPAR∩H14",
        "Old only", "JASPAR only", "H14CORE only"
    ]
    tf_upset_vals = [
        len(tf_all), len(tf_old_jaspar), len(tf_old_h14), len(tf_jaspar_h14),
        len(tf_old_only), len(tf_jaspar_only), len(tf_h14_only)
    ]

    fig4 = go.Figure(go.Bar(
        x=tf_upset_labels, y=tf_upset_vals,
        text=tf_upset_vals, textposition="outside",
        marker_color=["#636EFA", "#00CC96", "#FFA15A", "#AB63FA", "#FF6692", "#19D3F3", "#B6E880"],
    ))
    fig4.update_layout(
        title="Functional TFs (excl. Unchange): Intersection of Databases (Common Variants)",
        yaxis_title="Number of TFs",
        height=420, width=900,
    )
    figs.append(("tf_overlap", fig4))

    # --- 5. Per-variant TF hit count comparison (JASPAR 2026 vs H14CORE) ---
    com_jaspar_hits = dfs["comvar_jaspar"].groupby("rsID").size().rename("jaspar_hits")
    com_h14_hits = dfs["comvar_h14core"].groupby("rsID").size().rename("h14core_hits")
    hits_df = pd.concat([com_jaspar_hits, com_h14_hits], axis=1).fillna(0).astype(int)

    fig5 = go.Figure()
    fig5.add_trace(go.Scatter(
        x=hits_df["jaspar_hits"], y=hits_df["h14core_hits"],
        mode="markers", marker=dict(size=5, opacity=0.5, color="#636EFA"),
        text=hits_df.index,
        hovertemplate="<b>%{text}</b><br>JASPAR: %{x}<br>H14CORE: %{y}<extra></extra>",
    ))
    max_val = max(hits_df["jaspar_hits"].max(), hits_df["h14core_hits"].max())
    fig5.add_trace(go.Scatter(
        x=[0, max_val], y=[0, max_val],
        mode="lines", line=dict(dash="dash", color="gray"),
        showlegend=False,
    ))
    fig5.update_layout(
        title="Per-Variant TF Hit Count: JASPAR 2026 vs H14CORE (Common Variants)",
        xaxis_title="JASPAR 2026 hits per variant",
        yaxis_title="H14CORE hits per variant",
        height=500, width=600,
    )
    figs.append(("hits_scatter", fig5))

    # --- 6. TF_change agreement heatmap (JASPAR 2026 vs H14CORE, common variants) ---
    # For shared rsID-TF pairs, how often do they agree on TF_change?
    jaspar_pairs = dfs["comvar_jaspar"][["rsID", "TF", "TF_change"]].copy()
    jaspar_pairs = jaspar_pairs.rename(columns={"TF_change": "TF_change_jaspar"})
    h14_pairs = dfs["comvar_h14core"][["rsID", "TF", "TF_change"]].copy()
    h14_pairs = h14_pairs.rename(columns={"TF_change": "TF_change_h14core"})

    merged = jaspar_pairs.merge(h14_pairs, on=["rsID", "TF"], how="inner")
    print(f"\nShared rsID-TF pairs (JASPAR vs H14CORE): {len(merged)}")

    if len(merged) > 0:
        # Build confusion matrix
        cats_all = ["Create", "Disrupt", "Increase", "Decrease", "Unchange"]
        conf = pd.crosstab(
            merged["TF_change_jaspar"], merged["TF_change_h14core"],
            dropna=False
        ).reindex(index=cats_all, columns=cats_all, fill_value=0)

        fig6 = go.Figure(go.Heatmap(
            z=conf.values,
            x=conf.columns.tolist(),
            y=conf.index.tolist(),
            text=conf.values,
            texttemplate="%{text}",
            colorscale="Blues",
            showscale=True,
        ))
        fig6.update_layout(
            title=f"TF_change Agreement: JASPAR 2026 vs H14CORE ({len(merged)} shared rsID-TF pairs)",
            xaxis_title="H14CORE TF_change",
            yaxis_title="JASPAR 2026 TF_change",
            height=500, width=600,
        )
        figs.append(("agreement_heatmap", fig6))

        # Compute agreement rate
        agree = (merged["TF_change_jaspar"] == merged["TF_change_h14core"]).sum()
        print(f"Agreement: {agree}/{len(merged)} ({agree/len(merged)*100:.1f}%)")
    else:
        print("No shared rsID-TF pairs found.")

    # --- 7. Top TFs by functional hits (Create/Disrupt) per database ---
    def top_functional_tfs(df, n=20):
        func = df[df["TF_change"].isin(["Create", "Disrupt"])]
        return func["TF"].value_counts().head(n)

    fig7 = make_subplots(
        rows=1, cols=3,
        subplot_titles=["Old JASPAR", "JASPAR 2026", "H14CORE"],
        horizontal_spacing=0.08,
    )

    for col_idx, (key, color) in enumerate([
        ("comvar_old", "#636EFA"), ("comvar_jaspar", "#00CC96"), ("comvar_h14core", "#EF553B")
    ], 1):
        top = top_functional_tfs(dfs[key], 15)
        fig7.add_trace(go.Bar(
            y=top.index[::-1], x=top.values[::-1],
            orientation="h",
            marker_color=color,
            text=top.values[::-1], textposition="outside",
            showlegend=False,
        ), row=1, col=col_idx)

    fig7.update_layout(
        title="Top 15 TFs by Functional Hits (Create + Disrupt) — Common Variants",
        height=550, width=1200,
    )
    figs.append(("top_tfs", fig7))

    # --- 8. H14CORE unique TFs not in JASPAR ---
    h14_unique_func = h14core_tfs - jaspar_tfs
    if h14_unique_func:
        h14_func_df = dfs["comvar_h14core"][
            (dfs["comvar_h14core"]["TF"].isin(h14_unique_func)) &
            (dfs["comvar_h14core"]["TF_change"].isin(["Create", "Disrupt"]))
        ]
        top_unique = h14_func_df["TF"].value_counts().head(20)

        fig8 = go.Figure(go.Bar(
            y=top_unique.index[::-1], x=top_unique.values[::-1],
            orientation="h",
            marker_color="#EF553B",
            text=top_unique.values[::-1], textposition="outside",
        ))
        fig8.update_layout(
            title=f"Top 20 H14CORE-Unique Functional TFs (not in JASPAR) — {len(h14_unique_func)} total",
            xaxis_title="Create + Disrupt hits",
            height=550, width=700,
        )
        figs.append(("h14core_unique_tfs", fig8))

    # --- 9. Key variant: rs112233623 comparison ---
    rs_id = "6:41957259_T_C"
    rs_rows = []
    for key, label in [("comvar_old", "Old JASPAR"), ("comvar_jaspar", "JASPAR 2026"), ("comvar_h14core", "H14CORE")]:
        subset = dfs[key][dfs[key]["rsID"] == rs_id]
        if len(subset) > 0:
            for _, row in subset.iterrows():
                rs_rows.append({
                    "Database": label,
                    "TF": row["TF"],
                    "TF_change": row["TF_change"],
                    "p_ref": row.get("p-value_ref", None),
                    "p_alt": row.get("p-value_alt", None),
                    "motif_id_ref": row.get("motif_id_ref", ""),
                    "motif_id_alt": row.get("motif_id_alt", ""),
                })

    if rs_rows:
        rs_df = pd.DataFrame(rs_rows)
        # Functional only
        rs_func = rs_df[rs_df["TF_change"] != "Unchange"].sort_values(["Database", "TF"])

        cat_colors_map = {"Create": "#00CC96", "Disrupt": "#EF553B", "Increase": "#636EFA",
                          "Decrease": "#FFA15A"}

        fig9 = go.Figure()
        for cat, color in cat_colors_map.items():
            sub = rs_func[rs_func["TF_change"] == cat]
            if len(sub) > 0:
                fig9.add_trace(go.Bar(
                    x=[sub["Database"], sub["TF"]],
                    y=[1] * len(sub),
                    name=cat,
                    marker_color=color,
                    hovertemplate=(
                        "<b>%{x}</b><br>"
                        "Change: " + cat + "<br>"
                        "<extra></extra>"
                    ),
                ))

        fig9.update_layout(
            title=f"rs112233623 (6:41957259_T_C): TF Binding Changes Across Databases",
            barmode="stack",
            yaxis_title="Count",
            height=500, width=1000,
        )
        figs.append(("rs112233623", fig9))

    # --- 10. Summary table ---
    summary_rows = []
    for var_type, keys in [("Common", comvar_keys), ("Rare", rarevar_keys)]:
        for key, label in zip(keys, labels):
            df = dfs[key]
            counts = tf_change_counts(df)
            func_pct = (counts["Create"] + counts["Disrupt"]) / len(df) * 100 if len(df) > 0 else 0
            summary_rows.append({
                "Variant Type": var_type,
                "Database": label,
                "Total Pairs": len(df),
                "Variants": df["rsID"].nunique(),
                "TFs": df["TF"].nunique(),
                "Create": counts["Create"],
                "Disrupt": counts["Disrupt"],
                "Increase": counts["Increase"],
                "Decrease": counts["Decrease"],
                "Unchange": counts["Unchange"],
                "Functional %": f"{func_pct:.1f}%",
            })

    summary_df = pd.DataFrame(summary_rows)

    fig10 = go.Figure(go.Table(
        header=dict(
            values=list(summary_df.columns),
            fill_color="#636EFA",
            font=dict(color="white", size=12),
            align="center",
        ),
        cells=dict(
            values=[summary_df[c] for c in summary_df.columns],
            fill_color=[["#f0f0f0", "white"] * 3] * len(summary_df.columns),
            align="center",
            font=dict(size=11),
        ),
    ))
    fig10.update_layout(
        title="Summary Statistics",
        height=300, width=1100,
    )
    figs.append(("summary_table", fig10))

    return figs


# ── Write HTML ─────────────────────────────────────────────────────────────────

def write_html(figs, out_path):
    """Combine all figures into a single HTML file."""
    html_parts = [
        "<!DOCTYPE html>",
        "<html><head>",
        '<meta charset="utf-8">',
        "<title>Motif Database Comparison Report</title>",
        '<script src="https://cdn.plot.ly/plotly-latest.min.js"></script>',
        "<style>",
        "body { font-family: Arial, sans-serif; max-width: 1200px; margin: 0 auto; padding: 20px; }",
        "h1 { color: #333; border-bottom: 2px solid #636EFA; padding-bottom: 10px; }",
        "h2 { color: #555; margin-top: 40px; }",
        ".section { margin-bottom: 40px; }",
        ".note { background: #f8f9fa; border-left: 4px solid #636EFA; padding: 12px 16px; margin: 10px 0; }",
        "</style>",
        "</head><body>",
        "<h1>Motif Database Comparison Report</h1>",
        '<p class="note"><strong>Databases compared:</strong> Old JASPAR (pre-update), JASPAR 2026 (non-redundant core vertebrates), H14CORE (HOCOMOCO v14 core, ChIP-seq + HT-SELEX)</p>',
    ]

    section_titles = {
        "summary_table": "Summary Statistics",
        "overview": "Overview: Database Scale Comparison",
        "tf_change": "TF_change Distribution",
        "variant_overlap": "Variant Coverage Overlap (Common Variants)",
        "tf_overlap": "Functional TF Overlap (Common Variants)",
        "hits_scatter": "Per-Variant Hit Count: JASPAR vs H14CORE",
        "agreement_heatmap": "TF_change Agreement Between Databases",
        "top_tfs": "Top Functional TFs by Database",
        "h14core_unique_tfs": "H14CORE-Unique Functional TFs",
        "rs112233623": "Case Study: rs112233623 (GATA1::TAL1 → CCND3)",
    }

    # Reorder: summary first
    ordered = ["summary_table"] + [k for k, _ in figs if k != "summary_table"]

    for fig_name, fig in figs:
        title = section_titles.get(fig_name, fig_name)
        div_id = f"plot_{fig_name}"
        html_parts.append(f'<div class="section">')
        html_parts.append(f"<h2>{title}</h2>")
        html_parts.append(f'<div id="{div_id}"></div>')
        fig_json = fig.to_json()
        html_parts.append(f"<script>Plotly.newPlot('{div_id}', {fig_json});</script>")
        html_parts.append("</div>")

    html_parts.append("</body></html>")

    out_path.write_text("\n".join(html_parts))
    print(f"\nReport written to: {out_path}")


# ── Main ───────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    dfs = load_results()
    figs = build_report(dfs)

    # Reorder: put summary_table first
    figs_ordered = sorted(figs, key=lambda x: 0 if x[0] == "summary_table" else 1)

    out_path = ROOT / "results" / "motif_db_comparison_report.html"
    write_html(figs_ordered, out_path)
