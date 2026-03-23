#!/usr/bin/env python3
"""
Generate report and per-phase metadata for downloaded K562 TF ChIP-seq
narrowPeak files from ENCODE.

Produces:
  - Per-phase metadata TSVs in each subfolder (ENCODE2/3/4)
  - Interactive Plotly HTML5 report with overview statistics

Usage:
    python scripts/encode_chip_report.py \
        --data-dir data/TF_ChIP/K562_narrowPeak \
        --out-report results/K562_ChIP_narrowPeak_report.html
"""

import argparse
import gzip
import os
from collections import defaultdict

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import plotly.express as px
from tqdm import tqdm


def load_metadata(data_dir: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load selected and all-files metadata."""
    sel = pd.read_csv(os.path.join(data_dir, "K562_ChIP_narrowPeak_metadata.tsv"), sep="\t")
    all_f = pd.read_csv(os.path.join(data_dir, "K562_ChIP_narrowPeak_all_files.tsv"), sep="\t")
    return sel, all_f


def save_phase_metadata(sel: pd.DataFrame, data_dir: str):
    """Save per-phase metadata TSVs into each subfolder."""
    for phase in ["ENCODE2", "ENCODE3", "ENCODE4"]:
        phase_df = sel[sel["award_rfa"] == phase].copy()
        phase_dir = os.path.join(data_dir, phase)
        if not os.path.isdir(phase_dir):
            continue
        out_path = os.path.join(phase_dir, f"K562_ChIP_{phase}_metadata.tsv")
        phase_df.to_csv(out_path, sep="\t", index=False)
        print(f"  {phase}: {len(phase_df)} files -> {out_path}")


def compute_peak_stats(data_dir: str, sel: pd.DataFrame, phase: str = "ENCODE4") -> pd.DataFrame:
    """Read narrowPeak files for a phase and compute peak count and length stats."""
    phase_sel = sel[sel["award_rfa"] == phase].copy()
    phase_dir = os.path.join(data_dir, phase)

    records = []
    for _, row in tqdm(phase_sel.iterrows(), total=len(phase_sel), desc=f"Reading {phase} peaks"):
        fname = f"{row['tf_name']}_{row['experiment_accession']}_{row['file_accession']}.bed.gz"
        fpath = os.path.join(phase_dir, fname)
        if not os.path.exists(fpath):
            continue

        lengths = []
        with gzip.open(fpath, "rt") as f:
            for line in f:
                cols = line.strip().split("\t")
                if len(cols) >= 3:
                    lengths.append(int(cols[2]) - int(cols[1]))

        if lengths:
            arr = np.array(lengths)
            records.append({
                "tf_name": row["tf_name"],
                "experiment_accession": row["experiment_accession"],
                "file_accession": row["file_accession"],
                "n_peaks": len(arr),
                "mean_length": arr.mean(),
                "median_length": np.median(arr),
                "min_length": arr.min(),
                "max_length": arr.max(),
                "total_bp": arr.sum(),
            })

    return pd.DataFrame(records)


def compute_crispr_overlap(data_dir: str, sel: pd.DataFrame, crispr_path: str,
                           phase: str = "ENCODE4") -> pd.DataFrame:
    """Compute overlap between ENCODE4 ChIP-seq peaks and CRISPR-validated enhancers."""
    import subprocess
    import tempfile

    # Load CRISPR data
    crispr = pd.read_csv(crispr_path, sep="\t", compression="gzip")
    crispr = crispr[crispr["CellType"] == "K562"].copy()

    # Split into significant (validated enhancers) and non-significant
    crispr_sig = crispr[crispr["Significant"] == True][["chrom", "chromStart", "chromEnd"]].drop_duplicates()
    crispr_ns = crispr[crispr["Significant"] == False][["chrom", "chromStart", "chromEnd"]].drop_duplicates()

    print(f"  CRISPR regions: {len(crispr_sig)} significant, {len(crispr_ns)} non-significant")

    # Write CRISPR BEDs to temp files
    sig_bed = tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False)
    for _, r in crispr_sig.iterrows():
        sig_bed.write(f"{r['chrom']}\t{r['chromStart']}\t{r['chromEnd']}\n")
    sig_bed.close()

    ns_bed = tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False)
    for _, r in crispr_ns.iterrows():
        ns_bed.write(f"{r['chrom']}\t{r['chromStart']}\t{r['chromEnd']}\n")
    ns_bed.close()

    # Sort CRISPR BEDs
    for bed_path in [sig_bed.name, ns_bed.name]:
        subprocess.run(f"sort -k1,1 -k2,2n {bed_path} -o {bed_path}", shell=True, check=True)

    # For each ENCODE4 TF, compute overlap
    phase_sel = sel[sel["award_rfa"] == phase].copy()
    phase_dir = os.path.join(data_dir, phase)

    records = []
    for _, row in tqdm(phase_sel.iterrows(), total=len(phase_sel), desc="CRISPR overlap"):
        fname = f"{row['tf_name']}_{row['experiment_accession']}_{row['file_accession']}.bed.gz"
        fpath = os.path.join(phase_dir, fname)
        if not os.path.exists(fpath):
            continue

        # Decompress and sort peaks
        peak_bed = tempfile.NamedTemporaryFile(mode="w", suffix=".bed", delete=False)
        with gzip.open(fpath, "rt") as f:
            for line in f:
                cols = line.strip().split("\t")
                if len(cols) >= 3:
                    peak_bed.write(f"{cols[0]}\t{cols[1]}\t{cols[2]}\n")
        peak_bed.close()
        subprocess.run(f"sort -k1,1 -k2,2n {peak_bed.name} -o {peak_bed.name}", shell=True, check=True)

        # Count total peaks
        n_peaks = int(subprocess.run(f"wc -l < {peak_bed.name}", shell=True, capture_output=True, text=True).stdout.strip())

        # Overlap with significant CRISPR regions
        result_sig = subprocess.run(
            f"bedtools intersect -a {sig_bed.name} -b {peak_bed.name} -u | wc -l",
            shell=True, capture_output=True, text=True
        )
        n_sig_overlap = int(result_sig.stdout.strip())

        # Overlap with non-significant CRISPR regions
        result_ns = subprocess.run(
            f"bedtools intersect -a {ns_bed.name} -b {peak_bed.name} -u | wc -l",
            shell=True, capture_output=True, text=True
        )
        n_ns_overlap = int(result_ns.stdout.strip())

        records.append({
            "tf_name": row["tf_name"],
            "n_peaks": n_peaks,
            "crispr_sig_total": len(crispr_sig),
            "crispr_sig_overlap": n_sig_overlap,
            "crispr_sig_pct": round(100 * n_sig_overlap / len(crispr_sig), 2) if len(crispr_sig) > 0 else 0,
            "crispr_ns_total": len(crispr_ns),
            "crispr_ns_overlap": n_ns_overlap,
            "crispr_ns_pct": round(100 * n_ns_overlap / len(crispr_ns), 2) if len(crispr_ns) > 0 else 0,
        })

        os.unlink(peak_bed.name)

    os.unlink(sig_bed.name)
    os.unlink(ns_bed.name)

    df = pd.DataFrame(records)
    if len(df) > 0:
        # Compute fold enrichment: (sig_overlap/sig_total) / (ns_overlap/ns_total)
        sig_rate = df["crispr_sig_overlap"] / df["crispr_sig_total"]
        ns_rate = df["crispr_ns_overlap"] / df["crispr_ns_total"]
        df["fold_enrichment"] = (sig_rate / ns_rate.replace(0, np.nan)).round(2)
    return df


def build_report(sel: pd.DataFrame, all_f: pd.DataFrame, out_path: str,
                 e4_stats: pd.DataFrame = None, crispr_stats: pd.DataFrame = None):
    """Build interactive Plotly HTML5 report."""
    # Derived columns
    sel = sel.copy()
    sel["file_size_kb"] = sel["file_size"] / 1e3
    sel["year"] = pd.to_datetime(sel["date_released"]).dt.year

    all_f = all_f.copy()
    all_f["file_size_kb"] = all_f["file_size"] / 1e3
    all_f["year"] = pd.to_datetime(all_f["date_released"]).dt.year

    # Color map
    phase_colors = {"ENCODE2": "#636EFA", "ENCODE3": "#EF553B", "ENCODE4": "#00CC96"}

    # --- Figure 1: TF Venn overlap (as bar chart showing unique/shared counts) ---
    e2_tfs = set(all_f[all_f["award_rfa"] == "ENCODE2"]["tf_name"])
    e3_tfs = set(all_f[all_f["award_rfa"] == "ENCODE3"]["tf_name"])
    e4_tfs = set(all_f[all_f["award_rfa"] == "ENCODE4"]["tf_name"])
    all_tfs = e2_tfs | e3_tfs | e4_tfs

    venn_data = {
        "E2 only": len(e2_tfs - e3_tfs - e4_tfs),
        "E3 only": len(e3_tfs - e2_tfs - e4_tfs),
        "E4 only": len(e4_tfs - e2_tfs - e3_tfs),
        "E2∩E3": len((e2_tfs & e3_tfs) - e4_tfs),
        "E2∩E4": len((e2_tfs & e4_tfs) - e3_tfs),
        "E3∩E4": len((e3_tfs & e4_tfs) - e2_tfs),
        "E2∩E3∩E4": len(e2_tfs & e3_tfs & e4_tfs),
    }

    fig1 = go.Figure(go.Bar(
        x=list(venn_data.keys()),
        y=list(venn_data.values()),
        marker_color=["#636EFA", "#EF553B", "#00CC96", "#AB63FA", "#FFA15A", "#19D3F3", "#FF6692"],
        text=list(venn_data.values()),
        textposition="outside",
    ))
    fig1.update_layout(
        title=f"TF Overlap Across ENCODE Phases (Union: {len(all_tfs)} TFs)",
        yaxis_title="Number of TFs",
        xaxis_title="Phase Intersection",
        height=400,
    )

    # --- Figure 2: Files per phase (all vs selected) ---
    phase_all = all_f.groupby("award_rfa").size().reindex(["ENCODE2", "ENCODE3", "ENCODE4"], fill_value=0)
    phase_sel = sel.groupby("award_rfa").size().reindex(["ENCODE2", "ENCODE3", "ENCODE4"], fill_value=0)
    phase_tf = sel.groupby("award_rfa")["tf_name"].nunique().reindex(["ENCODE2", "ENCODE3", "ENCODE4"], fill_value=0)

    fig2 = go.Figure()
    fig2.add_trace(go.Bar(
        x=phase_all.index.tolist(), y=phase_all.values.tolist(), name="All files",
        marker_color=[phase_colors[p] for p in phase_all.index], opacity=0.4,
        text=phase_all.values.tolist(), textposition="outside",
    ))
    fig2.add_trace(go.Bar(
        x=phase_sel.index.tolist(), y=phase_sel.values.tolist(), name="Selected (best/TF)",
        marker_color=[phase_colors[p] for p in phase_sel.index],
        text=[f"{int(v)} ({int(t)} TFs)" for v, t in zip(phase_sel.values, phase_tf.values)],
        textposition="outside",
    ))
    fig2.update_layout(
        title="NarrowPeak Files per ENCODE Phase",
        yaxis_title="Number of Files",
        barmode="group",
        height=400,
    )

    # --- Figure 5: Top 30 TFs by file size ---
    top30 = sel.nlargest(30, "file_size_kb")
    fig5 = go.Figure(go.Bar(
        x=top30["file_size_kb"].tolist(),
        y=top30["tf_name"].tolist(),
        orientation="h",
        marker_color=[phase_colors[r] for r in top30["award_rfa"]],
        text=[f"{r['award_rfa']} | {int(r['file_size_kb'])} KB" for _, r in top30.iterrows()],
        textposition="outside",
    ))
    fig5.update_layout(
        title="Top 30 TFs by File Size (proxy for peak count)",
        xaxis_title="File Size (KB)",
        yaxis=dict(autorange="reversed"),
        height=700,
        margin=dict(l=120),
    )

    # --- Figure 6: TF family breakdown (based on name prefix) ---
    def classify_tf(name):
        if name.startswith("ZNF") or name.startswith("ZFP"):
            return "Zinc Finger (ZNF/ZFP)"
        if name.startswith("ZC3H") or name.startswith("ZSCAN") or name.startswith("ZKSCAN") or name.startswith("ZBTB"):
            return "Zinc Finger (other)"
        if name.startswith("RBM") or name.startswith("HNRNP") or name.startswith("SRSF"):
            return "RNA Binding"
        if name.startswith("HDAC") or name.startswith("KDM") or name.startswith("SMRC") or name.startswith("SMAR"):
            return "Chromatin Remodeling"
        if name.startswith("POLR"):
            return "RNA Polymerase"
        if name.startswith("STAT"):
            return "STAT Family"
        if name.startswith("NR") or name.startswith("ESR"):
            return "Nuclear Receptor"
        if name.startswith("GATA"):
            return "GATA Family"
        if name.startswith("E2F"):
            return "E2F Family"
        if name.startswith("MCM"):
            return "MCM (Replication)"
        return "Other TFs"

    sel_copy = sel.copy()
    sel_copy["tf_family"] = sel_copy["tf_name"].apply(classify_tf)
    family_phase = sel_copy.groupby(["tf_family", "award_rfa"]).size().reset_index(name="count")

    fig6 = go.Figure()
    for phase in ["ENCODE2", "ENCODE3", "ENCODE4"]:
        df_p = family_phase[family_phase["award_rfa"] == phase]
        fig6.add_trace(go.Bar(
            x=df_p["tf_family"].tolist(), y=df_p["count"].tolist(), name=phase,
            marker_color=phase_colors[phase],
        ))
    fig6.update_layout(
        title="TF Families by ENCODE Phase",
        xaxis_title="TF Family",
        yaxis_title="Number of TFs",
        barmode="stack",
        height=450,
        xaxis_tickangle=-30,
    )

    # --- Build summary table ---
    summary_rows = []
    for phase in ["ENCODE2", "ENCODE3", "ENCODE4"]:
        p_sel = sel[sel["award_rfa"] == phase]
        p_all = all_f[all_f["award_rfa"] == phase]
        summary_rows.append({
            "Phase": phase,
            "Experiments (all)": p_all["experiment_accession"].nunique(),
            "Files (all)": len(p_all),
            "TFs (all)": p_all["tf_name"].nunique(),
            "Selected files": len(p_sel),
            "Selected TFs": p_sel["tf_name"].nunique(),
            "Total size (MB)": f"{p_sel['file_size'].sum() / 1e6:.1f}",
            "Median size (KB)": f"{p_sel['file_size_kb'].median():.0f}",
            "Year range": f"{p_all['year'].min()}-{p_all['year'].max()}",
        })
    # Union row
    summary_rows.append({
        "Phase": "Union",
        "Experiments (all)": all_f["experiment_accession"].nunique(),
        "Files (all)": len(all_f),
        "TFs (all)": all_f["tf_name"].nunique(),
        "Selected files": len(sel),
        "Selected TFs": sel["tf_name"].nunique(),
        "Total size (MB)": f"{sel['file_size'].sum() / 1e6:.1f}",
        "Median size (KB)": f"{sel['file_size_kb'].median():.0f}",
        "Year range": f"{all_f['year'].min()}-{all_f['year'].max()}",
    })
    summary_df = pd.DataFrame(summary_rows)

    fig_table = go.Figure(go.Table(
        header=dict(
            values=list(summary_df.columns),
            fill_color="#2d2d2d",
            font=dict(color="white", size=13),
            align="center",
        ),
        cells=dict(
            values=[summary_df[c] for c in summary_df.columns],
            fill_color=[["#f0f0f0", "#f0f0f0", "#f0f0f0", "#d4edda"]] * len(summary_df.columns),
            align="center",
            font=dict(size=12),
        ),
    ))
    fig_table.update_layout(title="Summary Statistics", height=250, margin=dict(t=40, b=10))

    # --- Erythroid-relevant TFs highlight ---
    erythroid_tfs = [
        "GATA1", "GATA2", "TAL1", "KLF1", "NFE2", "BACH1", "MAFK", "MAFG",
        "RUNX1", "SPI1", "MYC", "MYB", "IKZF1", "SOX6", "ETV6", "SMAD1",
        "SMAD2", "SMAD3", "SMAD4", "SMAD5", "CBFB", "MEF2A", "MEF2D",
        "EP300", "CTCF", "RAD21", "SMC3", "STAT5A", "STAT5B",
    ]
    ery_found = sel[sel["tf_name"].isin(erythroid_tfs)].sort_values("tf_name")
    ery_missing = sorted(set(erythroid_tfs) - set(sel["tf_name"]))

    fig_ery = go.Figure(go.Table(
        header=dict(
            values=["TF", "Phase", "Experiment", "File", "Size (KB)", "Released"],
            fill_color="#8B0000",
            font=dict(color="white", size=13),
            align="center",
        ),
        cells=dict(
            values=[
                ery_found["tf_name"],
                ery_found["award_rfa"],
                ery_found["experiment_accession"],
                ery_found["file_accession"],
                (ery_found["file_size"] / 1e3).round(0).astype(int),
                ery_found["date_released"],
            ],
            align="center",
            font=dict(size=12),
        ),
    ))
    missing_text = f"Missing: {', '.join(ery_missing)}" if ery_missing else "All erythroid TFs found"
    fig_ery.update_layout(
        title=f"Erythroid-Relevant TFs ({len(ery_found)}/{len(erythroid_tfs)} found) — {missing_text}",
        height=max(250, 40 * len(ery_found) + 80),
        margin=dict(t=60, b=10),
    )

    # --- ENCODE4 Peak Statistics ---
    e4_figs = []
    if e4_stats is not None and len(e4_stats) > 0:
        e4 = e4_stats.sort_values("n_peaks", ascending=False).copy()

        # Save ENCODE4 peak stats TSV
        e4_stats_path = out_path.replace("_report.html", "_ENCODE4_peak_stats.tsv")
        e4.to_csv(e4_stats_path, sep="\t", index=False)
        print(f"  ENCODE4 peak stats saved to: {e4_stats_path}")

        # Fig E4-1: Peak count distribution
        counts_arr = e4["n_peaks"].values
        hist_vals, hist_edges = np.histogram(counts_arr, bins=30)
        hist_centers = [float((hist_edges[i] + hist_edges[i + 1]) / 2) for i in range(len(hist_vals))]
        hist_labels = [f"{int(hist_edges[i]):,}-{int(hist_edges[i + 1]):,}" for i in range(len(hist_vals))]
        fig_e4_hist = go.Figure(go.Bar(
            x=hist_centers, y=[int(v) for v in hist_vals],
            marker_color="#00CC96", opacity=0.8,
            hovertext=hist_labels,
            hovertemplate="Range: %{hovertext}<br>TFs: %{y}<extra></extra>",
        ))
        fig_e4_hist.update_layout(
            title=f"ENCODE4 Peak Count Distribution ({len(e4)} TFs, median={int(e4['n_peaks'].median()):,}, mean={int(e4['n_peaks'].mean()):,})",
            xaxis_title="Number of Peaks",
            yaxis_title="Number of TFs",
            height=400,
        )
        e4_figs.append((fig_e4_hist, "Peak Count Distribution"))

        # Fig E4-2: Peak length distribution
        len_arr = e4["median_length"].values
        len_vals, len_edges = np.histogram(len_arr, bins=30)
        len_centers = [float((len_edges[i] + len_edges[i + 1]) / 2) for i in range(len(len_vals))]
        len_labels = [f"{int(len_edges[i])}-{int(len_edges[i + 1])} bp" for i in range(len(len_vals))]
        fig_e4_len = go.Figure(go.Bar(
            x=len_centers, y=[int(v) for v in len_vals],
            marker_color="#00CC96", opacity=0.8,
            hovertext=len_labels,
            hovertemplate="Range: %{hovertext}<br>TFs: %{y}<extra></extra>",
        ))
        fig_e4_len.update_layout(
            title=f"ENCODE4 Median Peak Length Distribution (median={int(e4['median_length'].median())} bp, mean={int(e4['median_length'].mean())} bp)",
            xaxis_title="Median Peak Length (bp)",
            yaxis_title="Number of TFs",
            height=400,
        )
        e4_figs.append((fig_e4_len, "Median Peak Length Distribution"))

        # Fig E4-3: Top 30 TFs by peak count
        top30_peaks = e4.head(30)
        fig_e4_top = go.Figure(go.Bar(
            x=top30_peaks["n_peaks"].tolist(),
            y=top30_peaks["tf_name"].tolist(),
            orientation="h",
            marker_color="#00CC96",
            text=[f"{int(r['n_peaks']):,} peaks | {int(r['median_length'])} bp median" for _, r in top30_peaks.iterrows()],
            textposition="outside",
        ))
        fig_e4_top.update_layout(
            title="ENCODE4 Top 30 TFs by Peak Count",
            xaxis_title="Number of Peaks",
            yaxis=dict(autorange="reversed"),
            height=700,
            margin=dict(l=120, r=200),
        )
        e4_figs.append((fig_e4_top, "Top 30 TFs by Peak Count"))

        # Fig E4-4: Scatter — peak count vs median peak length
        fig_e4_scatter = go.Figure(go.Scatter(
            x=e4["n_peaks"].tolist(),
            y=e4["median_length"].tolist(),
            mode="markers",
            marker=dict(size=7, color="#00CC96", opacity=0.7, line=dict(width=0.5, color="#006644")),
            text=e4["tf_name"].tolist(),
            hovertemplate="%{text}<br>Peaks: %{x:,}<br>Median length: %{y:.0f} bp<extra></extra>",
        ))
        fig_e4_scatter.update_layout(
            title="ENCODE4: Peak Count vs Median Peak Length",
            xaxis_title="Number of Peaks",
            yaxis_title="Median Peak Length (bp)",
            height=500,
        )
        e4_figs.append((fig_e4_scatter, "Peak Count vs Median Length"))

        # Fig E4-5: Full ENCODE4 TF table
        fig_e4_table = go.Figure(go.Table(
            header=dict(
                values=["TF", "Peaks", "Median Length (bp)", "Mean Length (bp)", "Total Coverage (Mb)", "Experiment"],
                fill_color="#006644",
                font=dict(color="white", size=13),
                align="center",
            ),
            cells=dict(
                values=[
                    e4["tf_name"].tolist(),
                    [f"{int(x):,}" for x in e4["n_peaks"]],
                    [int(x) for x in e4["median_length"]],
                    [int(x) for x in e4["mean_length"]],
                    [round(float(x) / 1e6, 2) for x in e4["total_bp"]],
                    e4["experiment_accession"].tolist(),
                ],
                align="center",
                font=dict(size=11),
            ),
        ))
        fig_e4_table.update_layout(
            title=f"ENCODE4 Peak Statistics — All {len(e4)} TFs",
            height=max(400, 25 * len(e4) + 80),
            margin=dict(t=40, b=10),
        )
        e4_figs.append((fig_e4_table, "Complete ENCODE4 TF Peak Table"))

    # --- CRISPR Validation Section ---
    crispr_figs = []
    if crispr_stats is not None and len(crispr_stats) > 0:
        cr = crispr_stats.sort_values("crispr_sig_overlap", ascending=False).copy()

        # Save CRISPR stats TSV
        cr_stats_path = out_path.replace("_report.html", "_ENCODE4_crispr_overlap.tsv")
        cr.to_csv(cr_stats_path, sep="\t", index=False)
        print(f"  CRISPR overlap stats saved to: {cr_stats_path}")

        # Fig CR-1: Top 30 TFs by CRISPR significant enhancer overlap
        top30_cr = cr.head(30)
        fig_cr_top = go.Figure()
        fig_cr_top.add_trace(go.Bar(
            x=top30_cr["crispr_sig_overlap"].tolist(),
            y=top30_cr["tf_name"].tolist(),
            orientation="h",
            name="Significant",
            marker_color="#d62728",
            text=[f"{int(r['crispr_sig_overlap'])}/{int(r['crispr_sig_total'])} ({r['crispr_sig_pct']:.1f}%)"
                  for _, r in top30_cr.iterrows()],
            textposition="outside",
        ))
        fig_cr_top.update_layout(
            title=f"Top 30 TFs Overlapping CRISPR-Validated Enhancers (of {int(cr['crispr_sig_total'].iloc[0])} validated regions)",
            xaxis_title="Number of Validated Enhancers Overlapping Peaks",
            yaxis=dict(autorange="reversed"),
            height=700,
            margin=dict(l=120, r=180),
        )
        crispr_figs.append((fig_cr_top, "Top 30 TFs by CRISPR Enhancer Overlap"))

        # Fig CR-2: Fold enrichment (sig vs non-sig overlap rate)
        cr_enrich = cr.dropna(subset=["fold_enrichment"]).sort_values("fold_enrichment", ascending=False)
        top30_enrich = cr_enrich.head(30)
        fig_cr_enrich = go.Figure(go.Bar(
            x=top30_enrich["fold_enrichment"].tolist(),
            y=top30_enrich["tf_name"].tolist(),
            orientation="h",
            marker_color=["#d62728" if fe > 1 else "#1f77b4" for fe in top30_enrich["fold_enrichment"]],
            text=[f"{fe:.2f}x (sig={int(so)}, ns={int(no)})"
                  for fe, so, no in zip(top30_enrich["fold_enrichment"],
                                        top30_enrich["crispr_sig_overlap"],
                                        top30_enrich["crispr_ns_overlap"])],
            textposition="outside",
        ))
        fig_cr_enrich.add_vline(x=1.0, line_dash="dash", line_color="gray")
        fig_cr_enrich.update_layout(
            title="Top 30 TFs by Fold Enrichment at CRISPR-Validated vs Non-Significant Enhancers",
            xaxis_title="Fold Enrichment (validated / non-significant overlap rate)",
            yaxis=dict(autorange="reversed"),
            height=700,
            margin=dict(l=120, r=220),
        )
        crispr_figs.append((fig_cr_enrich, "Fold Enrichment at Validated Enhancers"))

        # Fig CR-3: Scatter — sig overlap % vs non-sig overlap %
        fig_cr_scatter = go.Figure(go.Scatter(
            x=cr["crispr_ns_pct"].tolist(),
            y=cr["crispr_sig_pct"].tolist(),
            mode="markers",
            marker=dict(size=7, color="#d62728", opacity=0.7, line=dict(width=0.5, color="#8B0000")),
            text=cr["tf_name"].tolist(),
            hovertemplate="%{text}<br>Sig overlap: %{y:.1f}%<br>Non-sig overlap: %{x:.1f}%<extra></extra>",
        ))
        # Add diagonal line (y=x)
        max_val = max(cr["crispr_sig_pct"].max(), cr["crispr_ns_pct"].max()) * 1.1
        fig_cr_scatter.add_trace(go.Scatter(
            x=[0, max_val], y=[0, max_val], mode="lines",
            line=dict(dash="dash", color="gray"), showlegend=False,
        ))
        fig_cr_scatter.update_layout(
            title="TF Peak Overlap: CRISPR-Validated vs Non-Significant Enhancers",
            xaxis_title="Non-significant enhancer overlap (%)",
            yaxis_title="Validated enhancer overlap (%)",
            height=500,
        )
        crispr_figs.append((fig_cr_scatter, "Validated vs Non-Significant Overlap"))

        # Fig CR-4: Summary table for all TFs
        fig_cr_table = go.Figure(go.Table(
            header=dict(
                values=["TF", "Peaks", "Sig Overlap", "Sig %", "Non-Sig Overlap", "Non-Sig %", "Fold Enrichment"],
                fill_color="#8B0000",
                font=dict(color="white", size=13),
                align="center",
            ),
            cells=dict(
                values=[
                    cr["tf_name"].tolist(),
                    [f"{int(x):,}" for x in cr["n_peaks"]],
                    cr["crispr_sig_overlap"].tolist(),
                    [f"{x:.1f}" for x in cr["crispr_sig_pct"]],
                    cr["crispr_ns_overlap"].tolist(),
                    [f"{x:.1f}" for x in cr["crispr_ns_pct"]],
                    [f"{x:.2f}" if pd.notna(x) else "N/A" for x in cr["fold_enrichment"]],
                ],
                align="center",
                font=dict(size=11),
            ),
        ))
        fig_cr_table.update_layout(
            title=f"CRISPR Enhancer Overlap — All {len(cr)} ENCODE4 TFs",
            height=max(400, 25 * len(cr) + 80),
            margin=dict(t=40, b=10),
        )
        crispr_figs.append((fig_cr_table, "Complete CRISPR Overlap Table"))

    # --- Assemble HTML ---
    html_parts = [
        "<!DOCTYPE html>",
        "<html><head>",
        "<title>K562 TF ChIP-seq NarrowPeak — ENCODE Download Report</title>",
        "<script src='https://cdn.plot.ly/plotly-latest.min.js'></script>",
        "<style>",
        "body { font-family: Arial, sans-serif; max-width: 1200px; margin: 0 auto; padding: 20px; background: #fafafa; }",
        "h1 { color: #333; border-bottom: 2px solid #666; padding-bottom: 10px; }",
        "h2 { color: #555; margin-top: 30px; }",
        ".note { background: #fff3cd; padding: 10px 15px; border-radius: 5px; margin: 10px 0; font-size: 14px; }",
        "</style>",
        "</head><body>",
        "<h1>K562 TF ChIP-seq NarrowPeak — ENCODE Download Report</h1>",
        f"<p><b>Total:</b> {len(sel)} TFs selected (best per TF) from {len(all_f)} available files across ENCODE2/3/4.</p>",
        "<div class='note'>",
        "<b>Note:</b> ENCODE2/3 output type = 'optimal IDR thresholded peaks'; ",
        "ENCODE4 output type = 'IDR thresholded peaks' (narrowPeak format). ",
        "Best-per-TF selection prefers ENCODE4, then largest file size.",
        "</div>",
        "<h2>Summary</h2>",
    ]

    for fig, title in [
        (fig_table, None),
        (fig1, "TF Overlap Across Phases"),
        (fig2, "Files per Phase"),
        (fig5, "Top 30 TFs by File Size"),
        (fig6, "TF Families"),
        (fig_ery, "Erythroid-Relevant TFs"),
    ]:
        if title:
            html_parts.append(f"<h2>{title}</h2>")
        html_parts.append(fig.to_html(full_html=False, include_plotlyjs=False))

    # ENCODE4 peak statistics section
    if e4_figs:
        html_parts.append("<h2>ENCODE4 Peak Statistics</h2>")
        for fig, title in e4_figs:
            html_parts.append(f"<h3>{title}</h3>")
            html_parts.append(fig.to_html(full_html=False, include_plotlyjs=False))

    # CRISPR validation section
    if crispr_figs:
        html_parts.append("<h2>CRISPR Enhancer Perturbation Validation</h2>")
        html_parts.append("<div class='note'>")
        html_parts.append("<b>Data source:</b> EP-CRISPR Benchmark ensemble (K562) — ")
        html_parts.append("Gasperini 2019, Fulco 2019, Schraivogel 2020 et al. ")
        html_parts.append("Overlap computed between ENCODE4 TF ChIP-seq peaks and CRISPR-tested enhancer regions.")
        html_parts.append("</div>")
        for fig, title in crispr_figs:
            html_parts.append(f"<h3>{title}</h3>")
            html_parts.append(fig.to_html(full_html=False, include_plotlyjs=False))

    # TF list per phase
    html_parts.append("<h2>Complete TF List by Phase</h2>")
    for phase in ["ENCODE2", "ENCODE3", "ENCODE4"]:
        tfs = sorted(sel[sel["award_rfa"] == phase]["tf_name"].tolist())
        html_parts.append(f"<details><summary><b>{phase}</b> ({len(tfs)} TFs)</summary>")
        html_parts.append(f"<p style='font-size:13px; line-height:1.8'>{', '.join(tfs)}</p>")
        html_parts.append("</details>")

    html_parts.append("</body></html>")

    with open(out_path, "w") as f:
        f.write("\n".join(html_parts))
    print(f"\nReport saved to: {out_path}")


def main():
    parser = argparse.ArgumentParser(description="Generate ENCODE K562 ChIP-seq download report")
    parser.add_argument("--data-dir", default="data/TF_ChIP/K562_narrowPeak",
                        help="Directory with downloaded narrowPeak files")
    parser.add_argument("--out-report", default="results/K562_ChIP_narrowPeak_report.html",
                        help="Output HTML report path")
    args = parser.parse_args()

    sel, all_f = load_metadata(args.data_dir)
    print(f"Loaded metadata: {len(sel)} selected, {len(all_f)} total files")

    # Save per-phase metadata
    print("\nSaving per-phase metadata:")
    save_phase_metadata(sel, args.data_dir)

    # Compute ENCODE4 peak stats
    print("\nComputing ENCODE4 peak statistics...")
    e4_stats = compute_peak_stats(args.data_dir, sel, phase="ENCODE4")
    print(f"  {len(e4_stats)} TFs with peak stats")

    # Build report
    print("\nBuilding report...")
    build_report(sel, all_f, args.out_report, e4_stats=e4_stats)


if __name__ == "__main__":
    main()
