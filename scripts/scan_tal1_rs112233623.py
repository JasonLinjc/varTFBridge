#!/usr/bin/env python
"""
Scan rs112233623 (chr6:41957259, C>T) for TAL1 standalone binding effects.

Databases:
- HOCOMOCO v14 (H14CORE): TAL1.H14CORE.0.P.B, .1.P.B, .2.P.B
- JASPAR: MA0091.1/2 TAL1::TCF3
- HOCOMOCO v9: TAL1_f1, TAL1_f2 (converted from TRANSFAC counts to PWM)
"""

import os
import tempfile
import numpy as np
import pandas as pd
from pyfaidx import Fasta
from memelite import fimo
from memelite.io import read_meme

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# --- Config ---
CHROM = "chr6"
VAR_POS = 41957259       # 0-based
REF_ALLELE = "C"
ALT_ALLELE = "T"
FP_START = 41957259
FP_END = 41957284
EXT_BP = 30

WIN_START = FP_START - EXT_BP
WIN_END = FP_END + EXT_BP
VAR_IDX = VAR_POS - WIN_START  # 0-based index in window

# --- Extract sequences ---
genome = Fasta("data/reference/hg38.fa")
ref_seq = str(genome[CHROM][WIN_START:WIN_END]).upper()
print(f"Window: {CHROM}:{WIN_START}-{WIN_END} ({len(ref_seq)}bp)")
print(f"Variant at index {VAR_IDX} (0-based)")
print(f"Ref base at variant: {ref_seq[VAR_IDX]} (expected {REF_ALLELE})")
assert ref_seq[VAR_IDX] == REF_ALLELE

alt_seq = ref_seq[:VAR_IDX] + ALT_ALLELE + ref_seq[VAR_IDX+1:]
print(f"Ref: ...{ref_seq[VAR_IDX-5:VAR_IDX]}[{ref_seq[VAR_IDX]}]{ref_seq[VAR_IDX+1:VAR_IDX+6]}...")
print(f"Alt: ...{alt_seq[VAR_IDX-5:VAR_IDX]}[{alt_seq[VAR_IDX]}]{alt_seq[VAR_IDX+1:VAR_IDX+6]}...")
print()

# --- Helper: write temp FASTA ---
def make_fasta(name, seq):
    tmp = tempfile.NamedTemporaryFile(mode='w', suffix='.fa', delete=False)
    tmp.write(f">{name}\n{seq}\n")
    tmp.close()
    return tmp.name

# --- Helper: run fimo and collect hits overlapping variant ---
def scan_motifs(motif_dict, ref_seq, alt_seq, thresholds=[0.001, 0.01]):
    """Run FIMO with each threshold, return list of result dicts."""
    results = []
    for thresh in thresholds:
        thresh_label = f"p<{thresh}"

        ref_fasta = make_fasta("ref", ref_seq)
        alt_fasta = make_fasta("alt", alt_seq)

        ref_hits_list = fimo(motif_dict, ref_fasta, threshold=thresh)
        alt_hits_list = fimo(motif_dict, alt_fasta, threshold=thresh)

        os.unlink(ref_fasta)
        os.unlink(alt_fasta)

        motif_names = list(motif_dict.keys())
        for i, mn in enumerate(motif_names):
            ref_df = ref_hits_list[i] if i < len(ref_hits_list) else pd.DataFrame()
            alt_df = alt_hits_list[i] if i < len(alt_hits_list) else pd.DataFrame()

            # Filter to hits overlapping variant position
            if not ref_df.empty:
                ref_at_var = ref_df[(ref_df['start'] <= VAR_IDX) & (VAR_IDX < ref_df['end'])]
            else:
                ref_at_var = pd.DataFrame()

            if not alt_df.empty:
                alt_at_var = alt_df[(alt_df['start'] <= VAR_IDX) & (VAR_IDX < alt_df['end'])]
            else:
                alt_at_var = pd.DataFrame()

            ref_best_p = ref_at_var['p-value'].min() if not ref_at_var.empty else None
            alt_best_p = alt_at_var['p-value'].min() if not alt_at_var.empty else None

            # Classify
            if ref_best_p is None and alt_best_p is None:
                change = "No hit"
            elif ref_best_p is None:
                change = "Create"
            elif alt_best_p is None:
                change = "Disrupt"
            elif ref_best_p > alt_best_p:
                change = "Increase"
            elif ref_best_p < alt_best_p:
                change = "Decrease"
            else:
                change = "Unchange"

            results.append({
                'motif': mn,
                'threshold': thresh_label,
                'ref_total': len(ref_df),
                'alt_total': len(alt_df),
                'ref_at_var': ref_at_var,
                'alt_at_var': alt_at_var,
                'ref_best_p': ref_best_p,
                'alt_best_p': alt_best_p,
                'change': change,
            })

    return results

def print_detailed(results, title):
    print(f"\n{'='*80}")
    print(f"  {title}")
    print(f"{'='*80}")
    for r in results:
        print(f"\n  Motif: {r['motif']}  (threshold: {r['threshold']})")
        print(f"  Total hits in window: ref={r['ref_total']}, alt={r['alt_total']}")
        if not r['ref_at_var'].empty:
            print(f"  Ref hits at variant:")
            for _, h in r['ref_at_var'].iterrows():
                print(f"    pos={h['start']}-{h['end']}({h['strand']}) p={h['p-value']:.2e} score={h['score']:.2f}")
        else:
            print(f"  Ref hits at variant: None")
        if not r['alt_at_var'].empty:
            print(f"  Alt hits at variant:")
            for _, h in r['alt_at_var'].iterrows():
                print(f"    pos={h['start']}-{h['end']}({h['strand']}) p={h['p-value']:.2e} score={h['score']:.2f}")
        else:
            print(f"  Alt hits at variant: None")
        print(f"  Best p: ref={r['ref_best_p']}, alt={r['alt_best_p']} -> {r['change']}")

# ==========================================================================
# 1. HOCOMOCO v14 (H14CORE) - TAL1 standalone
# ==========================================================================
print("="*80)
print("Scanning HOCOMOCO v14 (H14CORE) TAL1 standalone motifs...")
h14_motifs_all = read_meme("data/JASPAR_MEME/H14CORE_meme_format.meme")
h14_tal1 = {k: v for k, v in h14_motifs_all.items() if 'TAL1' in k}
print(f"Found motifs: {list(h14_tal1.keys())}")
h14_results = scan_motifs(h14_tal1, ref_seq, alt_seq)
print_detailed(h14_results, "HOCOMOCO v14 (H14CORE) - TAL1 standalone")

# ==========================================================================
# 2. JASPAR TAL1::TCF3 (MA0091.2 from non-redundant, MA0091.1 from redundant)
# ==========================================================================
print("\n" + "="*80)
print("Scanning JASPAR TAL1::TCF3 motifs...")

jaspar_nr = read_meme("data/JASPAR_MEME/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt")
jaspar_tcf3_nr = {k: v for k, v in jaspar_nr.items() if 'TAL1' in k}
print(f"JASPAR non-redundant TAL1 motifs: {list(jaspar_tcf3_nr.keys())}")

jaspar_rd = read_meme("data/JASPAR_MEME/JASPAR2026_CORE_redundant_pfms_meme.txt")
jaspar_tcf3_rd = {k: v for k, v in jaspar_rd.items() if 'TAL1' in k}
print(f"JASPAR redundant TAL1 motifs: {list(jaspar_tcf3_rd.keys())}")

jaspar_all_tal1 = {**jaspar_tcf3_nr, **jaspar_tcf3_rd}
jaspar_results = scan_motifs(jaspar_all_tal1, ref_seq, alt_seq)
print_detailed(jaspar_results, "JASPAR 2026 - TAL1::TCF3")

# ==========================================================================
# 3. HOCOMOCO v9 - TAL1 standalone (converted from TRANSFAC counts)
# ==========================================================================
print("\n" + "="*80)
print("Scanning HOCOMOCO v9 TAL1 standalone motifs...")

# TAL1_f1: 12 positions, counts (A C G T)
tal1_f1_counts = np.array([
    [6, 10, 21, 4], [30, 5, 3, 3], [27, 8, 6, 0], [0, 41, 0, 0],
    [41, 0, 0, 0], [0, 0, 41, 0], [40, 0, 1, 0], [0, 0, 0, 41],
    [0, 0, 41, 0], [0, 0, 31, 10], [0, 2, 0, 39], [5, 24, 5, 7],
], dtype=float)

# TAL1_f2: 19 positions
tal1_f2_counts = np.array([
    [27, 2, 2, 1], [22, 8, 2, 0], [0, 32, 0, 0], [32, 0, 0, 0],
    [0, 1, 26, 5], [24, 6, 2, 0], [0, 0, 0, 32], [0, 0, 32, 0],
    [1, 0, 16, 15], [0, 2, 0, 30], [5, 15, 5, 7], [8, 3, 14, 7],
    [10, 13, 5, 4], [6, 11, 8, 7], [6, 14, 5, 7], [15, 4, 11, 2],
    [15, 7, 5, 5], [6, 18, 7, 1], [14, 15, 1, 2],
], dtype=float)

def counts_to_pwm(counts, pseudocount=0.01):
    """Convert count matrix (N x 4) to PWM (4 x N) for memelite."""
    probs = (counts + pseudocount) / (counts + pseudocount).sum(axis=1, keepdims=True)
    return probs.T  # memelite expects (4, width)

v9_motifs = {
    "TAL1_f1_HOCOMOCOv9": counts_to_pwm(tal1_f1_counts),
    "TAL1_f2_HOCOMOCOv9": counts_to_pwm(tal1_f2_counts),
}
print(f"Converted motifs: {list(v9_motifs.keys())}")
print(f"  TAL1_f1 shape: {v9_motifs['TAL1_f1_HOCOMOCOv9'].shape}")
print(f"  TAL1_f2 shape: {v9_motifs['TAL1_f2_HOCOMOCOv9'].shape}")

v9_results = scan_motifs(v9_motifs, ref_seq, alt_seq)
print_detailed(v9_results, "HOCOMOCO v9 - TAL1 standalone")

# ==========================================================================
# SUMMARY TABLE
# ==========================================================================
print(f"\n\n{'='*90}")
print(f"  SUMMARY: TAL1 motif scan at rs112233623 (chr6:41957259, C>T)")
print(f"{'='*90}")
print(f"{'Motif':<35} {'Source':<15} {'Thresh':<8} {'Ref_p':<12} {'Alt_p':<12} {'Change':<10}")
print("-" * 92)

all_scans = [
    (h14_results, "H14CORE"),
    (jaspar_results, "JASPAR2026"),
    (v9_results, "HOCOMOCOv9"),
]

for results, source in all_scans:
    for r in results:
        rp = f"{r['ref_best_p']:.2e}" if r['ref_best_p'] is not None else "None"
        ap = f"{r['alt_best_p']:.2e}" if r['alt_best_p'] is not None else "None"
        print(f"{r['motif']:<35} {source:<15} {r['threshold']:<8} {rp:<12} {ap:<12} {r['change']:<10}")

print("\nDone.")
