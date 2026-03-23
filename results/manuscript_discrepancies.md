# Manuscript vs README/Data Discrepancy Report

**Date**: 2026-03-01
**Manuscript**: `varTFBridge_jiecong_260301.docx`
**Compared against**: README.md, `filtering_summary.md`, `K562_comvar2grn.csv`, `K562_rarevar2grn.csv`

---

## Summary of Verified Counts from Actual Data Files

### Common Variant Filtering Pipeline

| Stage | Variants | Description |
|-------|----------|-------------|
| Credible set | 60,450 | PIP > 0.1 across 13 erythroid traits |
| **Footprint overlap** | **961** | PIP > 0.1 + in K562 FOODIE footprint |
| + In local credible set | 251 | Footprint variants with PEP_cs assigned |
| FIMO motif hit | 847 | Variant within TF motif |
| TF binding change | 839 | Create/Disrupt/Increase/Decrease |
| **PEP_cs not NaN** | **224** | Variants with FIMO hit + credible set |
| ABC.Score > 0.015 | 209 | Final filtered set |

### Common Variants (K562_comvar2grn.csv)

| Metric | Before ABC Filter | After ABC.Score > 0.015 |
|--------|-------------------|-------------------------|
| Unique rsIDs | 224 | 209 |
| Unique genes | 208 | 195 |
| Unique rsID-TF pairs | 1,220 | 1,154 |
| Unique TFs | 342 | 330 |

### Rare Variants (K562_rarevar2grn.csv)

| Metric | Before ABC Filter | After ABC.Score > 0.015 |
|--------|-------------------|-------------------------|
| Unique rsIDs | 19 | 18 |
| Unique genes | 15 | 14 |

### Combined Counts (Common + Rare, after ABC.Score > 0.015 filter)

| Metric | Common | Rare | Overlap | Combined Total |
|--------|--------|------|---------|----------------|
| Variants | 209 | 18 | 0 | **227** |
| Genes | 195 | 14 | 2 (EGLN2, LINC01625) | **207** |

---

## Previously Reported Discrepancies — Now FIXED in 260301

The following issues from the previous report (based on `varTFBridge_main_260226.pdf`) have been corrected in this manuscript version:

| # | Issue | Old Value | Now Correct |
|---|-------|-----------|-------------|
| 1 | Abstract variant/gene counts | 224 variants, 206 genes | 209 common + 18 rare, 207 genes |
| 2 | VAR2TFBS credible set variants | 206 | 209 |
| 2 | Expressed TF variants | 199 (96.6%) | 189 (90.4%) |
| 2 | SP/KLF binding sites | 157 (23.8%) | 254 (22%) |
| 2 | CTCF percentage | 6% | 3.7% |
| 3 | Rare variant counts (section) | 19 variants, 19 genes | 18 variants, 14 genes |
| 5 | Variant count typo | 2,1107,428 | 21,107,428 |
| 6 | Discussion rare driver variants | 21 | 23 (pre-ABC), 18 (post-ABC) |
| 7 | Variant-gene pairs | 206 pairs, 192 genes | 209 pairs, 195 genes |
| 7 | Intergenic percentage | 23% | 19% (n=40) |
| 7 | Median distance | 466 bp | 475 bp |
| 9 | AlphaGenome TFBS placeholder | X | 28 |
| 10 | Rare AlphaGenome placeholders | X, X | 35 events, 24 TFs |

---

## REMAINING Discrepancies in 260301 — ALL FIXED

All 6 remaining discrepancies have been fixed in the docx file on 2026-03-01.

### Fix 1: Introduction — "206 common variants" → "209 common variants" (para 16)
### Fix 2: Results — "490,064" → "490,640" (para 22)
### Fix 3: Discussion — "490,064" → "490,640" (para 61)
### Fix 4: Results — "n = 119" → "n = 121" promoter variants (para 44)
### Fix 5: Methods — Removed MRV from trait list (14 → 13 traits) (para 76)
### Fix 6: Methods — "ref. XXX" → "ref. 21" (PMID 40770095 = UK Biobank WGS paper) (para 81)

---

### Note: Bonferroni Correction Denominator (L107, L159, Fig 5a) — NOT CHANGED

The manuscript uses 188,484 (total K562 FOODIE footprints) as the Bonferroni denominator. The actual burden test only tested 177,270 footprints (those with rare variants). Using total footprints is a more conservative correction and may be an intentional methodological choice. The filtering_summary.md uses 177,270 as the tested count.

### Note: Methods Trait Abbreviation — NOT CHANGED

Methods uses "HLSR" while README/CLAUDE.md uses "HLDRC" for High Light Scatter Reticulocyte Count. These likely refer to the same trait with different abbreviations. This is a naming convention difference, not a data error.

---

## README Discrepancies — FIXED

The following README discrepancy has been corrected:

| Location | Old Value | New Value |
|----------|-----------|-----------|
| Line 37 (Results Highlights) | "224 common variants and 19 rare variants" | "209 common variants and 18 rare variants... 207 unique target genes" |

The old README used mixed filtering stages (224 = pre-ABC common, 19 = post-FIMO rare). Now matches the manuscript abstract (post-ABC counts for both).

---

## Summary of Remaining Corrections Needed

### Manuscript Corrections

| # | Location | Current | Correct | Type |
|---|----------|---------|---------|------|
| 1 | Introduction (L27) | 206 common variants | **209** | Number error |
| 2 | Results (L39) | 490,064 individuals | **490,640** | Typo |
| 2 | Discussion (L119) | 490,064 | **490,640** | Typo |
| 3 | Results (L85) | n = 119 promoter | **n = 121** | Number error |
| 4 | Multiple locations | 0.05/188,484 = 2.65e-7 | 0.05/**177,270** = **2.82e-7** | Denominator (see note) |
| 5 | Methods (L149) | 14 traits listed | **13** (remove MRV) or update count | Trait count mismatch |
| 6 | Methods (L159) | ref. XXX | Fill in reference | Placeholder |

### Values Now Correct in 260301 Manuscript

| Metric | Value | Status |
|--------|-------|--------|
| Abstract: 209 common + 18 rare, 207 genes | Correct | Fixed |
| VAR2TFBS: 209 variants, 189 (90.4%) expressed | Correct | Fixed |
| TF stats: 1,154 sites, 330 TFs | Correct | Unchanged |
| SP/KLF: 22% (n=254) | Correct | Fixed |
| CTCF: 3.7% (n=43) | Correct | Fixed |
| Variant-gene: 209 pairs, 195 genes | Correct | Fixed |
| Intergenic: 19% (n=40) | Correct | Fixed |
| Median distance: 475 bp | Correct | Fixed |
| AlphaGenome common: 28 TFBS | Correct | Fixed |
| AlphaGenome rare: 35 events, 24 TFs | Correct | Fixed |
| Discussion: 224 common + 23 rare (pre-ABC) | Correct | Fixed |
| Discussion: 209 common + 18 rare trios | Correct | Fixed |
| Rare: 23 significant footprints | Correct | Fixed |
| Rare: 18 driver variants, 14 genes | Correct | Fixed |

---

## Verification Commands

```bash
# Common variants - with ABC.Score > 0.015
awk -F',' 'NR>1 && $21 > 0.015 {print $1}' results/K562_comvar2grn.csv | sort -u | wc -l  # -> 209
awk -F',' 'NR>1 && $21 > 0.015 {print $20}' results/K562_comvar2grn.csv | sort -u | wc -l  # -> 195

# Rare variants - with ABC.Score > 0.015
awk -F',' 'NR>1 && $17 > 0.015 {print $1}' results/K562_rarevar2grn.csv | sort -u | wc -l  # -> 18
awk -F',' 'NR>1 && $17 > 0.015 {print $16}' results/K562_rarevar2grn.csv | sort -u | wc -l  # -> 14

# Combined unique genes
awk -F',' 'NR>1 && $21 > 0.015 {print $20}' results/K562_comvar2grn.csv > /tmp/com_genes.txt
awk -F',' 'NR>1 && $17 > 0.015 {print $16}' results/K562_rarevar2grn.csv > /tmp/rare_genes.txt
cat /tmp/com_genes.txt /tmp/rare_genes.txt | sort -u | wc -l  # -> 207

# Promoter variant count (from ABC-FP-Max)
# -> 121 promoter, 48 genic, 40 intergenic
```
