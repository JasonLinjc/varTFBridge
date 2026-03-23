# varTFBridge - Project Guide

## Project Overview

varTFBridge is an integrative framework combining TF footprinting data with genome-wide association analyses to identify causal noncoding variants and elucidate their regulatory mechanisms.

## Environment

- **Python**: Use conda environment `foodie_env` at `/Users/jieconglin/miniconda3/envs/foodie_env/bin/python`
- **Key dependencies**: pandas, pyfaidx, kipoiseq, memelite, numpy, tqdm, bedtools (CLI)
- **memelite imports**: `from memelite import fimo` and `from memelite.io import read_meme`

## Pipeline Overview

### Pipeline Runner Scripts

Run the full pipeline end-to-end:

```bash
bash scripts/run_comvar_pipeline.sh          # common variant pipeline (9 steps)
bash scripts/run_rarevar_pipeline.sh         # rare variant pipeline (4 steps)
```

Options: `--from N` (resume from step N), `--only N` (run single step), `--skip-alphag` (skip AlphaGenome).
AlphaGenome scoring auto-skips if `ALPHAGENOME_API_KEY` is not set.

### Common Variant Pipeline (9 steps)

1. `scripts/comvar_liftover_snpRes.py` — Liftover GWFM snpRes from hg19 to hg38
2. `scripts/comvar_filter_credible_set.py` — Filter by PIP threshold, annotate with LCS PEP_cs/CS_id
3. `scripts/comvar_overlap_foodie_footprints.py` — Intersect variants with FOODIE footprint BEDs (bedtools)
4. `scripts/comvar_var2tfbs.py` — FIMO motif scanning (JASPAR 2024, 879 PWMs), ref/alt comparison, TF change classification
5. `scripts/link_var2gene.py --prefix comvar` — Link variants to target genes via ABC-FP-Max
6. `scripts/alphag_score_variants.py --prefix comvar` — AlphaGenome variant effect scoring (optional)
7. `scripts/merge_comvar_linkage_table.py` — Merge into variant→TF→gene→trait linkage table (PEP_cs filter + ABC.Score > 0.015)
8. `scripts/annotate_comvar_alphag_tf_chip.py` — Annotate PIP>0.7 variants with AlphaGenome TF ChIP scores
9. `scripts/extract_var2tfbs_extra.py` — Extract TFBS changes for TFs not in AlphaGenome

### Rare Variant Pipeline (4 steps)

1. `scripts/rarevar_var2tfbs.py` — Identify driver rare variants from burden-test LOO and predict TF binding effects (JASPAR 2024, 879 PWMs)
2. `scripts/link_var2gene.py --prefix rarevar` — Link variants to target genes via ABC-FP-Max
3. `scripts/alphag_score_variants.py --prefix rarevar` — AlphaGenome variant effect scoring (optional)
4. `scripts/merge_rarevar_linkage_table.py` — Merge into variant→TF→gene→trait linkage table (ABC.Score > 0.015 filter)

### Motif Database

- **JASPAR 2024** (vertebrate non-redundant): 879 PWMs — this is the manuscript's motif database (paper refers to it as "JASPAR 2025" but the actual release is JASPAR 2024)
- **JASPAR 2026** (vertebrate non-redundant): 1,019 PWMs — NOT used in the manuscript
- MEME file: `data/JASPAR_MEME/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt`
- Pipeline runner scripts (`run_comvar_pipeline.sh`, `run_rarevar_pipeline.sh`) set `JASPAR_MEME` to the JASPAR 2024 file

### Filtering Chain (K562 Common Variants)

| Step | Variants | Genes | Filter |
|------|----------|-------|--------|
| GWFM SNPs (hg38) | 13,065,104 | — | All SNPs across 15 traits |
| Credible set | 60,450 | — | PIP > 0.1 (13 erythroid traits) |
| Footprint overlap | 1,087 | — | Inside K562 FOODIE footprint |
| VAR2TFBS (FIMO hit) | 847 | — | Variant falls within a TF motif |
| VAR2TFBS (TF changed) | 839 | — | Create / Disrupt / Increase / Decrease |
| Var-to-Gene | 839 | 757 | ABC-FP-Max gene assignment |
| comvar2grn | 224 | 208 | Credible set filter (PEP_cs not NaN) |
| **comvar2grn (final)** | **209** | **195** | **+ ABC.Score > 0.015** |

### Filtering Chain (K562 Rare Variants)

| Step | Count | Genes | Filter |
|------|-------|-------|--------|
| Significant footprints | 24 | — | Burden test Bonferroni |
| MAC > 30 footprints | 23 | — | LOO variant MAC > 30 |
| Driver variants (LOO) | 23 | — | Best leave-one-out variant |
| VAR2TFBS (FIMO hit) | 19 | — | Variant within TF motif |
| Var-to-Gene | 19 | 15 | ABC-FP-Max gene assignment |
| **rarevar2grn (final)** | **18** | **14** | **ABC.Score > 0.015** |

### AlphaGenome Notes

- Supports both common variant IDs (`CHROM:POS_REF_ALT`) and rare variant IDs (`DRAGEN:chrCHROM:POS:REF:ALT`)
- Checkpoint/resume for large batches; saves intermediate TSVs every `--batch-size` variants
- Output: `results/alphag_scores/{cell}_{prefix}_alphag_scores.tsv` (~58K rows per variant with all scorers)
- AlphaGenome API key: set via `$ALPHAGENOME_API_KEY` env variable
- Cell ontology: K562=`EFO:0002067`, GM12878=`EFO:0002784`

### Key Data Paths

| Path | Description |
|------|-------------|
| `data/GWFM_erythroids/snpRes/` | Raw GWFM snpRes files (hg19) |
| `data/GWFM_erythroids/snpRes_hg38/` | Lifted-over snpRes (hg38) |
| `data/GWFM_erythroids/lcs/` | Local credible set files |
| `data/GWFM_erythroids/credible_set_snpRes/` | PIP-filtered credible set CSVs |
| `data/FOODIE_footprints/` | FOODIE footprint BED files (K562, GM12878) |
| `data/reference/hg38.fa` | Reference genome |
| `data/JASPAR_MEME/` | JASPAR motif files (use JASPAR2024 for pipeline) |
| `data/results/` | Reference results from notebook analysis |
| `results/comvar_footprint_overlap/` | Step 1 output (variant-footprint overlaps) |
| `results/comvar_var2tfbs_results/` | Step 2 output (TF binding effect predictions) |
| `results/rarevar_var2tfbs_results/` | Rare variant VAR2TFBS output |
| `results/var2gene_results/` | Variant-to-gene linking output (comvar + rarevar) |
| `results/alphag_scores/` | AlphaGenome variant effect prediction scores |
| `data/ABC_FP_results/` | ABC-FP model predictions |

### File Formats

- **snpRes**: Tab-delimited. Key columns: Index, Name, Chrom, Position, A1, A2, A1Frq, A1Effect, SE, PEP, PIP, GelmanRubin_R. hg38 columns: Chromosome_hg38, Start_hg38, End_hg38
- **credible_set CSV**: Comma-delimited. Same as snpRes + PEP_cs, CS_id columns
- **FOODIE BED**: 6 columns (chrom, start, end, name, ., .). Name format: `chr6:41957259-41957284`
- **Column aliases** (snpRes -> standard): Name->SNP, Chromosome_hg38->Chromosome, Start_hg38->Start, End_hg38->End, A1Frq->freq

### Traits (15)

13 erythroid: HC, HP, HLDRC, HLSRP, IRF, RC, RP, MCH, MCHC, MCV, MSCV, RBC, RBCDW
2 others: LP, Lymphocyte

## ChIP-seq TF Analysis (gitignored, exploratory)

Separate from the main pipeline. Scripts and results are in `.gitignore`.

### Scripts

| Script | Description |
|--------|-------------|
| `scripts/download_encode_k562_chip.py` | Download K562 TF ChIP-seq narrowPeak BED files from ENCODE (all phases), best per TF |
| `scripts/encode_chip_report.py` | Generate per-phase metadata TSVs and interactive Plotly HTML5 report |
| `scripts/chip_peak_motif_scan.py` | Scan K562 ChIP-seq peaks for cognate JASPAR motifs using FIMO |
| `scripts/chip_peak_tfbs_cooccurrence.py` | Test statistical co-occurrence of monomer TFBSs across merged loci |

### Key Data

- **Clustered peaks**: `data/TF_ChIP/encRegTfbsClusteredWithCells.K562.hg38.bed` (ENCODE K562 ChIP-seq peaks, 4.36M peaks, 249 TFs)
- **Individual narrowPeak files**: `data/TF_ChIP/K562_narrowPeak/` — 526 TFs (best experiment per TF), organized by phase:
  - `ENCODE2/` — 75 TFs, 18 MB (released 2011–2012)
  - `ENCODE3/` — 227 TFs, 73 MB (released 2014–2018)
  - `ENCODE4/` — 224 TFs, 30 MB (released 2020–2023)
  - Note: ENCODE2/3 uses `output_type="optimal IDR thresholded peaks"`, ENCODE4 uses `"IDR thresholded peaks"` (narrowPeak format)
  - Best-per-TF selection: prefer ENCODE4, then largest file_size
  - Metadata: `K562_ChIP_narrowPeak_metadata.tsv` (selected), `K562_ChIP_narrowPeak_all_files.tsv` (all 2,745 files)
  - Per-phase metadata in each subfolder: `K562_ChIP_{ENCODE2,ENCODE3,ENCODE4}_metadata.tsv`
  - Download script: `scripts/download_encode_k562_chip.py`
  - Report: `results/K562_ChIP_narrowPeak_report.html`
- **JASPAR**: `data/JASPAR_MEME/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt` (1,019 motifs, used for ChIP co-occurrence analysis only)
- **Motif hits**: `data/TF_ChIP/K562_ChIP_JASPAR_motif_hits.bed.gz` (1.82M hits, 125 TFs after min_hits=50 filter: 93 monomers + 32 dimers)

### Co-occurrence Analysis Design

- **Primary analysis**: monomer TFs only (93 TFs, 4,278 pairs) to avoid dimer-component confounding
- **Dimer validation**: dimer motif hits used as orthogonal validation (not tested in primary analysis)
- **Dual-background**: full loci (323K) vs filtered loci (≥2 monomer TFs, 111K) — filtered is primary
- **Significance**: FDR < 0.05 AND |log2(OR)| ≥ 1 (OR ≥ 2 or ≤ 0.5)
- **Dimer_Motif column**: annotates monomer pairs with matching JASPAR dimer motif names
- **Results**: 1,915 co-occurring, 65 anti-co-occurring, 6 dimers validated

### Reports (interactive Plotly HTML5)

- `results/chip_peak_motif_scan_report.html` — motif scan summary
- `results/chip_peak_tfbs_cooccurrence_report.html` — co-occurrence analysis with 6 interactive plots

### CLI

```bash
# Motif scan
python scripts/chip_peak_motif_scan.py \
    --chip-bed data/TF_ChIP/encRegTfbsClusteredWithCells.K562.hg38.bed \
    --ref-genome data/reference/hg38.fa \
    --jaspar-meme data/JASPAR_MEME/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt \
    --out-dir data/TF_ChIP

# Co-occurrence
python scripts/chip_peak_tfbs_cooccurrence.py \
    --motif-hits data/TF_ChIP/K562_ChIP_JASPAR_motif_hits.bed.gz \
    --tf-expr data/gene_expr/TF_K562_GM12878_expression.csv \
    --out-dir results
```

## Novel Regulatory Mechanism Discovery Report

Interactive HTML report evaluating all tiered variants against multiple evidence layers.

### Script & Output

- **Script**: `scripts/evaluate_gold_tier_biology.py`
- **Main report**: `results/comvar_gtex_footprint_annot/K562_novel_discovery_report.html` (all 192 tiered variants)
- **Gold-tier report**: `results/comvar_gtex_footprint_annot/K562_gold_tier_biology_report.html` (35 Gold only)
- **CSV output**: `results/comvar_gtex_footprint_annot/K562_all_tiers_biology_assessment.csv`

### Input Data Sources

| Input | Path | Description |
|-------|------|-------------|
| Tiered variants | `results/comvar_gtex_footprint_annot/K562_comvar_reliable_links.csv` | Gold+Silver tiered variants with GTEx/OT annotations |
| Linkage table | `results/K562_comvar2grn.csv` | Variant→TF→Gene linkage (AlphaGenome H3K27ac/ATAC scores) |
| ABC-FP-Max | `results/var2gene_results/K562_comvar_ABC-FP-Max.csv` | Distance, variant class (promoter/genic/intergenic) |
| AlphaGenome TF ChIP | `results/K562_comvar_pip70_alphag_tf_chip.csv` | TF-specific ChIP quantiles for PIP>0.7 variants |
| Clustered ChIP | `data/TF_ChIP/encRegTfbsClusteredWithCells.K562.hg38.bed` | 249 TFs, aggregated ENCODE2/3/4 |
| ENCODE4 narrowPeak | `data/TF_ChIP/K562_narrowPeak/ENCODE4/` | 224 TFs, strict IDR peaks |
| CRISPR benchmark | `data/CRISPR/EPCrisprBenchmark_ensemble_data_GRCh38.tsv.gz` | 10,412 K562 enhancer-gene pairs |
| MSigDB pathways | `data/GSEA_MSigDB/c5.go.*.gmt`, `c2.all.*.gmt` | Erythroid pathway gene sets |
| Gene TSS | `data/gene_expr/Ensembl_v65.Gencode_v10.ENSG.gene_info.txt` | Gene coordinates |

### Discovery Score (0–14.5)

| Component | Range | Logic |
|-----------|-------|-------|
| PIP | 0–3 | Scaled: ≤0.5→1, ≤0.9→2, >0.9→3 |
| TF change type | 0–2 | Disrupt/Create→2, Increase/Decrease→1 |
| Multi-trait pleiotropy | 0–2 | `min(n_traits/10, 1) × 2` |
| ABC score | 0–1 | `min(ABC_max, 1)` |
| AlphaGenome | 0–0.5 | max(|H3K27ac|, |ATAC|) > 0.5 |
| External concordance | 0–0.5 | GTEx or OT gene concordant |
| ChIP overlap evidence | 0–1 | Functional TF ChIP-confirmed (+0.5), ≥10 TFs at variant (+0.5) |
| eQTL evidence | 0–3 | GTEx concordant (+0.5), ≥3 tissues (+0.5), Whole Blood (+0.5), OT L2G scaled (0–0.5), OT concordant (+0.5) |
| CRISPR evidence | 0–1.5 | Gene-concordant significant (+1.5), tested only (+0.25) |

No novelty bonus — Known/Partially Known/Novel are classification labels only, not scored.

### Evidence Layers in Report

1. **Pathway membership** — MSigDB GO + C2 erythroid gene sets
2. **ChIP-seq at variant** — Merged table: each TF shows `C=clustered_score, E4=ENCODE4_signal` (dash if absent from that source)
3. **ChIP-confirmed TFBS** — Cross-references functional TFs (from var2tfbs) against ChIP peaks at exact variant position; shows "No overlap" / "No ChIP data" when applicable
4. **AlphaGenome** — Three separate columns: H3K27ac quantile, ATAC quantile, TF-specific ChIP (only for variant-altered TFs, format: `TF(change,Q=value)`)
5. **V2G evidence** — ABC-Max score, GTEx eQTL genes (color-coded concordance, WB tag), OT L2G gene + score
6. **CRISPR** — Overlap with EP-CRISPR Benchmark enhancer regions, gene concordance, effect size + p-value
7. **Literature KB** — Curated erythroid TF→Gene relationships, PubMed rsID-level papers
8. **Novelty classification** — Known (TF→Gene in literature), Partially Known (gene in erythroid pathway), Novel (neither)

### ChIP-seq Data Notes

- **Clustered vs ENCODE4**: Only 40/249+224 TFs shared between datasets. Clustered aggregates all ENCODE phases (broader peaks), ENCODE4 has strict IDR narrowPeaks
- **Key TFs missing from ENCODE4**: GATA1, TAL1, CTCF, EP300, NRF1, POLR2A (ENCODE2/3 only)
- **Key TFs ENCODE4-only**: RAD21, CREB1, CXXC5
- **Clustered metadata**: `data/TF_ChIP/encRegTfbsClusteredInputs.txt.gz` (experiment→TF mapping), `data/TF_ChIP/encRegTfbsClusteredSources.txt.gz` (source index)
- **Peak overlap (same TF)**: Median 50% of ENCODE4 peaks confirmed by clustered, but only 12% of clustered confirmed by ENCODE4 (clustered peaks are broader)

### Report HTML Structure

- **SVG logo**: Inline varTFBridge icon (Variant→TF→Gene)
- **Summary cards**: Gold/Silver/Known/Partially Known/Novel counts
- **PIP vs Discovery Score scatter plot** (Plotly interactive)
- **Biological hypothesis sections**: Detailed case studies (rs57565032/EP400, rs41307187/OSER1, rs112233623/CCND3)
- **Top-30 candidate cards**: Ranked by discovery score, all novelty classes
- **Full assessment table**: All 192 variants with sortable columns
- **TF family distribution bar chart** (Novel variants)
- **Literature references table**

### CLI

```bash
python scripts/evaluate_gold_tier_biology.py
```

No arguments — all paths are hardcoded constants at top of script.

## Manuscript

### Files

All submission files are consolidated in `manuscript/submission/` (single source of truth):

- **Main manuscript**: `manuscript/submission/varTFBridge_manuscript_260323.docx`
- **Cover letter**: `manuscript/submission/cover_letter_jc.docx` (Nature, addressed to Michelle)
- **Supplementary figures**: `manuscript/submission/Supplementary/Supplementary_Figures.docx` (Figs 1–5)
- **Supplementary notes**: `manuscript/submission/Supplementary/Supplementary_Notes.docx` (Notes 1–2)
- **Supplementary data**: `manuscript/submission/Supplementary/Supplementary_Data_{1-6}` (Data 1–5 xlsx, Data 6 csv)
- **Supplementary tables**: `manuscript/submission/Supplementary/Supplementary_Table_{1,2}.xlsx`
- **Supplementary Fig 3**: `manuscript/submission/Supplementary/Supplementary_Fig_3.pdf`
- **Original manuscript** (archived): `manuscript/archived/` (pre-revision versions, Paperpile citation source)

### Terminology

- Use "variant–TF binding–gene" consistently (en-dashes, not hyphens; includes "binding")
- Trait linkage term: "variant–TF binding–gene–trait"
- Never use "variant-TFBS-gene", "variant-to-TF-to-gene", or "variant–TF–gene"

### Key Numbers (verified against data)

| Metric | Value | Source |
|--------|-------|--------|
| FOODIE excess overlap (mean) | 8.3× (SD 2.2) | `LDSC_20260202/results/K562_excess_overlap_res.csv`, seaborn barplot uses mean |
| DNase excess overlap (mean) | 7.9× (SD 2.1) | Same file |
| ATAC FP excess overlap (mean) | 6.8× (SD 1.7) | Same file |
| FOODIE raw Prop_SNPs | 0.11% | `K562.foodie_old.raw.all` in `LDSC_blood_trait_results_rmMHC_20260204_results.csv` |
| FOODIE raw Prop_genome (bp-based) | 0.12% | `K562.merged.hg38.bed` total bp / hg38 genome size |
| MCHC FOODIE raw enrichment | 102.9× | Same LDSC file, annotation `K562.foodie_old.raw.all` |
| MCHC FOODIE raw Prop_h2 | 11.18% | Same file |
| FOODIE 50bp ext Prop_SNPs | 0.57% | `K562.Foodie.fps.50bpExtend` in `LDSC_blood_trait_results_rmMHC_20260202_old_results.csv` |
| FOODIE 50bp ext Prop_genome (bp-based) | 0.52% | `bedtools slop -b 50 \| bedtools merge` on `K562.merged.hg38.bed` / hg38 |
| MCHC FOODIE enrichment (50bp ext) | 70.7× | Same LDSC file, annotation `K562.Foodie.fps.50bpExtend` |
| MCHC FOODIE Prop_h2 (50bp ext) | 40.27% | Same file |
| MCHC DNase enrichment (50bp ext) | 30.7× | Same file |
| MCHC ATAC enrichment (50bp ext) | 23.0× | Same file |
| Erythroid median enrichment | 40.1× | 50bp extended FOODIE |
| Myeloid median enrichment | 20.6× (not 28) | 50bp extended FOODIE |
| Lymphoid median enrichment | 12.1× | 50bp extended FOODIE |
| High-confidence variants | 113 (104 common, 9 rare) | `Supplementary_Data_5.xlsx` High_Confidence column |
| Total variant–TF binding–gene–trait linkages | 2,173 (1,879 common + 294 rare) | `K562_comvar2grn.csv` + `K562_rarevar2grn.csv` filtered to HC variants |
| Unique TFs (high-confidence) | 64 (Top_TF per variant) | Same |
| Unique genes (high-confidence) | 108 | Same |
| ABC-FP regulatory elements | 70,670 (median 534 bp) | From 50bp extension + merge of FOODIE footprints |

### LDSC Data Files

- **50bp extended results** (used for manuscript main text): `LDSC_20260202/ldsc_results/LDSC_blood_trait_results_rmMHC_20260202_old_results.csv`
  - Annotations: `K562.Foodie.fps.50bpExtend`, `K562.DNase.encode.fps.50bpExtend`, `K562.ATAC.fps.50bpExtend`
- **Raw footprint results**: `LDSC_20260202/ldsc_results/LDSC_blood_trait_results_rmMHC_20260204_results.csv`
  - Annotation: `K562.foodie_old.raw.all`
- **Excess overlap**: `LDSC_20260202/results/K562_excess_overlap_res.csv` (200 block-jackknife, report mean ± SD)
- **Supplementary Data 6**: S-LDSC enrichment table, saved as `results/Supplementary_Table_LDSC_enrichment.csv`

### Editing Notes

- All revised text colored green (`RGBColor(0, 128, 0)`), Arial font, 11pt
- Paperpile citations: 5-element XML field codes (begin/instrText/separate/visible/end). Use `copy.deepcopy()` to preserve when editing paragraphs
- Paragraphs [16], [17] (Introduction) had Paperpile citations restored from original docx
- Paragraph [19] (Introduction) has no citations (original [16] had none)
- Abstract split into two paragraphs: [10] (background) and [11] (results)
- Three empty paragraphs to delete manually in Word: [18] (old), [26] (old), [102] (old) — from paragraph merges
- Excess overlap values are means (matching seaborn barplot), error bars are SDs (not SEs)
- ATAC peaks were NOT extended by 50bp in S-LDSC (only footprints were extended)

### Supplementary Items Referenced in Manuscript

| Reference | Location |
|-----------|----------|
| Supplementary Fig. 1 | [31] — CRISPR enrichment |
| Supplementary Fig. 2 | [51] — rare variants |
| Supplementary Fig. 3 | [36], [38] — raw vs extended LDSC |
| Supplementary Fig. 4 | [58] — filtering workflow |
| Supplementary Fig. 5 | [65] — CCND3 mechanism |
| Supplementary Table 1 | [47] |
| Supplementary Table 2 | [48] |
| Supplementary Data 1 | [48] |
| Supplementary Data 2 | [64] |
| Supplementary Data 3 | [52] |
| Supplementary Data 4 | [58] |
| Supplementary Data 5 | [60], [61] |
| Supplementary Data 6 | [39] — S-LDSC enrichment |
| Supplementary Note 1 | [58] |
| Supplementary Note 2 | [64] |

## Bugs Found and Fixed

### Bug 1: overlap_foodie_footprints.py — Single-file variant BED (CRITICAL)

**Problem**: `make_variant_bed()` only read `snp_files[0]` (first trait alphabetically = HC). With credible set files, each trait has different variants filtered by PIP. Variants only in other traits (e.g., rs112233623 in RBC but not HC) were silently dropped.

**Fix**: Changed to read ALL trait files and take the union of unique variants.

**Impact**: K562 overlapping variants went from 242 to 1,087.

### Bug 2: overlap_foodie_footprints.py — base_info only from first trait (CRITICAL)

**Problem**: `base_info` (Chromosome, Start, End, A1, A2, freq) was only initialized from the first trait. Variants that only appeared in later traits never had coordinate info, so they were silently dropped from output even after Bug 1 fix.

**Fix**: Accumulate base_info across all traits by appending new variants from each trait file.

### Bug 3: comvar_var2tfbs.py — Off-by-one in pos_var (MODERATE)

**Problem**: Line 165 used `row['End']` (0-based exclusive end = position + 1) instead of `var_pos` (= `row['Start']`, actual 0-based position) in the FASTA sequence name. This made `pos_var` 1bp too high for all SNVs.

**Effect**: The `var_in_motif` filter (`pos_var >= start_motif and pos_var < end_motif`) incorrectly excluded motif hits where the variant was at the last base of the motif, and incorrectly included hits where the variant was 1bp before the motif start.

**Fix**: Changed to `f"{row['SNP']}|{row['Chromosome']}:{var_pos}:{ref_var}:{alt_var}"`.

**Verification**: All 17 TF_change disagreements with reference were caused by this bug. In every case, our corrected output is right and the reference (generated with old code) is wrong.

### Bug 4: comvar_var2tfbs.py & rarevar_var2tfbs.py — Indel pad offset in run_fimo() (MODERATE)

**Problem**: `extract_sequences()` extends the sequence window by `pad = len(ref_var)` for indels (ref allele > 1bp), making `window_start = fp_start - ext_bp - pad`. But `run_fimo()` maps FIMO coordinates back to genomic using only `ext_bp`: `start_motif = start - ext_bp + start_fp`, ignoring the pad. This shifts all motif genomic coordinates right by `pad` bases for indel variants.

**Effect**: Motifs at the edge of the variant position are incorrectly included/excluded by the `var_in_motif` filter. Example: variant `19:19432290_AG_A` (pad=2) — ZBTB24 motif (start=32) maps to genomic 19321481 instead of correct 19321479, so `pos_var=19321480 >= 19321481` fails and ZBTB24 Disrupt is missed. Conversely, CTCF (end=33) maps to 19321482 instead of 19321480, so it's incorrectly included.

**Fix**: Derive `pad` from the ref allele already in the sequence name and adjust: `start_motif = start - ext_bp - pad + start_fp`. Applied to both `comvar_var2tfbs.py` and `rarevar_var2tfbs.py`.

**Impact**: Affects 49 indel variants (368 entries) in the comvar var2tfbs output.

## Validation Results

### Common Variant VAR2TFBS

Comparing `K562_var2tfbs.csv` with reference `K562_crediblevars_tfbs_effected_full.csv`:

- **Shared rsIDs: 221/221 (100%)** — all reference variants recovered
- **TF_change agreement: 1,148/1,165 (98.5%)** on shared rsID-TF pairs
- **17 disagreements**: All caused by Bug 3 (off-by-one); our script is correct in all 17 cases
- Our output is larger (839 rsIDs with JASPAR 2024 vs 221) because it's trait-agnostic and includes all TF change categories including Unchange

### Common Variant-to-Gene (ABC-FP-Max)

Comparing `K562_comvar_ABC-FP-Max.csv` with reference `K562_crediblevars_target_gene_full_for_go_enrichment.csv`:

- **Shared rsIDs: 205/206 (99.5%)** — 1 missing (`19:19432290_AG_A`, all TF hits are Unchange)
- **Gene assignment: 100% match** on all shared rsIDs
- **Gene list: 191/192 (99.5%)** shared genes; only SUGP1 missing
- After filtering (PEP_cs notna + TF_change != Unchange): 224 variants / 208 genes; with ABC.Score > 0.015: **209 variants / 195 genes** (manuscript-exact)

### Rare Variant-to-Gene (ABC-FP-Max)

Comparing `K562_rarevar_ABC-FP-Max.csv` with reference `K562_rarevar_TFBS_gene.csv`:

- **Shared rsIDs: 18/19** — reference has 1 NaN rsID row (data artifact pointing to UBALD2)
- **Gene assignment: 100% match** on all 18 shared rsIDs
- Our pipeline has 1 extra variant (`DRAGEN:chr16:318854:T:C` → PDIA2) with clean rsID

## Key Variant: rs112233623

- Position: chr6:41957259 (hg38), within K562 footprint chr6:41957259-41957284
- PIP = 1.0 across 10 erythroid traits (HLDRC, HLSRP, MCHC, MCH, MCV, MSCV, RBCDW, RBC, RC, RP)
- NOT in HC, HP, IRF, LP, Lymphocyte credible sets
- TF effect: GATA1::TAL1 Disrupt — disrupts co-binding to alter CCND3 regulation for RBC count variation
- Was missed by Bug 1 (only in traits other than HC) — now correctly captured

## Architecture Notes

### comvar_var2tfbs.py Key Functions

- `extract_sequences()` — Extracts ref/alt sequences around footprints, determines ref/alt allele by checking reference genome
- `run_fimo()` — Runs FIMO, maps motif coordinates to genomic coords, filters to `var_in_motif` only
- `classify_tf_changes()` — Classifies as Create/Disrupt/Increase/Decrease/Unchange based on ref/alt p-values (NaN treated as 1.0)
- `deduplicate_tf_hits()` — "Corrected TFBS": per rsID, keeps best p-value per TF for ref/alt separately, re-merges on TF with outer join, re-classifies

### TF Change Classification Logic

```
p_ref=NaN, p_alt=value  -> Create  (new TF binding in alt)
p_ref=value, p_alt=NaN  -> Disrupt (TF binding lost in alt)
p_ref > p_alt            -> Increase (stronger binding in alt)
p_ref < p_alt            -> Decrease (weaker binding in alt)
p_ref == p_alt           -> Unchange
```

### TF Name Extraction

FIMO motif_name format: `"MA0001.1 ARNT+"` -> TF name extracted as `motif_name.split(" ")[1][:-1].upper()` (strip strand suffix, uppercase)
