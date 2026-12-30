#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PYTHON="${PYTHON:-python3}"
OUTPUT_DIR="${OUTPUT_DIR:-$ROOT/results/K562_new_FOODIE_finemap}"

export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-$OUTPUT_DIR/.numba_cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-$OUTPUT_DIR/.matplotlib}"
mkdir -p "$NUMBA_CACHE_DIR" "$MPLCONFIGDIR"

FOOTPRINT_SOURCE="$ROOT/data/FOODIE_latest_260818/PanCell21_NDR_FP/footprints/K562_NDR_Called_Footprints.bed"
FOOTPRINT_DIR="$OUTPUT_DIR/footprints"
FOOTPRINT_BED="$FOOTPRINT_DIR/K562_new_FOODIE_footprints.hg38.bed"
OVERLAP_DIR="$OUTPUT_DIR/overlap"
OVERLAP_TRAITS="$OVERLAP_DIR/K562_new_FOODIE_footprints.hg38"
VARIANT_BED="$OVERLAP_DIR/GWFM_variants_in_K562_new_FOODIE_footprints.hg38.bed"
FASTA_DIR="$OUTPUT_DIR/fasta_harmonized"
JASPAR_DIR="$OUTPUT_DIR/var2tfbs_jaspar2026"
H14CORE_DIR="$OUTPUT_DIR/var2tfbs_h14core"
VAR2GENE_DIR="$OUTPUT_DIR/var2gene"
KEGG_DIR="$OUTPUT_DIR/KEGG"
MOTIF_BASENAME="K562_new_FOODIE_footprints_var2tfbs.csv"

"$PYTHON" "$ROOT/scripts/prepare_foodie_footprint_bed.py" \
    --input "$FOOTPRINT_SOURCE" \
    --output "$FOOTPRINT_BED"

"$PYTHON" "$ROOT/scripts/comvar_overlap_foodie_footprints.py" \
    --snp-dir "$ROOT/data/GWFM_erythroids/credible_set_snpRes" \
    --snp-suffix "_credible_set_hg38.csv" \
    --lcs-dir "$ROOT/data/GWFM_erythroids/lcs" \
    --footprint-dir "$FOOTPRINT_DIR" \
    --bed-pattern "K562_new_FOODIE_footprints.hg38.bed" \
    --out-dir "$OVERLAP_DIR"

"$PYTHON" "$ROOT/scripts/comvar_var2tfbs.py" \
    --input-bed "$VARIANT_BED" \
    --allele-src "$OVERLAP_TRAITS" \
    --ref-genome "$ROOT/data/reference/hg38.fa" \
    --meme-file "$ROOT/data/JASPAR_MEME/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt" \
    --motif-db jaspar \
    --fasta-dir "$FASTA_DIR" \
    --out-dir "$JASPAR_DIR" \
    --ext-bp 30 \
    --fimo-threshold 0.0001

"$PYTHON" "$ROOT/scripts/comvar_var2tfbs.py" \
    --input-bed "$VARIANT_BED" \
    --allele-src "$OVERLAP_TRAITS" \
    --ref-genome "$ROOT/data/reference/hg38.fa" \
    --meme-file "$ROOT/data/JASPAR_MEME/H14CORE_meme_format.meme" \
    --motif-db h14core \
    --fasta-dir "$FASTA_DIR" \
    --out-dir "$H14CORE_DIR" \
    --ext-bp 30 \
    --fimo-threshold 0.0001

"$PYTHON" "$ROOT/scripts/summarize_k562_foodie_finemap_motifs.py" \
    --overlap-dir "$OVERLAP_TRAITS" \
    --variant-bed "$VARIANT_BED" \
    --jaspar "$JASPAR_DIR/$MOTIF_BASENAME" \
    --h14core "$H14CORE_DIR/$MOTIF_BASENAME" \
    --ref-fasta "$FASTA_DIR/K562_new_FOODIE_footprints_ref_seqExt30bp.fa" \
    --chip-bed "$ROOT/data/TF_ChIP/encRegTfbsClusteredWithCells.K562.hg38.csv" \
    --expression "$ROOT/data/gene_expr/K562_ENCFF485RIA_gene.tsv" \
    --out-dir "$OUTPUT_DIR/summary"

"$PYTHON" "$ROOT/scripts/link_var2gene.py" \
    --var2tfbs "$JASPAR_DIR/$MOTIF_BASENAME" \
    --footprint-bed "$FOOTPRINT_BED" \
    --enhancer-bed "$ROOT/data/ABC_FP_results/K562_FOODIE_ATAC/Neighborhoods/EnhancerList.bed" \
    --abc-predictions "$ROOT/data/ABC_FP_results/K562_FOODIE_ATAC/Predictions/EnhancerPredictionsAllPutative.tsv.gz" \
    --tf-expr "$ROOT/data/gene_expr/K562_ENCFF485RIA_gene.tsv" \
    --cell K562 \
    --abc-threshold 0 \
    --prefix finemap_jaspar2026 \
    --out-dir "$VAR2GENE_DIR"

"$PYTHON" "$ROOT/scripts/kegg_enrichment_k562_foodie.py" \
    --variant-summary "$OUTPUT_DIR/summary/fine_mapped_variants_in_new_k562_foodie.csv" \
    --priority-variants "$OUTPUT_DIR/summary/priority_variant_motif_candidates_PIP0.5.csv" \
    --motif-changes "$OUTPUT_DIR/summary/motif_changes_all.csv" \
    --abc-max "$VAR2GENE_DIR/K562_new_FOODIE_footprints_finemap_jaspar2026_ABC-FP-Max.csv" \
    --abc-predictions "$ROOT/data/ABC_FP_results/K562_FOODIE_ATAC/Predictions/EnhancerPredictionsAllPutative.tsv.gz" \
    --kegg "$ROOT/data/GSEA_MSigDB/KEGG_2021_Human.gmt" \
    --kegg-medicus "$ROOT/data/GSEA_MSigDB/c2.cp.kegg_medicus.v2025.1.Hs.symbols.gmt" \
    --out-dir "$KEGG_DIR"
