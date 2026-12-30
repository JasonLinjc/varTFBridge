#!/usr/bin/env bash
set -euo pipefail

OUTPUT_ROOT="${OUTPUT_ROOT:-/__vartfbridge__/work/gctb_hg38_validation_mch_20260902}"
HG38_EIGEN="${HG38_EIGEN:-/__vartfbridge__/work/GCTB/hg38_13M_eigen_coordinate_view_20260902}"
ANNOTATION="${ANNOTATION:-$HG38_EIGEN/annot_baseline2.2_13M.snpid.txt}"
GENE_MAP="${GENE_MAP:-$HG38_EIGEN/gene_map_hg38_hg19.txt}"
GCTB="${GCTB:-/__vartfbridge__/shared/software/GCTB/2.5.4/gctb}"
THREADS="${SLURM_CPUS_PER_TASK:-32}"

gwas_file="$OUTPUT_ROOT/input_ma/mch.gwas.ma"
impute_prefix="$OUTPUT_ROOT/imputed/mch"
result_prefix="$OUTPUT_ROOT/results/mch_hg38"
mkdir -p "$OUTPUT_ROOT/imputed" "$OUTPUT_ROOT/results" "$OUTPUT_ROOT/status"

[[ -s "$HG38_EIGEN/snp.info" ]] || { echo "Missing hg38 snp.info" >&2; exit 1; }
[[ -L "$HG38_EIGEN/block1.eigen.bin" || -s "$HG38_EIGEN/block1.eigen.bin" ]] || {
    echo "Missing hg38 eigen blocks" >&2; exit 1;
}
[[ -s "$HG38_EIGEN/rsq0.5.pwld" ]] || {
    echo "Missing $HG38_EIGEN/rsq0.5.pwld; generate it with GCTB --get-pwld" >&2
    exit 1
}
[[ -s "$gwas_file" ]] || { echo "Missing $gwas_file" >&2; exit 1; }

if [[ ! -s "${impute_prefix}.imputed.ma" ]]; then
    "$GCTB" \
        --ldm-eigen "$HG38_EIGEN" \
        --gwas-summary "$gwas_file" \
        --impute-summary \
        --thread "$THREADS" \
        --out "$impute_prefix"
fi

"$GCTB" \
    --gwfm RC \
    --ldm-eigen "$HG38_EIGEN" \
    --gwas-summary "${impute_prefix}.imputed.ma" \
    --annot "$ANNOTATION" \
    --gene-map "$GENE_MAP" \
    --genome-build hg38 \
    --thread "$THREADS" \
    --out "$result_prefix"

[[ -s "${result_prefix}.snpRes" ]] || { echo "Missing MCH hg38 snpRes" >&2; exit 1; }
[[ -s "${result_prefix}.lcs" ]] || { echo "Missing MCH hg38 lcs" >&2; exit 1; }
date -u +%Y-%m-%dT%H:%M:%SZ > "$OUTPUT_ROOT/status/mch_hg38.complete"
echo "Completed MCH hg38 validation: $result_prefix"
