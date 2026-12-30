#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 TRAITS_TSV OUTPUT_ROOT" >&2
    exit 2
fi

TRAITS_TSV=$1
OUTPUT_ROOT=$2
TASK_INDEX="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}"
THREADS="${SLURM_CPUS_PER_TASK:-32}"

GCTB="${GCTB:-/__vartfbridge__/shared/software/GCTB/2.5.4/gctb}"
LDM_EIGEN="${LDM_EIGEN:-/__vartfbridge__/work/GCTB/hg38_13M_eigen_coordinate_view_20260902}"
ANNOTATION="${ANNOTATION:-$LDM_EIGEN/annot_baseline2.2_13M.snpid.txt}"
GENE_MAP="${GENE_MAP:-$LDM_EIGEN/gene_map_hg38_hg19.txt}"
GENOME_BUILD="${GENOME_BUILD:-hg38}"

task_line=$(awk -F '\t' -v i="$TASK_INDEX" '
    NR > 1 && $1 == i {print; found=1; exit}
    END {if (!found) exit 1}
' "$TRAITS_TSV")
IFS=$'\t' read -r task_id trait source_file <<< "$task_line"

gwas_file="$OUTPUT_ROOT/input_ma/${trait}.gwas.ma"
impute_prefix="$OUTPUT_ROOT/imputed/${trait}"
result_prefix="$OUTPUT_ROOT/results/${trait}"
imputed_file="${impute_prefix}.imputed.ma"
done_file="$OUTPUT_ROOT/status/${trait}.complete"

[[ -x "$GCTB" ]] || { echo "Missing executable $GCTB" >&2; exit 1; }
[[ -d "$LDM_EIGEN" ]] || { echo "Missing $LDM_EIGEN" >&2; exit 1; }
[[ -s "$LDM_EIGEN/rsq0.5.pwld" ]] || {
    echo "Missing $LDM_EIGEN/rsq0.5.pwld; generate it with GCTB --get-pwld" >&2
    exit 1
}
[[ -s "$ANNOTATION" ]] || { echo "Missing $ANNOTATION" >&2; exit 1; }
[[ -s "$GENE_MAP" ]] || { echo "Missing $GENE_MAP" >&2; exit 1; }
[[ -s "$gwas_file" ]] || { echo "Missing $gwas_file" >&2; exit 1; }
mkdir -p "$OUTPUT_ROOT/imputed" "$OUTPUT_ROOT/results" "$OUTPUT_ROOT/status"

if [[ -s "$done_file" && -s "${result_prefix}.snpRes" && -s "${result_prefix}.lcs" ]]; then
    echo "Reusing completed GWFM result for $trait"
    exit 0
fi

if [[ ! -s "$imputed_file" ]]; then
    "$GCTB" \
        --ldm-eigen "$LDM_EIGEN" \
        --gwas-summary "$gwas_file" \
        --impute-summary \
        --thread "$THREADS" \
        --out "$impute_prefix"
fi
[[ -s "$imputed_file" ]] || { echo "GCTB did not create $imputed_file" >&2; exit 1; }

"$GCTB" \
    --gwfm RC \
    --ldm-eigen "$LDM_EIGEN" \
    --gwas-summary "$imputed_file" \
    --annot "$ANNOTATION" \
    --gene-map "$GENE_MAP" \
    --genome-build "$GENOME_BUILD" \
    --thread "$THREADS" \
    --out "$result_prefix"

[[ -s "${result_prefix}.snpRes" ]] || { echo "Missing ${result_prefix}.snpRes" >&2; exit 1; }
[[ -s "${result_prefix}.lcs" ]] || { echo "Missing ${result_prefix}.lcs" >&2; exit 1; }
{
    printf 'trait\t%s\n' "$trait"
    printf 'completed_utc\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    printf 'gctb\t%s\n' "$GCTB"
    printf 'ldm_eigen\t%s\n' "$LDM_EIGEN"
    printf 'genome_build\t%s\n' "$GENOME_BUILD"
    printf 'threads\t%s\n' "$THREADS"
} > "$done_file"
echo "Completed GWFM for $trait: $result_prefix"
