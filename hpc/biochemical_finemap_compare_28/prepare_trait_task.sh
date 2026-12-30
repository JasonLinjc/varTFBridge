#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 TRAITS_TSV OUTPUT_ROOT WORKFLOW_DIR" >&2
    exit 2
fi

TRAITS_TSV=$1
OUTPUT_ROOT=$2
SCRIPT_DIR=$3
TASK_INDEX="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}"
SNP_INFO="${SNP_INFO:-/__vartfbridge__/work/GCTB/hg38_13M_eigen_coordinate_view_20260902/snp.info}"
LD_PREFIX_PATTERN="${LD_PREFIX_PATTERN:-}"
if [[ -z "$LD_PREFIX_PATTERN" ]]; then
    LD_PREFIX_PATTERN='/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr{chrom}_GEL'
fi
MAX_LOCI_PER_TRAIT="${MAX_LOCI_PER_TRAIT:-0}"

task_line=$(awk -F '\t' -v i="$TASK_INDEX" '
    NR > 1 && $1 == i {print; found=1; exit}
    END {if (!found) exit 1}
' "$TRAITS_TSV")
IFS=$'\t' read -r task_id trait source_file <<< "$task_line"

[[ -s "$source_file" ]] || { echo "Missing $source_file" >&2; exit 1; }
[[ -s "$SNP_INFO" ]] || { echo "Missing $SNP_INFO" >&2; exit 1; }
mkdir -p "$OUTPUT_ROOT/lead_candidates"
candidate_file="$OUTPUT_ROOT/lead_candidates/${trait}.tsv"
if [[ ! -s "$candidate_file" ]]; then
    candidate_tmp="${candidate_file}.tmp.$$"
    trap 'rm -f "$candidate_tmp"' EXIT
    awk 'BEGIN {FS=OFS="\t"}
        NR == 1 {
            for (i = 1; i <= NF; i++) column[$i] = i
            required[1] = "ID"; required[2] = "CHROM"; required[3] = "GENPOS"
            required[4] = "A1FREQ"; required[5] = "INFO"; required[6] = "N"
            required[7] = "SE"; required[8] = "LOG10P"; required[9] = "p_regenie"
            for (i = 1; i <= 9; i++) if (!(required[i] in column)) exit 3
            print "ID", "CHROM", "GENPOS", "LOG10P", "p_regenie"
            next
        }
        {
            chrom = $(column["CHROM"]); sub(/^chr/, "", chrom)
            pos = $(column["GENPOS"]) + 0
            freq = $(column["A1FREQ"]) + 0
            if (chrom !~ /^[0-9]+$/ || chrom < 1 || chrom > 22) next
            if (chrom == 6 && pos >= 25000000 && pos <= 34000000) next
            if ($(column["INFO"]) + 0 < 0.9 || freq < 0.01 || freq > 0.99) next
            if ($(column["N"]) + 0 <= 0 || $(column["SE"]) + 0 <= 0) next
            if ($(column["LOG10P"]) + 0 < 7.301029995663981) next
            print $(column["ID"]), chrom, pos, $(column["LOG10P"]), $(column["p_regenie"])
        }
    ' "$source_file" > "$candidate_tmp"
    mv "$candidate_tmp" "$candidate_file"
    trap - EXIT
fi

python3 "$SCRIPT_DIR/prepare_trait_loci.py" \
    --trait "$trait" \
    --sumstats "$source_file" \
    --candidate-file "$candidate_file" \
    --snp-info "$SNP_INFO" \
    --ld-prefix-pattern "$LD_PREFIX_PATTERN" \
    --output-root "$OUTPUT_ROOT" \
    --max-loci "$MAX_LOCI_PER_TRAIT"
