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
EXPECTED_N="${EXPECTED_N:-408112}"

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
    gzip -dc "$source_file" | awk -v expected_n="$EXPECTED_N" 'BEGIN {FS=OFS="\t"}
        NR == 1 {
            for (i = 1; i <= NF; i++) column[$i] = i
            required[1] = "SNP"; required[2] = "A1"; required[3] = "A2"
            required[4] = "Z"; required[5] = "N"
            for (i = 1; i <= 5; i++) if (!(required[i] in column)) exit 3
            print "SNP", "A1", "A2", "Z", "N"
            next
        }
        {
            z = $(column["Z"]) + 0
            n = $(column["N"]) + 0
            if (n != expected_n) next
            if (z < 0) z = -z
            # Two-sided P < 5e-8 is |Z| > 5.451310438.
            if (z < 5.451310438) next
            print $(column["SNP"]), $(column["A1"]), $(column["A2"]), $(column["Z"]), $(column["N"])
        }
    ' > "$candidate_tmp"
    mv "$candidate_tmp" "$candidate_file"
    trap - EXIT
fi

python3 "$SCRIPT_DIR/prepare_blood_trait_loci.py" \
    --trait "$trait" \
    --sumstats "$source_file" \
    --candidate-file "$candidate_file" \
    --snp-info "$SNP_INFO" \
    --ld-prefix-pattern "$LD_PREFIX_PATTERN" \
    --output-root "$OUTPUT_ROOT" \
    --expected-n "$EXPECTED_N" \
    --max-loci "$MAX_LOCI_PER_TRAIT"
