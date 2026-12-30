#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:?WORK_ROOT is required}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:?WORKFLOW_ROOT is required}"
SOURCE_DIR="${SOURCE_DIR:?SOURCE_DIR is required}"
LDSC_RESULTS_DIR="${LDSC_RESULTS_DIR:?LDSC_RESULTS_DIR is required}"
TRAITS_FILE="${TRAITS_FILE:-$WORKFLOW_ROOT/traits_28.tsv}"
TASK_ID="${SLURM_ARRAY_TASK_ID:-${1:-}}"
LDSC_STEM="${LDSC_STEM:-FOODIE260818.HepG2.FOODIE.FPraw.hg38}"

[[ "$TASK_ID" =~ ^[0-9]+$ ]] || { echo "A zero-based task ID is required" >&2; exit 2; }
row=$(awk -F '\t' -v row="$((TASK_ID + 2))" 'NR == row {print; exit}' "$TRAITS_FILE")
[[ -n "$row" ]] || { echo "No trait at task ID $TASK_ID" >&2; exit 2; }
IFS=$'\t' read -r trait source_name <<< "$row"

source_path="$SOURCE_DIR/$source_name"
ldsc_log="$LDSC_RESULTS_DIR/${trait}_baseline_plus_${LDSC_STEM}_ldsc.log"
output_path="$WORK_ROOT/sumstats/$trait.sumstats"
metadata_path="$WORK_ROOT/trait_meta/$trait.tsv"
temporary_output="$output_path.tmp.$$"
temporary_n="$metadata_path.n.tmp.$$"
temporary_metadata="$metadata_path.tmp.$$"

[[ -s "$source_path" ]] || { echo "Missing source summary statistics: $source_path" >&2; exit 1; }
[[ -s "$ldsc_log" ]] || { echo "Missing matched S-LDSC log: $ldsc_log" >&2; exit 1; }
mkdir -p "$WORK_ROOT/sumstats" "$WORK_ROOT/trait_meta"

intercept=$(grep 'Intercept:' "$ldsc_log" | tail -n 1 | sed -E 's/.*Intercept: ([^ ]+).*/\1/')
[[ "$intercept" =~ ^[0-9]+([.][0-9]+)?$ ]] || {
    echo "Invalid intercept for $trait: $intercept" >&2
    exit 1
}

if [[ -s "$output_path" && -s "$metadata_path" ]]; then
    [[ "$(sed -n '1p' "$output_path")" == $'SNP\tA1\tA2\tZ\tN' ]] || {
        echo "Unexpected header in $output_path" >&2
        exit 1
    }
    echo "Reusing $output_path and $metadata_path"
    exit 0
fi

trap 'rm -f "$temporary_output" "$temporary_n" "$temporary_metadata"' EXIT
gzip -cd "$source_path" | awk -F '\t' -v n_file="$temporary_n" '
    NR == 1 {
        if ($0 != "SNP\tA1\tA2\tZ\tN") exit 2
        print
        next
    }
    {
        if (($5 + 0) > max_n) max_n = $5 + 0
        print
    }
    END {
        if (max_n <= 0) exit 3
        print max_n > n_file
    }
' > "$temporary_output"

sample_size=$(sed -n '1p' "$temporary_n")
[[ "$sample_size" =~ ^[1-9][0-9]*$ ]] || {
    echo "Invalid maximum sample size for $trait: $sample_size" >&2
    exit 1
}
printf 'trait\tintercept\tsample_size\tldsc_log\n%s\t%s\t%s\t%s\n' \
    "$trait" "$intercept" "$sample_size" "$ldsc_log" > "$temporary_metadata"
mv "$temporary_output" "$output_path"
mv "$temporary_metadata" "$metadata_path"
rm -f "$temporary_n"
trap - EXIT
echo "Prepared $trait (N=$sample_size, intercept=$intercept)"
