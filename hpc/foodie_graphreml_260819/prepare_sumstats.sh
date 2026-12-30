#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:-/__vartfbridge__/ldsc/FOODIE_graphREML_260819}"
SOURCE_DIR="${SOURCE_DIR:-/__vartfbridge__/ldsc/gwas_munged_29_blood_traits_rmMHC_N408112_20260819}"
TRAITS_FILE="${TRAITS_FILE:-$WORK_ROOT/workflow/traits.tsv}"
TASK_ID="${SLURM_ARRAY_TASK_ID:-${1:-}}"

[[ "$TASK_ID" =~ ^[0-9]+$ ]] || { echo "A zero-based task ID is required" >&2; exit 2; }
row="$(awk -F '\t' -v row="$((TASK_ID + 2))" 'NR == row {print; exit}' "$TRAITS_FILE")"
[[ -n "$row" ]] || { echo "No trait at task ID $TASK_ID" >&2; exit 2; }
IFS=$'\t' read -r trait source_name intercept <<< "$row"

mkdir -p "$WORK_ROOT/sumstats"
source_path="$SOURCE_DIR/$source_name"
output_path="$WORK_ROOT/sumstats/$trait.sumstats"
temporary_path="$output_path.tmp.$$"
[[ -s "$source_path" ]] || { echo "Missing source summary statistics: $source_path" >&2; exit 1; }

if [[ -s "$output_path" ]]; then
    header="$(sed -n '1p' "$output_path")"
    [[ "$header" == $'SNP\tA1\tA2\tZ\tN' ]] || { echo "Unexpected header in $output_path" >&2; exit 1; }
    echo "Reusing $output_path"
    exit 0
fi

trap 'rm -f "$temporary_path"' EXIT
gzip -cd "$source_path" > "$temporary_path"
header="$(sed -n '1p' "$temporary_path")"
[[ "$header" == $'SNP\tA1\tA2\tZ\tN' ]] || { echo "Unexpected header in $source_path" >&2; exit 1; }
mv "$temporary_path" "$output_path"
trap - EXIT
echo "Prepared $trait at $output_path"
