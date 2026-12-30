#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:?WORK_ROOT is required}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:?WORKFLOW_ROOT is required}"
GRAPHLD_ROOT="${GRAPHLD_ROOT:-/__vartfbridge__/shared/software/graphld}"
TRAITS_FILE="${TRAITS_FILE:-$WORKFLOW_ROOT/traits_28.tsv}"
ANNOTATIONS_FILE="${ANNOTATIONS_FILE:-$WORKFLOW_ROOT/annotations_hepg2.tsv}"
TASK_ID="${SLURM_ARRAY_TASK_ID:-${1:-}}"

[[ "$TASK_ID" =~ ^[0-9]+$ ]] || { echo "A zero-based task ID is required" >&2; exit 2; }
trait_row=$(awk -F '\t' -v row="$((TASK_ID + 2))" 'NR == row {print; exit}' "$TRAITS_FILE")
annotation_row=$(awk -F '\t' 'NR == 2 {print; exit}' "$ANNOTATIONS_FILE")
[[ -n "$trait_row" ]] || { echo "No trait at task ID $TASK_ID" >&2; exit 2; }
[[ -n "$annotation_row" ]] || { echo "Missing annotation metadata" >&2; exit 2; }
IFS=$'\t' read -r trait source_name <<< "$trait_row"
IFS=$'\t' read -r cell annotation bed_source bed_name <<< "$annotation_row"

metadata_path="$WORK_ROOT/trait_meta/$trait.tsv"
metadata_row=$(awk -F '\t' 'NR == 2 {print; exit}' "$metadata_path")
[[ -n "$metadata_row" ]] || { echo "Missing trait metadata: $metadata_path" >&2; exit 1; }
IFS=$'\t' read -r metadata_trait intercept sample_size ldsc_log <<< "$metadata_row"
[[ "$metadata_trait" == "$trait" ]] || { echo "Trait metadata mismatch" >&2; exit 1; }

sumstats="$WORK_ROOT/sumstats/$trait.sumstats"
annot_dir="$WORK_ROOT/annotations/$annotation"
output_prefix="$WORK_ROOT/results/${trait}.${annotation}"
output_file="$output_prefix.tall.csv"
convergence_file="$output_prefix.convergence.csv"
attempt_file="$output_prefix.attempt.tsv"
[[ -s "$sumstats" ]] || { echo "Missing prepared summary statistics: $sumstats" >&2; exit 1; }
[[ -d "$annot_dir" ]] || { echo "Missing annotation directory: $annot_dir" >&2; exit 1; }

if [[ -s "$output_file" && -s "$convergence_file" ]] &&
   awk -F ',' 'NR == 2 && $1 == "True" {found=1} END {exit !found}' "$convergence_file"; then
    echo "Reusing converged result $output_file"
    exit 0
fi

source "$GRAPHLD_ROOT/bashrc_conda"
conda activate suitesparse
cd "$GRAPHLD_ROOT"
cpus="${SLURM_CPUS_PER_TASK:-8}"

run_attempt() {
    local attempt="$1"
    shift
    rm -f "$output_file" "$convergence_file"
    printf 'attempt\toptions\n%s\t%s\n' "$attempt" "$*" > "$attempt_file"
    graphld reml \
        "$sumstats" \
        "$output_prefix" \
        --name "${trait}.${annotation}" \
        --annot-dir "$annot_dir" \
        --metadata "$GRAPHLD_ROOT/data/ldgms/metadata.csv" \
        --population EUR \
        --num-samples "$sample_size" \
        --intercept "$intercept" \
        --num-processes "$cpus" \
        --num-iterations 100 \
        --num-jackknife-blocks 100 \
        --xtrace-num-samples 100 \
        "$@"
    [[ -s "$convergence_file" ]] &&
        awk -F ',' 'NR == 2 && $1 == "True" {found=1} END {exit !found}' "$convergence_file"
}

if run_attempt 1; then
    echo "Completed $cell $trait on attempt 1"
    exit 0
fi

echo "Attempt 1 failed or did not converge; retrying with trust-region reset" >&2
if run_attempt 2 --reset-trust-region; then
    echo "Completed $cell $trait on attempt 2"
    exit 0
fi

echo "GraphREML failed to converge after two attempts: cell=$cell trait=$trait" >&2
exit 1
