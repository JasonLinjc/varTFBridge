#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:?WORK_ROOT is required}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:?WORKFLOW_ROOT is required}"
CELL="${CELL:?CELL is required}"
GRAPHLD_ROOT="${GRAPHLD_ROOT:-/__vartfbridge__/shared/software/graphld}"
TRAITS_FILE="${TRAITS_FILE:-$WORKFLOW_ROOT/traits_29.tsv}"
ANNOTATIONS_FILE="${ANNOTATIONS_FILE:-$WORKFLOW_ROOT/annotations_fp10.tsv}"
INTERCEPTS_FILE="${INTERCEPTS_FILE:-$WORK_ROOT/intercepts.tsv}"
TASK_ID="${SLURM_ARRAY_TASK_ID:-${1:-}}"

[[ "$TASK_ID" =~ ^[0-9]+$ ]] || { echo "A zero-based task ID is required" >&2; exit 2; }
trait_row="$(awk -F '\t' -v row="$((TASK_ID + 2))" 'NR == row {print; exit}' "$TRAITS_FILE")"
annotation_row="$(awk -F '\t' -v cell="$CELL" 'NR > 1 && $1 == cell {print; exit}' "$ANNOTATIONS_FILE")"
[[ -n "$trait_row" ]] || { echo "No trait at task ID $TASK_ID" >&2; exit 2; }
[[ -n "$annotation_row" ]] || { echo "No annotation for $CELL" >&2; exit 2; }
IFS=$'\t' read -r trait source_name unused_intercept <<< "$trait_row"
IFS=$'\t' read -r annotation_cell annotation bed_source bed_name <<< "$annotation_row"
intercept="$(awk -F '\t' -v cell="$CELL" -v trait="$trait" \
    'NR > 1 && $1 == cell && $2 == trait {print $3; exit}' "$INTERCEPTS_FILE")"
[[ "$intercept" =~ ^[0-9]+([.][0-9]+)?$ ]] || {
    echo "Missing or invalid matched FP10 intercept: cell=$CELL trait=$trait value=$intercept" >&2
    exit 1
}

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
        --num-samples 408112 \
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
    echo "Completed $CELL $trait with FP10 intercept=$intercept on attempt 1"
    exit 0
fi

echo "Attempt 1 failed or did not converge; retrying with trust-region reset" >&2
if run_attempt 2 --reset-trust-region; then
    echo "Completed $CELL $trait with FP10 intercept=$intercept on attempt 2"
    exit 0
fi

echo "GraphREML failed to converge after two attempts: cell=$CELL trait=$trait" >&2
exit 1
