#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:-/__vartfbridge__/ldsc/FOODIE_graphREML_260819}"
GRAPHLD_ROOT="${GRAPHLD_ROOT:-/__vartfbridge__/shared/software/graphld}"
LDGM_POPULATION="${LDGM_POPULATION:-EUR}"
TRAITS_FILE="${TRAITS_FILE:-$WORK_ROOT/workflow/traits.tsv}"
ANNOTATIONS_FILE="${ANNOTATIONS_FILE:-$WORK_ROOT/workflow/annotations.tsv}"
TASK_ID="${SLURM_ARRAY_TASK_ID:-${1:-}}"
NUM_TRAITS="$(awk 'END {print NR - 1}' "$TRAITS_FILE")"

[[ "$TASK_ID" =~ ^[0-9]+$ ]] || { echo "A zero-based task ID is required" >&2; exit 2; }
trait_index=$((TASK_ID % NUM_TRAITS))
annotation_index=$((TASK_ID / NUM_TRAITS))
trait_row="$(awk -F '\t' -v row="$((trait_index + 2))" 'NR == row {print; exit}' "$TRAITS_FILE")"
annotation_row="$(awk -F '\t' -v row="$((annotation_index + 2))" 'NR == row {print; exit}' "$ANNOTATIONS_FILE")"
[[ -n "$trait_row" && -n "$annotation_row" ]] || { echo "No task at ID $TASK_ID" >&2; exit 2; }
IFS=$'\t' read -r trait source_name intercept <<< "$trait_row"
IFS=$'\t' read -r annotation cohort kind bed_source bed_name <<< "$annotation_row"

sumstats="$WORK_ROOT/sumstats/$trait.sumstats"
annot_dir="$WORK_ROOT/annotations/$annotation"
output_prefix="$WORK_ROOT/results/${trait}.${annotation}"
output_file="$output_prefix.tall.csv"
convergence_file="$output_prefix.convergence.csv"
[[ -s "$sumstats" ]] || { echo "Missing prepared summary statistics: $sumstats" >&2; exit 1; }
[[ -d "$annot_dir" ]] || { echo "Missing annotation directory: $annot_dir" >&2; exit 1; }

if [[ -s "$output_file" && -s "$convergence_file" ]]; then
    echo "Reusing completed result $output_file"
    exit 0
fi
rm -f "$output_file" "$convergence_file"

source "$GRAPHLD_ROOT/bashrc_conda"
conda activate suitesparse
cd "$GRAPHLD_ROOT"

cpus="${SLURM_CPUS_PER_TASK:-8}"
graphld reml \
    "$sumstats" \
    "$output_prefix" \
    --name "${trait}.${annotation}" \
    --annot-dir "$annot_dir" \
    --metadata "$GRAPHLD_ROOT/data/ldgms/metadata.csv" \
    --population "$LDGM_POPULATION" \
    --num-samples 408112 \
    --intercept "$intercept" \
    --num-processes "$cpus" \
    --num-jackknife-blocks 100 \
    --xtrace-num-samples 100

awk -F ',' 'NR == 2 {if ($1 != "True") exit 1}' "$convergence_file" || {
    echo "graphREML did not converge: $convergence_file" >&2
    exit 1
}
echo "Completed $trait $annotation"
