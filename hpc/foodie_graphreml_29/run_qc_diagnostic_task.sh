#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:?WORK_ROOT is required}"
CELL="${CELL:?CELL is required}"
GRAPHLD_ROOT="${GRAPHLD_ROOT:-/__vartfbridge__/shared/software/graphld}"
TASK_ID="${SLURM_ARRAY_TASK_ID:-${1:-}}"

[[ "$TASK_ID" =~ ^[0-3]$ ]] || { echo "Task ID must be 0-3" >&2; exit 2; }

case "$((TASK_ID % 2))" in
    0) trait=mpv; intercept=1.2302 ;;
    1) trait=mscv; intercept=1.3198 ;;
esac
case "$((TASK_ID / 2))" in
    0) threshold=408.112; threshold_tag=chisq408 ;;
    1) threshold=200; threshold_tag=chisq200 ;;
esac

annotation="${CELL}_new_FPraw"
sumstats="$WORK_ROOT/sumstats/$trait.sumstats"
annot_dir="$WORK_ROOT/annotations/$annotation"
output_dir="$WORK_ROOT/qc_results"
profile="xtrace200_iter50_jk50"
output_prefix="$output_dir/${trait}.${annotation}.${threshold_tag}.${profile}"
output_file="$output_prefix.tall.csv"
convergence_file="$output_prefix.convergence.csv"
mkdir -p "$output_dir"

[[ -s "$sumstats" ]] || { echo "Missing sumstats: $sumstats" >&2; exit 1; }
[[ -d "$annot_dir" ]] || { echo "Missing annotation directory: $annot_dir" >&2; exit 1; }

if [[ -s "$output_file" && -s "$convergence_file" ]] &&
   awk -F ',' 'NR == 2 && $1 == "True" {found=1} END {exit !found}' "$convergence_file"; then
    echo "Reusing converged diagnostic result $output_file"
    exit 0
fi
rm -f "$output_file" "$convergence_file"

source "$GRAPHLD_ROOT/bashrc_conda"
conda activate suitesparse
cd "$GRAPHLD_ROOT"

graphld reml \
    "$sumstats" \
    "$output_prefix" \
    --name "${trait}.${annotation}.${threshold_tag}.${profile}" \
    --annot-dir "$annot_dir" \
    --metadata "$GRAPHLD_ROOT/data/ldgms/metadata.csv" \
    --population EUR \
    --num-samples 408112 \
    --intercept "$intercept" \
    --num-processes "${SLURM_CPUS_PER_TASK:-8}" \
    --num-iterations 50 \
    --reset-trust-region \
    --xtrace-num-samples 200 \
    --max-chisq-threshold "$threshold" \
    --num-jackknife-blocks 50

awk -F ',' 'NR == 2 && $1 == "True" {found=1} END {exit !found}' "$convergence_file" || {
    echo "Diagnostic rerun did not converge: cell=$CELL trait=$trait threshold=$threshold" >&2
    exit 1
}
echo "Completed diagnostic rerun: cell=$CELL trait=$trait threshold=$threshold"
