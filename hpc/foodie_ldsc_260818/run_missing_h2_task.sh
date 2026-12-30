#!/usr/bin/env bash
set -euo pipefail

: "${TASKS_TSV:?TASKS_TSV must point to the missing-task table}"

PIPELINE_ROOT="${PIPELINE_ROOT:-/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline}"
GLOBAL_CONFIG="${GLOBAL_CONFIG:-$PIPELINE_ROOT/config.global.toml}"
CPUS="${SLURM_CPUS_PER_TASK:-4}"
TASK_INDEX="${SLURM_ARRAY_TASK_ID:?This script must run as a Slurm array task}"

task_line="$({
    awk -F '\t' -v task_id="$TASK_INDEX" '
        NR > 1 && $1 == task_id {print; found=1; exit}
        END {if (!found) exit 1}
    ' "$TASKS_TSV"
})"
IFS=$'\t' read -r task_id cell annotation stem trait expected_result <<< "$task_line"

[[ "$task_id" == "$TASK_INDEX" && -n "$stem" && -n "$trait" ]] || {
    echo "Invalid task row for array index $TASK_INDEX" >&2
    exit 1
}

echo "task=$task_id cell=$cell annotation=$annotation stem=$stem trait=$trait"
cd "$PIPELINE_ROOT"
export PYTHONNOUSERSITE=1
export PYTHONPATH="$PIPELINE_ROOT:$PIPELINE_ROOT/.deps"
python3 runners/run_gwas_ldsc.py \
    --global-config "$GLOBAL_CONFIG" \
    --threads "$CPUS" \
    --trait "$trait" \
    --stem "$stem" \
    h2

[[ -s "$expected_result" ]] || {
    echo "Expected result was not created: $expected_result" >&2
    exit 1
}
echo "complete=$expected_result"
