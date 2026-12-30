#!/usr/bin/env bash
set -euo pipefail

: "${TASKS_TSV:?TASKS_TSV is required}"
: "${WORKFLOW_ROOT:?WORKFLOW_ROOT is required}"
: "${PIPELINE_ROOT:?PIPELINE_ROOT is required}"
: "${GLOBAL_CONFIG:?GLOBAL_CONFIG is required}"
: "${RESULTS_DIR:?RESULTS_DIR is required}"

task_index="${SLURM_ARRAY_TASK_ID:?Run as a Slurm array task}"
task_line="$(awk -F '\t' -v i="$task_index" 'NR > 1 && $1 == i {print; found=1; exit} END {if (!found) exit 1}' "$TASKS_TSV")"
IFS=$'\t' read -r task_id cell annotation stem trait sumstats expected_result <<< "$task_line"

echo "task=$task_id cell=$cell annotation=$annotation trait=$trait stem=$stem"
export PYTHONNOUSERSITE=1
export PYTHONPATH="$PIPELINE_ROOT:$PIPELINE_ROOT/.deps"
python3 "$WORKFLOW_ROOT/run_external_h2_task.py" \
    --pipeline-root "$PIPELINE_ROOT" \
    --global-config "$GLOBAL_CONFIG" \
    --trait "$trait" \
    --sumstats "$sumstats" \
    --stem "$stem" \
    --results-dir "$RESULTS_DIR" \
    --threads "${SLURM_CPUS_PER_TASK:-4}"

[[ -s "$expected_result" ]] || {
    echo "Expected result missing: $expected_result" >&2
    exit 1
}
