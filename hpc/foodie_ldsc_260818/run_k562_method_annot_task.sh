#!/usr/bin/env bash
set -euo pipefail

: "${ANNOT_TASKS:?ANNOT_TASKS is required}"
: "${WORKFLOW_ROOT:?WORKFLOW_ROOT is required}"
: "${PIPELINE_ROOT:?PIPELINE_ROOT is required}"
: "${GLOBAL_CONFIG:?GLOBAL_CONFIG is required}"

line="$(awk -F '\t' -v i="$SLURM_ARRAY_TASK_ID" \
    'NR > 1 && $1 == i {print; found=1; exit} END {if (!found) exit 1}' \
    "$ANNOT_TASKS")"
IFS=$'\t' read -r task_id stem chrom <<< "$line"
export PYTHONNOUSERSITE=1
export PYTHONPATH="$PIPELINE_ROOT:$PIPELINE_ROOT/.deps"
python3 "$WORKFLOW_ROOT/run_external_annot_chrom.py" \
    --pipeline-root "$PIPELINE_ROOT" \
    --global-config "$GLOBAL_CONFIG" \
    --stem "$stem" \
    --chrom "$chrom" \
    --threads "${SLURM_CPUS_PER_TASK:-4}"
