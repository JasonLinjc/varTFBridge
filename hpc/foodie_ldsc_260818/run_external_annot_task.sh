#!/usr/bin/env bash
set -euo pipefail

: "${TASKS_TSV:?TASKS_TSV is required}"
: "${WORKFLOW_ROOT:?WORKFLOW_ROOT is required}"
: "${PIPELINE_ROOT:?PIPELINE_ROOT is required}"
: "${GLOBAL_CONFIG:?GLOBAL_CONFIG is required}"

task_index="${SLURM_ARRAY_TASK_ID:?Run as a Slurm array task}"
task_line="$(awk -F '\t' -v i="$task_index" 'NR > 1 && $1 == i {print; found=1; exit} END {if (!found) exit 1}' "$TASKS_TSV")"
IFS=$'\t' read -r task_id cell annotation stem chrom <<< "$task_line"

echo "task=$task_id cell=$cell annotation=$annotation stem=$stem chromosome=$chrom"
export PYTHONNOUSERSITE=1
export PYTHONPATH="$PIPELINE_ROOT:$PIPELINE_ROOT/.deps"
python3 "$WORKFLOW_ROOT/run_external_annot_chrom.py" \
    --pipeline-root "$PIPELINE_ROOT" \
    --global-config "$GLOBAL_CONFIG" \
    --stem "$stem" \
    --chrom "$chrom" \
    --threads "${SLURM_CPUS_PER_TASK:-4}"

expected="${RUNS_ROOT:?RUNS_ROOT is required}/split_annot/$stem/${stem}.${chrom}.l2.ldscore.gz"
[[ -s "$expected" ]] || { echo "Expected LD score missing: $expected" >&2; exit 1; }
