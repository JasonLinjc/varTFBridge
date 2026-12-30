#!/usr/bin/env bash
set -euo pipefail
ROOT="${1:?}"
PIPELINE=/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline
CONFIG="$PIPELINE/config.global.toml"
export PYTHONDONTWRITEBYTECODE=1
export PYTHONNOUSERSITE=1
export PYTHONPATH="$PIPELINE:$PIPELINE/.deps"
line=$(sed -n "$((SLURM_ARRAY_TASK_ID+2))p" "$ROOT/tasks.tsv")
IFS=$'\t' read -r id model trait sumstats annot_dir results_dir expected <<< "$line"
echo "task=$id model=$model trait=$trait"
python3 "$ROOT/run_one_h2.py" \
    --pipeline-root "$PIPELINE" \
    --global-config "$CONFIG" \
    --trait "$trait" \
    --sumstats "$sumstats" \
    --stem "$model" \
    --annot-dir "$annot_dir" \
    --results-dir "$results_dir" \
    --threads "${SLURM_CPUS_PER_TASK:-2}"
