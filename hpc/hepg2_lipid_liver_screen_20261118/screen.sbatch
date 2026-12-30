#!/usr/bin/env bash
set -euo pipefail
root=${1:?}
py="$HOME/miniconda3/envs/alphagenome_env/bin/python"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
exec "$py" "$root/screen.py" "$root/shard_${SLURM_ARRAY_TASK_ID}" "$SLURM_ARRAY_TASK_ID" 4
