#!/usr/bin/env bash
set -euo pipefail
TASK_ROOT="$1"
TASK_MODE="$2"
PYTHON=/__vartfbridge__/conda/envs/alphagenome_env/bin/python
export OMP_NUM_THREADS=4
export MKL_NUM_THREADS=4
if [[ "$TASK_MODE" == gate ]]; then
    nvidia-smi --query-gpu=name,memory.total,compute_cap --format=csv,noheader
    "$PYTHON" -u "$TASK_ROOT/predict_significant_local.py" gate --root "$TASK_ROOT"
elif [[ "$TASK_MODE" == run ]]; then
    "$PYTHON" -u "$TASK_ROOT/predict_significant_local.py" run --root "$TASK_ROOT" --shard "$SLURM_ARRAY_TASK_ID"
else
    echo "Unsupported mode: $TASK_MODE" >&2
    exit 2
fi
