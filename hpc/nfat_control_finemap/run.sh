#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?}
STAGE=${2:?}
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export OPENBLAS_NUM_THREADS=$OMP_NUM_THREADS
export MKL_NUM_THREADS=$OMP_NUM_THREADS
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
if [[ "$STAGE" == run ]]; then
    "$PYTHON" -u "$ROOT/code/run.py" run --root "$ROOT" --task "${SLURM_ARRAY_TASK_ID:?}"
else
    "$PYTHON" -u "$ROOT/code/run.py" "$STAGE" --root "$ROOT"
fi
