#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?}
MODE=${2:?}
sha256sum --check "$ROOT/code/code.sha256"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:?}"
export OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"
exec /flash/__vartfbridge__/conda/envs/epinformer_env/bin/python \
    -u "$ROOT/code/sensitivity.py" "$MODE" --root "$ROOT"
