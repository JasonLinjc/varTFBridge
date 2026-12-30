#!/usr/bin/env bash
set -euo pipefail
CODE=${1:?}
MODE=${2:?}
sha256sum --check "$CODE/code.sha256"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:?}" OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK" MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"
PYTHON=/__vartfbridge__/shared/software/Miniconda3/bin/python
if [[ "$MODE" == run ]]; then
    "$PYTHON" -u "$CODE/finemap_only.py" run --code "$CODE"
elif [[ "$MODE" == collect ]]; then
    "$PYTHON" -u "$CODE/oversized_finemap_only.py" --code "$CODE"
else
    exit 2
fi
