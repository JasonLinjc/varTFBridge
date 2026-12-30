#!/usr/bin/env bash
set -euo pipefail
CODE=${1:?}
MODE=${2:?}
sha256sum --check "$CODE/code.sha256"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:?}" OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK" MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"
/__vartfbridge__/shared/software/Miniconda3/bin/python -u "$CODE/finemap_only.py" "$MODE" --code "$CODE"
