#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK" MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" PYTHONDONTWRITEBYTECODE=1
exec /__vartfbridge__/shared/software/Miniconda3/bin/python -u fit.py "$SLURM_ARRAY_TASK_ID"
