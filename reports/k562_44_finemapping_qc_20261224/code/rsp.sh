#!/bin/bash
set -euo pipefail
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK PYTHONDONTWRITEBYTECODE=1
exec /__vartfbridge__/shared/software/Miniconda3/bin/python code/rsp_control.py "$SLURM_ARRAY_TASK_ID"
