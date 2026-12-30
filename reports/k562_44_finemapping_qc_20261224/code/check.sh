#!/bin/bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
exec /__vartfbridge__/shared/software/Miniconda3/bin/python "code/$1.py" "$SLURM_ARRAY_TASK_ID"
