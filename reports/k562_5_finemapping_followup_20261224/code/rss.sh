#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=24 MKL_NUM_THREADS=24 OMP_NUM_THREADS=24
/__vartfbridge__/shared/software/Miniconda3/bin/python code/rss.py "$SLURM_ARRAY_TASK_ID"
