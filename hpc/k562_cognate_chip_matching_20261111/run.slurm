#!/usr/bin/env bash
set -euo pipefail
cd "$1"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
panel=(GATA1 GATA2 E2F6 E2F8 TFDP1 JUN CTCF)
tf="${panel[SLURM_ARRAY_TASK_ID]}"
/__vartfbridge__/conda/envs/ires_hydra/bin/python ./run.py "$PWD" "$tf" "${@:2}"
