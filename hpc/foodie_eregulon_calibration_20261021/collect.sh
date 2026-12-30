#!/usr/bin/env bash
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=04:00:00
set -euo pipefail
RUN=/__vartfbridge__/work/varTFBridge/foodie_eregulon_calibration_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
"$PYTHON" collect_foodie_eregulon_calibration.py
