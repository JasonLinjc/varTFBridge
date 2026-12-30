#!/usr/bin/env bash
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=01:00:00
set -euo pipefail
RUN=/__vartfbridge__/work/varTFBridge/foodie_eregulon_calibration_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
"$PYTHON" tests/test_eregulon_calibration.py
"$PYTHON" tests/test_bulk_foodie_network.py
"$PYTHON" prepare_foodie_eregulon_calibration.py "$1"
