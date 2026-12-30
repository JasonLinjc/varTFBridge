#!/usr/bin/env bash
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
set -euo pipefail
RUN=/__vartfbridge__/work/varTFBridge/foodie_background_exhaustive_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
exec "$PYTHON" audit_exhaustive_foodie_background.py
