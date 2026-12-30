#!/usr/bin/env bash
#SBATCH --job-name=mch_allqc_ld
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
set -euo pipefail
RUN=/__vartfbridge__/work/varTFBridge/foodie_mch_allqc_ld_calibration_20261025
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
"$PYTHON" tests/test_mch_allqc_enrichment.py
"$PYTHON" prepare_mch_allqc_ld.py --run "$RUN"
