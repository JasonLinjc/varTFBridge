#!/usr/bin/env bash
#SBATCH --job-name=mch_allqc_bg
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
set -euo pipefail
RUN=/__vartfbridge__/work/varTFBridge/foodie_mch_allqc_ld_calibration_20261025
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
"$PYTHON" tests/test_mch_allqc_ld_calibration.py
"$PYTHON" run_mch_allqc_calibration.py --run "$RUN" --shard "${SLURM_ARRAY_TASK_ID:-1}" "$@"
