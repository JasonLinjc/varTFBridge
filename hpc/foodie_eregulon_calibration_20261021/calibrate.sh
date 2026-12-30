#!/usr/bin/env bash
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=08:00:00
set -euo pipefail
RUN=/__vartfbridge__/work/varTFBridge/foodie_eregulon_calibration_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
TRAITS=(MCH MCV RBCDW)
INDEX=${SLURM_ARRAY_TASK_ID:-0}
TRAIT=${TRAITS[$((INDEX / 32))]}
SHARD=$((INDEX % 32))
cd "$RUN/code"
"$PYTHON" run_foodie_eregulon_calibration.py --trait "$TRAIT" --shard "$SHARD" "$@"
