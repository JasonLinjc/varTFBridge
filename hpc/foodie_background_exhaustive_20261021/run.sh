#!/usr/bin/env bash
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
set -euo pipefail
RUN=/__vartfbridge__/work/varTFBridge/foodie_background_exhaustive_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
if [[ "$1" == "score-array" ]]; then
    TRAITS=(MCH MCV RBCDW)
    TASK_ID=${SLURM_ARRAY_TASK_ID:?}
    exec "$PYTHON" expand_foodie_site_background.py score --trait "${TRAITS[$((TASK_ID / 32))]}" --shard "$((TASK_ID % 32))"
fi
exec "$PYTHON" expand_foodie_site_background.py "$@"
