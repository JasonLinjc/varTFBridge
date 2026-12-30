#!/usr/bin/env bash
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=04:00:00
set -euo pipefail
RUN=/__vartfbridge__/work/varTFBridge/foodie_crosslocus_background_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
STAGE=$1
shift
if [[ "$STAGE" == "score-array" ]]; then
    TRAITS=(MCH MCV RBCDW)
    TASK_ID=${SLURM_ARRAY_TASK_ID:?}
    exec "$PYTHON" run_crosslocus_background.py --trait "${TRAITS[$((TASK_ID / 32))]}" --shard "$((TASK_ID % 32))"
fi
case "$STAGE" in
    prepare) exec "$PYTHON" prepare_crosslocus_background.py "$@" ;;
    score) exec "$PYTHON" run_crosslocus_background.py "$@" ;;
    collect) exec "$PYTHON" collect_crosslocus_background.py "$@" ;;
    audit) exec "$PYTHON" audit_crosslocus_background.py "$@" ;;
    *) exit 2 ;;
esac
