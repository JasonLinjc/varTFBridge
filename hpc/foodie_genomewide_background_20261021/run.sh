#!/usr/bin/env bash
#SBATCH --partition=cpu2
#SBATCH --time=12:00:00
set -euo pipefail
RUN=/__vartfbridge__/work/varTFBridge/foodie_genomewide_background_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OMP_NUM_THREADS=$OPENBLAS_NUM_THREADS
export MKL_NUM_THREADS=$OPENBLAS_NUM_THREADS
cd "$RUN/code"
sha256sum --check "$RUN/code.sha256"
STAGE=${1:?}
shift
case "$STAGE" in
  smoke)
    "$PYTHON" -m unittest discover -s tests -p test_genomewide_background.py -v
    "$PYTHON" prepare_genomewide_background.py --chrom 22
    "$PYTHON" build_genomewide_background_ld.py --chrom 22
    ;;
  prepare) exec "$PYTHON" prepare_genomewide_background.py --chrom "${SLURM_ARRAY_TASK_ID:?}" ;;
  ld) exec "$PYTHON" build_genomewide_background_ld.py --chrom "${SLURM_ARRAY_TASK_ID:?}" ;;
  annotate)
    TRAITS=(MCH MCV RBCDW)
    exec "$PYTHON" annotate_genomewide_background.py --trait "${TRAITS[${SLURM_ARRAY_TASK_ID:?}]}"
    ;;
  score) exec "$PYTHON" score_genomewide_background.py --shard "${SLURM_ARRAY_TASK_ID:?}" ;;
  collect) exec "$PYTHON" collect_genomewide_background.py ;;
  *) exit 2 ;;
esac
