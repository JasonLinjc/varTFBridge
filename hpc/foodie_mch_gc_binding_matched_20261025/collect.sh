#!/usr/bin/env bash
#SBATCH --job-name=mch_matched_collect
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
set -euo pipefail
RUN=/__vartfbridge__/work/varTFBridge/foodie_mch_gc_binding_matched_20261025
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
"$PYTHON" collect_mch_gc_binding_matched.py --run "$RUN"
