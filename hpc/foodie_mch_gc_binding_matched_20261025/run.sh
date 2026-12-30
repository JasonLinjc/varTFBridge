#!/usr/bin/env bash
#SBATCH --job-name=mch_gc_binding
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=1-00:00:00
set -euo pipefail
RUN=/__vartfbridge__/work/varTFBridge/foodie_mch_gc_binding_matched_20261025
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
"$PYTHON" tests/test_mch_gc_binding_matched.py
if [[ "${1:-}" == "pilot" ]]; then
  "$PYTHON" run_mch_gc_binding_matched.py --run "$RUN/pilot" --programs 64 111 132 142
else
  "$PYTHON" run_mch_gc_binding_matched.py --run "$RUN" --shard "$SLURM_ARRAY_TASK_ID"
fi
