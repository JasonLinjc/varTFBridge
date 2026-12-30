#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?}
sha256sum --check "$ROOT/code.sha256"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
export OPENBLAS_NUM_THREADS=$OMP_NUM_THREADS
export MKL_NUM_THREADS=$OMP_NUM_THREADS
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
"$PYTHON" "$ROOT/code/test_design.py"
"$PYTHON" -u "$ROOT/code/diagnose_nfat_background_design.py" --output "$ROOT/results"
