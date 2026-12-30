#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?}
MODE=${2:?}
sha256sum --check "$ROOT/code.sha256"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
export OPENBLAS_NUM_THREADS=$OMP_NUM_THREADS
export MKL_NUM_THREADS=$OMP_NUM_THREADS
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
if [[ "$MODE" == baseline ]]; then
    "$PYTHON" -u "$ROOT/code/compare_nfat_low_pip_backgrounds.py" --output "$ROOT/baseline"
elif [[ "$MODE" == supplemented ]]; then
    "$PYTHON" -u "$ROOT/code/compare_nfat_low_pip_backgrounds.py" --output "$ROOT/with_finemap_supplement" --include-supplement
else
    exit 2
fi
