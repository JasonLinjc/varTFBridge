#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?}
cd "$ROOT"
sha256sum --check code.sha256
export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
"$PYTHON" code/test_rescreen.py
"$PYTHON" -u code/rescreen_foodie_candidate_chains.py --output "$ROOT/results"
