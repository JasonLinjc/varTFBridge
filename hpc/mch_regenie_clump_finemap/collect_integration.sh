#!/usr/bin/env bash
set -euo pipefail
CODE=${1:?}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum --check "$CODE/code.sha256"
/__vartfbridge__/shared/software/Miniconda3/bin/python -u "$CODE/collect_integration.py" --root "$CODE"
