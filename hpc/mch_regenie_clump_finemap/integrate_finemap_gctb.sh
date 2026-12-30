#!/usr/bin/env bash
set -euo pipefail
CODE=${1:?}
TRAIT=${2:?}
OUT=${3:?}
shift 3
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum --check "$CODE/code.sha256"
/__vartfbridge__/shared/software/Miniconda3/bin/python -u "$CODE/integrate_finemap_gctb.py" --trait "$TRAIT" --out "$OUT" "$@"
