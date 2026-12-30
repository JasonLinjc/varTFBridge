#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum --check "$ROOT/qc/shared_imputed.sha256"
/__vartfbridge__/shared/software/Miniconda3/bin/python "$ROOT/workflow/post_imputation_qc.py" --root "$ROOT"
