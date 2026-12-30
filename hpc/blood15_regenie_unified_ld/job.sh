#!/usr/bin/env bash
set -euo pipefail
root=${1:?}
stage=${2:?}
shift 2
cd "$root"
sha256sum --quiet -c workflow.sha256
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec /__vartfbridge__/shared/software/Miniconda3/bin/python -u "$root/workflow/run.py" "$root" "$stage" "$@"
