#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?}
export OPENBLAS_NUM_THREADS=1
PYTHON=/__vartfbridge__/shared/software/Miniconda3/bin/python
"$PYTHON" "$ROOT/workflow/compare.py" --root "$ROOT"
"$PYTHON" "$ROOT/workflow/export_hg38_forward.py" --root "$ROOT"
