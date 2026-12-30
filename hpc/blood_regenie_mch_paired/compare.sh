#!/usr/bin/env bash
set -euo pipefail
ROOT=$1
export OPENBLAS_NUM_THREADS=1
/__vartfbridge__/shared/software/Miniconda3/bin/python "$ROOT/workflow/compare.py" --root "$ROOT"
