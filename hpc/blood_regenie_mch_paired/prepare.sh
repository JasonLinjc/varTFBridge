#!/usr/bin/env bash
set -euo pipefail
ROOT=$1
SOURCE_SHA=$2
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
/__vartfbridge__/shared/software/Miniconda3/bin/python "$ROOT/workflow/prepare.py" \
    --root "$ROOT" --source-sha256 "$SOURCE_SHA" --chain "$ROOT/source/hg19ToHg38.over.chain.gz"
