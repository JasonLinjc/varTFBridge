#!/usr/bin/env bash
set -euo pipefail
RUN=${1:?run root}
MODEL=${2:?model}
export CUDA_VISIBLE_DEVICES=-1
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
cd "$RUN"
sha256sum --check metadata/scorer.sha256
bash workflow/run.sh "$RUN" "$MODEL"
