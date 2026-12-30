#!/usr/bin/env bash
set -euo pipefail
RUN=${1:?run root}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN"
sha256sum --check metadata/collector.sha256
/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python \
    workflow/collect_dnase4_ai.py --run "$RUN"
