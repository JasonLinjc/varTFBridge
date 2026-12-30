#!/usr/bin/env bash
set -euo pipefail
RUN=${1:?run folder}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
sha256sum --check "$RUN/audit_code.sha256"
/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python \
    audit_foodie_dnase_comparison.py --run "$RUN"
