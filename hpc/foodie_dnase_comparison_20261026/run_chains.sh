#!/usr/bin/env bash
set -euo pipefail
RUN=${1:?run folder}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
sha256sum --check "$RUN/chains_code.sha256"
/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python \
    compare_foodie_dnase_chains.py --run "$RUN" --workers "${SLURM_CPUS_PER_TASK:-8}"
