#!/usr/bin/env bash
set -euo pipefail
RUN=${1:?run folder}
STAGE=${2:?stage}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
sha256sum --check "$RUN/code.sha256"
if [[ "$STAGE" == extract ]]; then
    TRAITS=(HC HP RBC MCH MCHC MCV RBCDW MSCV MRV IRF RC RP HLDRC HLSRP)
    /flash/__vartfbridge__/conda/envs/jc_py311/bin/python review_dnase_peak_dual28.py \
        extract --run "$RUN" --trait "${TRAITS[${SLURM_ARRAY_TASK_ID:?}]}"
elif [[ "$STAGE" == review ]]; then
    /flash/__vartfbridge__/conda/envs/epinformer_env/bin/python review_dnase_peak_dual28.py review --run "$RUN"
else
    echo "Unknown stage $STAGE" >&2
    exit 2
fi
