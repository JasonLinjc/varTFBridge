#!/usr/bin/env bash
set -euo pipefail
RUN=${1:?run folder}
STAGE=${2:?stage}
PYTHON=/flash/__vartfbridge__/conda/envs/jc_py311/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
if [[ "$STAGE" == project ]]; then
    sha256sum --check "$RUN/project_code.sha256"
    TRAITS=(HC HP RBC MCH MCHC MCV RBCDW MSCV MRV IRF RC RP HLDRC HLSRP)
    "$PYTHON" compare_foodie_dnase.py project --run "$RUN" --trait "${TRAITS[${SLURM_ARRAY_TASK_ID:?}]}"
elif [[ "$STAGE" == collect ]]; then
    sha256sum --check "$RUN/project_code.sha256"
    "$PYTHON" compare_foodie_dnase.py collect --run "$RUN"
elif [[ "$STAGE" == chains ]]; then
    bash "$RUN/code/run_chains.sh" "$RUN"
else
    echo "Unknown stage: $STAGE" >&2
    exit 2
fi
