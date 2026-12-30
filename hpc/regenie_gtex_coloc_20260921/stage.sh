#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?}
STAGE=${2:?}
PYTHON=/__vartfbridge__/shared/software/Miniconda3/bin/python
RSCRIPT=/__vartfbridge__/shared/software/Miniconda3/bin/Rscript
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$ROOT"
case "$STAGE" in
    fetch) "$PYTHON" workflow/prepare.py fetch --root "$ROOT" ;;
    extract)
        TRAITS=(HC HLDRC HLSRP HP IRF MCH MCHC MCV MRV MSCV RBC RBCDW RC RP)
        "$PYTHON" workflow/prepare.py extract --root "$ROOT" --trait "${TRAITS[${SLURM_ARRAY_TASK_ID:?}]}"
        ;;
    analyze)
        TRAITS=(HC HLDRC HLSRP HP IRF MCH MCHC MCV MRV MSCV RBC RBCDW RC RP)
        "$RSCRIPT" workflow/coloc.R "$ROOT" "${TRAITS[${SLURM_ARRAY_TASK_ID:?}]}"
        ;;
    collect) "$PYTHON" workflow/collect.py --root "$ROOT" ;;
    *) exit 2 ;;
esac
