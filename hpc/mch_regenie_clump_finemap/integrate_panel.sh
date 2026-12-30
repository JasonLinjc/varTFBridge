#!/usr/bin/env bash
set -euo pipefail
CODE=${1:?}
TRAITS=(HC HLDRC HLSRP HP IRF MCH MCHC MCV MRV MSCV RBC RBCDW RC RP)
TRAIT=${TRAITS[${SLURM_ARRAY_TASK_ID:?}]}
bash "$CODE/integrate_finemap_gctb.sh" "$CODE" "$TRAIT" "$CODE/traits/$TRAIT"
