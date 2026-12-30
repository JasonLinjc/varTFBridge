#!/usr/bin/env bash
set -euo pipefail
CODE=${1:?}
ROOT=${2:?}
STAGE=${3:?}
sha256sum --check "$ROOT/launcher.sha256"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:?}" OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"
if [[ "$STAGE" == run ]]; then
    /__vartfbridge__/shared/software/Miniconda3/bin/python -u "$CODE/oversized_joint.py" run --root "$ROOT" --index "${SLURM_ARRAY_TASK_ID:?}"
else
    /__vartfbridge__/shared/software/Miniconda3/bin/python -u "$CODE/oversized_joint.py" collect --root "$ROOT"
fi
