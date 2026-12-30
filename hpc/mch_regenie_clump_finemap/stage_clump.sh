#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?}
STAGE=${2:?}
PYTHON=/__vartfbridge__/shared/software/Miniconda3/bin/python
cd "$ROOT"
sha256sum --check "$ROOT/run_metadata/workflow.sha256"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
if [[ "$STAGE" == chromosome ]]; then
    "$PYTHON" "$ROOT/workflow/clump_mch.py" "$STAGE" --root "$ROOT" --chrom "${SLURM_ARRAY_TASK_ID:?}"
else
    "$PYTHON" "$ROOT/workflow/clump_mch.py" "$STAGE" --root "$ROOT"
fi
