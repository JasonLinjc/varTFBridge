#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?}
STAGE=${2:?}
PYTHON=/__vartfbridge__/shared/software/Miniconda3/bin/python
cd "$ROOT"
sha256sum --check "$ROOT/run_metadata/workflow.sha256"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
case "$STAGE" in
    select) "$PYTHON" "$ROOT/workflow/prepare_mch.py" select --root "$ROOT" ;;
    chromosome) "$PYTHON" "$ROOT/workflow/prepare_mch.py" chromosome --root "$ROOT" --chrom "${SLURM_ARRAY_TASK_ID:?}" ;;
    dispatch) "$PYTHON" "$ROOT/workflow/submit_mch.py" dispatch --root "$ROOT" ;;
    collect) "$PYTHON" "$ROOT/workflow/collect_mch.py" --root "$ROOT" ;;
    *) exit 2 ;;
esac
