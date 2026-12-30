#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?}
TASK=${SLURM_ARRAY_TASK_ID:?}
SHARD=$((TASK % 8))
MODES=(DNASE ATAC legnet)
MODE=${MODES[$((TASK / 8))]}
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
export PYTHONUNBUFFERED=1 CUDA_VISIBLE_DEVICES=-1
export PYTHONPATH="$ROOT/workflow/existing_dependencies:/__vartfbridge__/models/chorus${PYTHONPATH:+:$PYTHONPATH}"
if [[ "$MODE" == legnet ]]; then
    PYTHON=/__vartfbridge__/conda/envs/dna_composer/bin/python
else
    PYTHON=/__vartfbridge__/conda/envs/cbpn_tf/bin/python
fi
cd "$ROOT"
"$PYTHON" workflow/predict.py "$MODE" "$SHARD"
