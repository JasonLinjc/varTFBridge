#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?}
MODEL=${2:?}
shift 2
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
export PYTHONUNBUFFERED=1
cd "$ROOT"
case "$MODEL" in
  chrombpnet)
    export CUDA_VISIBLE_DEVICES=-1
    PYTHON=/__vartfbridge__/conda/envs/cbpn_tf/bin/python
    ;;
  cherimoya)
    PYTHON=/__vartfbridge__/models/dna-composer/software/cherimoya_env/bin/python
    ;;
  legnet|malinois)
    PYTHON=/__vartfbridge__/conda/envs/dna_composer/bin/python
    ;;
  *) exit 2 ;;
esac
"$PYTHON" workflow/score.py --root "$ROOT" --model "$MODEL" "$@"
