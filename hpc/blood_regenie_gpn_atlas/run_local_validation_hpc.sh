#!/usr/bin/env bash
set -euo pipefail
TASK_ROOT="$1"
PYTHON=/__vartfbridge__/conda/envs/alphagenome_env/bin/python
export OMP_NUM_THREADS=4
export MKL_NUM_THREADS=4
"$PYTHON" -u "$TASK_ROOT/validate_local_alphagenome.py" local \
    --output "$TASK_ROOT" \
    --fasta /__vartfbridge__/models/epinformer/data/reference/hg38/hg38.fa \
    --checkpoint /__vartfbridge__/models/chorus/downloads/alphagenome_pt/model_all_folds.safetensors \
    --track-metadata /__vartfbridge__/models/chorus/chorus/oracles/alphagenome_source/alphagenome_tracks.json
