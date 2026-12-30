#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
/flash/__vartfbridge__/conda/envs/jc_py311/bin/python -u \
  /__vartfbridge__/work/varTFBridge/foodie_ota_perturbseq_20261025/code/map_ota_gene_pairs_frozen.py \
  --run /__vartfbridge__/work/varTFBridge/foodie_ota_perturbseq_20261025 \
  --stage gene-effects
