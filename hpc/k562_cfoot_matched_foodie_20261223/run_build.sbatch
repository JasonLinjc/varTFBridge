#!/usr/bin/env bash
set -euo pipefail
OUT=/__vartfbridge__/work/varTFBridge/k562_cfoot_matched_foodie_20261223
CFOOT=/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/cfoot_prjna1140376/results/K562
export PYTHONDONTWRITEBYTECODE=1
python3 "$OUT/build_matched_cfoot.py" --cfoot-k562 "$CFOOT" --out-dir "$OUT"
