#!/usr/bin/env bash
set -euo pipefail
RUN=${1:?}
BASE=/__vartfbridge__/work/varTFBridge
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
AI_PYTHON=/__vartfbridge__/conda/envs/alphagenome_env/bin/python
OLD="$BASE/foodie_bulk_network_v1_20261021/results"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum --check "$RUN/code.sha256"
sha256sum --check "$RUN/code_ai_v2.sha256"
cd "$RUN/code"
"$PYTHON" build_bulk_foodie_network.py \
  --base "$BASE" --projection "$RUN/projection" --frozen-scaffold "$OLD" \
  --out "$RUN/results" --traits HC HP RBC MCH MCHC MCV RBCDW MSCV MRV IRF RC RP HLDRC HLSRP \
  --region-scope all --workers 8 \
  --fasta /__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa \
  --pfms /__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt \
  --ai "$BASE/foodie702_four_models_20260924/outputs/primary_edit_scores.tsv.gz"
"$PYTHON" audit_bulk_foodie_network.py "$RUN/results"
"$PYTHON" finalize_erythroid14_projection.py finalize --run "$RUN" --old "$OLD"
"$AI_PYTHON" "$RUN/code_ai_v2/inventory_erythroid14_ai.py" --run "$RUN" --base "$BASE"
