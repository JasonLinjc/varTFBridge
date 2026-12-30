#!/usr/bin/env bash
set -euo pipefail
RUN=${1:?run root}
STAGE=${2:?stage}
BASE=/__vartfbridge__/work/varTFBridge
PANEL=/__vartfbridge__/work/finemap_gctb_foodie_ai_20261010/panel
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
AI_PYTHON=/__vartfbridge__/conda/envs/alphagenome_env/bin/python
OLD="$BASE/foodie_bulk_network_v1_20261021/results"
IDENTITY="$BASE/foodie_three_cell_projection_20261021/results_v2/identity"
TRAITS=(HC HP RBC MCH MCHC MCV RBCDW MSCV MRV IRF RC RP HLDRC HLSRP)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
sha256sum --check "$RUN/code.sha256"
if [[ "$STAGE" == audit ]]; then
    "$PYTHON" tests/test_bulk_foodie_network.py
    "$PYTHON" tests/test_foodie_three_cell_projection.py
    "$PYTHON" tests/test_erythroid14_projection.py
    "$PYTHON" audit_erythroid14_inputs.py \
      --base /__vartfbridge__/work --panel "$PANEL" --out "$RUN/input_audit"
    "$PYTHON" finalize_erythroid14_projection.py preserve --run "$RUN" --old "$OLD"
elif [[ "$STAGE" == project ]]; then
    TRAIT=${TRAITS[${SLURM_ARRAY_TASK_ID:?}]}
    "$PYTHON" project_foodie_three_cell_finemapping.py \
      --trait "$TRAIT" --panel "$PANEL" --identity "$IDENTITY" \
      --source "$BASE/foodie_three_cell_20261020" --out "$RUN/projection/$TRAIT"
    "$PYTHON" audit_foodie_three_cell_projection.py \
      --results "$RUN/projection" --identity "$IDENTITY" \
      --traits "$TRAIT" --out "$RUN/projection/$TRAIT/independent_audit.json"
elif [[ "$STAGE" == integrate ]]; then
    "$PYTHON" build_bulk_foodie_network.py \
      --base "$BASE" --projection "$RUN/projection" --frozen-scaffold "$OLD" \
      --out "$RUN/results" --traits "${TRAITS[@]}" --region-scope all --workers 8 \
      --fasta /__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa \
      --pfms /__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt \
      --ai "$BASE/foodie702_four_models_20260924/outputs/primary_edit_scores.tsv.gz"
    "$PYTHON" audit_bulk_foodie_network.py "$RUN/results"
    "$PYTHON" finalize_erythroid14_projection.py finalize --run "$RUN" --old "$OLD"
    "$AI_PYTHON" inventory_erythroid14_ai.py --run "$RUN" --base "$BASE"
else
    printf 'Unsupported stage: %s\n' "$STAGE" >&2
    exit 2
fi
