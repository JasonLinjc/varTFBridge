#!/bin/bash
#SBATCH --job-name=foodie_trait_projection
#SBATCH --partition=cpu2
#SBATCH --array=0-2
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=02:00:00
set -euo pipefail
ROOT=/__vartfbridge__/work/varTFBridge/foodie_three_cell_projection_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
TRAITS=(MCH MCV RBCDW)
TRAIT="${TRAITS[$SLURM_ARRAY_TASK_ID]}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$PYTHON" "$ROOT/code_v2/project_foodie_three_cell_finemapping.py" \
  --source /__vartfbridge__/work/varTFBridge/foodie_three_cell_20261020 \
  --identity "$ROOT/results_v2/identity" \
  --panel /__vartfbridge__/work/finemap_gctb_foodie_ai_20261010/panel \
  --trait "$TRAIT" --out "$ROOT/results_v2/$TRAIT"
