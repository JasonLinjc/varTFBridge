#!/bin/bash
#SBATCH --job-name=motif_bg_review
#SBATCH --partition=cpu2
#SBATCH --array=0-2%3
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=/__vartfbridge__/work/varTFBridge/foodie_motif_ld_calibration_20261021/logs/review_%A_%a.log
set -euo pipefail
ROOT=/__vartfbridge__/work/varTFBridge/foodie_motif_ld_calibration_20261021
OLD=/__vartfbridge__/work/varTFBridge/foodie_motif_perturbation_pilot_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
TRAITS=(MCH MCV RBCDW)
TRAIT="${TRAITS[$SLURM_ARRAY_TASK_ID]}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$PYTHON" "$ROOT/code/review_motif_background.py" --trait "$TRAIT" --root "$ROOT" \
  --pilot "$OLD" --source /__vartfbridge__/work/varTFBridge/foodie_three_cell_20261020 \
  --out "$ROOT/review/$TRAIT"
