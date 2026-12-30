#!/bin/bash
#SBATCH --job-name=motif_spatial_null
#SBATCH --partition=cpu2
#SBATCH --array=0-2%3
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=/__vartfbridge__/work/varTFBridge/foodie_motif_ld_calibration_20261021/logs/null_%A_%a.log
set -euo pipefail
ROOT=/__vartfbridge__/work/varTFBridge/foodie_motif_ld_calibration_20261021
OLD=/__vartfbridge__/work/varTFBridge/foodie_motif_perturbation_pilot_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
TRAITS=(MCH MCV RBCDW)
TRAIT="${TRAITS[$SLURM_ARRAY_TASK_ID]}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$PYTHON" "$ROOT/code/calibrate_motif_spatial_null.py" --trait "$TRAIT" \
  --pilot "$OLD" --source /__vartfbridge__/work/varTFBridge/foodie_three_cell_20261020 \
  --ld "$ROOT/ld/$TRAIT" --out "$ROOT/null/$TRAIT"
