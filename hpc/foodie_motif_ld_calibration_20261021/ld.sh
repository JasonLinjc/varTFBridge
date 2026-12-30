#!/bin/bash
#SBATCH --job-name=motif_actual_ld
#SBATCH --partition=cpu2
#SBATCH --array=0-2%3
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/__vartfbridge__/work/varTFBridge/foodie_motif_ld_calibration_20261021/logs/ld_%A_%a.log
set -euo pipefail
ROOT=/__vartfbridge__/work/varTFBridge/foodie_motif_ld_calibration_20261021
OLD=/__vartfbridge__/work/varTFBridge/foodie_motif_perturbation_pilot_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
TRAITS=(MCH MCV RBCDW)
TRAIT="${TRAITS[$SLURM_ARRAY_TASK_ID]}"
export OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8
"$PYTHON" "$ROOT/code/build_motif_ld_units.py" --trait "$TRAIT" \
  --targets "$OLD/results/$TRAIT/targets.tsv.gz" \
  --manifest "/__vartfbridge__/work/erythroid14_regenie_clump_finemap_hg38_20260919/traits/$TRAIT/manifests/all_loci.tsv" \
  --out "$ROOT/ld/$TRAIT"
