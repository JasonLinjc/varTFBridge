#!/bin/bash
#SBATCH --job-name=motif_ld_collect
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=/__vartfbridge__/work/varTFBridge/foodie_motif_ld_calibration_20261021/logs/collect_%j.log
set -euo pipefail
ROOT=/__vartfbridge__/work/varTFBridge/foodie_motif_ld_calibration_20261021
OLD=/__vartfbridge__/work/varTFBridge/foodie_motif_perturbation_pilot_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$PYTHON" "$ROOT/code/audit_motif_perturbation_pilot.py" --root "$ROOT"
"$PYTHON" "$ROOT/code/collect_motif_ld_calibration.py" --root "$ROOT" --pilot "$OLD"
