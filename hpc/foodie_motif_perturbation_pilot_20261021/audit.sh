#!/bin/bash
#SBATCH --job-name=motif_pilot_audit
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/__vartfbridge__/work/varTFBridge/foodie_motif_perturbation_pilot_20261021/logs/audit_%j.log
set -euo pipefail
ROOT=/__vartfbridge__/work/varTFBridge/foodie_motif_perturbation_pilot_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$PYTHON" "$ROOT/code/audit_motif_perturbation_pilot.py" --root "$ROOT"
