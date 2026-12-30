#!/bin/bash
#SBATCH --job-name=hk1_run
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=/__vartfbridge__/work/varTFBridge/rs187500777_finemap_20261105/logs/run_%A_%a.out
#SBATCH --error=/__vartfbridge__/work/varTFBridge/rs187500777_finemap_20261105/logs/run_%A_%a.err
#SBATCH --array=0-26%6
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
sleep "$((SLURM_ARRAY_TASK_ID % 9 + 1))"
/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python /__vartfbridge__/work/varTFBridge/rs187500777_finemap_20261105/code/workflow.py run --root /__vartfbridge__/work/varTFBridge/rs187500777_finemap_20261105 --index "$SLURM_ARRAY_TASK_ID"
