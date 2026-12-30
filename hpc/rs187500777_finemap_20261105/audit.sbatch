#!/bin/bash
#SBATCH --job-name=hk1_audit
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/__vartfbridge__/work/varTFBridge/rs187500777_finemap_20261105/logs/audit_%A_%a.out
#SBATCH --error=/__vartfbridge__/work/varTFBridge/rs187500777_finemap_20261105/logs/audit_%A_%a.err
#SBATCH --array=0-2%3
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python /__vartfbridge__/work/varTFBridge/rs187500777_finemap_20261105/code/workflow.py audit --root /__vartfbridge__/work/varTFBridge/rs187500777_finemap_20261105 --index "$SLURM_ARRAY_TASK_ID"
