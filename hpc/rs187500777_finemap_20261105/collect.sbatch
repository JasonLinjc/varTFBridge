#!/bin/bash
#SBATCH --job-name=hk1_collect
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/__vartfbridge__/work/varTFBridge/rs187500777_finemap_20261105/logs/collect_%A_%a.out
#SBATCH --error=/__vartfbridge__/work/varTFBridge/rs187500777_finemap_20261105/logs/collect_%A_%a.err
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python /__vartfbridge__/work/varTFBridge/rs187500777_finemap_20261105/code/workflow.py collect --root /__vartfbridge__/work/varTFBridge/rs187500777_finemap_20261105
