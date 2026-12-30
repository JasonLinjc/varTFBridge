#!/usr/bin/env bash
#SBATCH --partition=cpu1,cpu2
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=12:00:00
set -euo pipefail
AUDIT=${1:?}
ROOT=${2:?}
cd "$AUDIT"
sha256sum --check workflow.sha256
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:?}" OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" MKL_NUM_THREADS="$SLURM_CPUS_PER_TASK"
/__vartfbridge__/shared/software/Miniconda3/bin/python "$AUDIT/audit_chr6.py" --root "$ROOT" --out "$AUDIT/results"
