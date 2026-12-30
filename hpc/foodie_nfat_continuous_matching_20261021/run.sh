#!/usr/bin/env bash
#SBATCH --job-name=nfat_continuous_holdout
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
set -euo pipefail
RUN=/__vartfbridge__/work/varTFBridge/foodie_nfat_continuous_matching_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
cd "$RUN/code"
sha256sum --check "$RUN/code.sha256"
"$PYTHON" -m unittest discover -s tests -v
exec "$PYTHON" run_nfat_continuous_matching.py --output "$RUN/results"
