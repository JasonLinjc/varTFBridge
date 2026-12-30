#!/usr/bin/env bash
#SBATCH --job-name=nfat_chain_calibration
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:45:00
set -euo pipefail
RUN=/__vartfbridge__/work/varTFBridge/foodie_nfat_integration_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
cd "$RUN/code"
sha256sum --check "$RUN/code.sha256"
"$PYTHON" -m unittest discover -s tests -p test_nfat_chain_calibration.py -v
"$PYTHON" -m unittest discover -s tests -p test_nfatc3_pilot_backgrounds.py -v
exec "$PYTHON" integrate_nfat_chain_calibration.py \
    --output "$RUN/results" --evidence "$RUN/evidence"
