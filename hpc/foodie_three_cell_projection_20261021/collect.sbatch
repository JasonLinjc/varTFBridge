#!/bin/bash
#SBATCH --job-name=foodie_projection_collect
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
set -euo pipefail
ROOT=/__vartfbridge__/work/varTFBridge/foodie_three_cell_projection_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
"$PYTHON" "$ROOT/code_v2/collect_foodie_three_cell_projection.py" \
  --results "$ROOT/results_v2" --out "$ROOT/results_v2/comparison"
