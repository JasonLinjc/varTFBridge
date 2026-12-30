#!/usr/bin/env bash
#SBATCH --job-name=foodie_3cell_prep
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
set -euo pipefail
: "${RUN_ROOT:?Set RUN_ROOT}"
export PYTHONUNBUFFERED=1
cd "$RUN_ROOT"
sha256sum -c config/staged.sha256
/usr/bin/python3 code/prepare_foodie_three_cell_resources.py \
    --root "$RUN_ROOT" --manifest "$RUN_ROOT/config/downloads.tsv"
