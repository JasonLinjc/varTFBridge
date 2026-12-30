#!/bin/bash
#SBATCH --job-name=foodie_tf_identity
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
set -euo pipefail
ROOT=/__vartfbridge__/work/varTFBridge/foodie_three_cell_projection_20261021
JASPAR=/__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026
/usr/bin/python3 "$ROOT/code_v2/harmonize_foodie_tf_identity.py" harmonize \
  --source /__vartfbridge__/work/varTFBridge/foodie_three_cell_20261020 \
  --references "$ROOT/references" \
  --meme "$JASPAR/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt" \
  --jaspar-db "$JASPAR/.JASPAR2026.import.sqlite3" \
  --out "$ROOT/results_v2/identity"
