#!/usr/bin/env bash
#SBATCH --job-name=foodie_bulk_v1
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=01:00:00
set -euo pipefail
BASE=/__vartfbridge__/work/varTFBridge
RUN="$BASE/foodie_bulk_network_v1_20261021"
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
"$PYTHON" tests/test_bulk_foodie_network.py
"$PYTHON" build_bulk_foodie_network.py \
  --base "$BASE" --out "$RUN/results" --workers 4 \
  --fasta /__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa \
  --pfms /__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt \
  --ai "$BASE/foodie702_four_models_20260924/outputs/primary_edit_scores.tsv.gz"
"$PYTHON" audit_bulk_foodie_network.py "$RUN/results"
