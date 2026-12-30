#!/usr/bin/env bash
#SBATCH --job-name=mch_allqc_prep
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
set -euo pipefail
RUN=/__vartfbridge__/work/varTFBridge/foodie_mch_enrichment_allqc_20261025
BASE=/__vartfbridge__/work/varTFBridge
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN/code"
"$PYTHON" tests/test_mch_allqc_enrichment.py
"$PYTHON" prepare_mch_allqc_enrichment.py \
  --panel /__vartfbridge__/work/finemap_gctb_foodie_ai_20261010/panel/traits/MCH \
  --base "$BASE/foodie_eregulon_calibration_20261021/base" \
  --ld "$BASE/foodie_motif_ld_calibration_20261021/ld/MCH/unit_membership.tsv" \
  --pfms /__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt \
  --fasta /__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa \
  --out "$RUN/preparation"
