#!/bin/bash
#SBATCH --job-name=motif_pilot
#SBATCH --partition=cpu2
#SBATCH --array=0-2%3
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --output=/__vartfbridge__/work/varTFBridge/foodie_motif_perturbation_pilot_20261021/logs/%A_%a.log
set -euo pipefail
ROOT=/__vartfbridge__/work/varTFBridge/foodie_motif_perturbation_pilot_20261021
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
TRAITS=(MCH MCV RBCDW)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
test -f "$ROOT/resources/receipt.json"
"$PYTHON" "$ROOT/code/run_motif_perturbation_pilot.py" \
  --trait "${TRAITS[$SLURM_ARRAY_TASK_ID]}" \
  --panel /__vartfbridge__/work/finemap_gctb_foodie_ai_20261010/panel \
  --source /__vartfbridge__/work/varTFBridge/foodie_three_cell_20261020 \
  --resources "$ROOT/resources" \
  --pfms /__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_jaspar.txt \
  --fasta /__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa \
  --out "$ROOT/results/${TRAITS[$SLURM_ARRAY_TASK_ID]}"
