#!/usr/bin/env bash
#SBATCH --job-name=foodie_hepg2_motif
#SBATCH --partition=cpu2
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=12:00:00
set -euo pipefail
: "${RUN_ROOT:?Set RUN_ROOT}"
export PYTHONUNBUFFERED=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RUN_ROOT"
sha256sum -c config/staged.sha256
sha256sum -c config/reference.sha256
PYTHON=/flash/__vartfbridge__/conda/envs/epinformer_env/bin/python
REFERENCE=/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa
MOTIFS=/__vartfbridge__/shared/TFBS_calling_benchmarking/JASPAR2026/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt
"$PYTHON" -c 'import sys,pandas,numpy,pyfaidx; print(sys.version,pandas.__version__,numpy.__version__,pyfaidx.__version__)'
bash code/fimo_container.sh --version
test ! -e results/k562_smoke
test ! -e results/HepG2_motifs
"$PYTHON" code/assign_footprint_tf_motifs.py \
    --footprints input/K562_NDR_Called_Footprints.bed --cell K562 \
    --reference "$REFERENCE" --motifs "$MOTIFS" --flank 10 \
    --p-threshold 1e-5 --ambiguity-fold 10 --jobs 4 --limit 500 \
    --fimo "$RUN_ROOT/code/fimo_container.sh" --out-dir results/k562_smoke
"$PYTHON" code/validate_foodie_motif_transfer.py --root "$RUN_ROOT" --mode smoke
"$PYTHON" code/assign_footprint_tf_motifs.py \
    --footprints input/HepG2_NDR_Called_Footprints.bed --cell HepG2 \
    --reference "$REFERENCE" --motifs "$MOTIFS" --flank 10 \
    --p-threshold 1e-5 --ambiguity-fold 10 --jobs "${SLURM_CPUS_PER_TASK:-16}" \
    --fimo "$RUN_ROOT/code/fimo_container.sh" --out-dir results/HepG2_motifs
"$PYTHON" code/validate_foodie_motif_transfer.py --root "$RUN_ROOT" --mode full
