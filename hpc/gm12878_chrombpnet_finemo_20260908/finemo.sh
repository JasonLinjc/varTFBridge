#!/usr/bin/env bash
set -euo pipefail
: "${RUN_DIR:?}"
: "${BASE:?}"
: "${WORKFLOW_DIR:?}"
source /flash/__vartfbridge__/conda/etc/profile.d/conda.sh
conda activate finemo
export PYTHONNOUSERSITE=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
python -c 'import torch; print(torch.__version__, torch.cuda.is_available()); assert torch.cuda.is_available(), "GPU unavailable"'
python "$WORKFLOW_DIR/merge_contribs.py" --run-dir "$RUN_DIR" --shards 10
finemo extract-regions-chrombpnet-h5 -c "$RUN_DIR/full_peaks.profile_scores.h5" \
    -p "$RUN_DIR/full_peaks.interpreted_regions.bed" -w 1000 -o "$RUN_DIR/regions.allpeaks.npz"
motifs="$BASE/auxiliary/interpret_subsample/modisco_results_profile_scores.h5"
finemo call-hits -r "$RUN_DIR/regions.allpeaks.npz" -m "$motifs" \
    -t 0.3 -l 0.7 -b 2000 -o "$RUN_DIR/hits.allpeaks"
test -s "$RUN_DIR/hits.allpeaks/hits.bed"
test -s "$RUN_DIR/hits.allpeaks/hits_unique.tsv"
finemo report -r "$RUN_DIR/regions.allpeaks.npz" -H "$RUN_DIR/hits.allpeaks" \
    -m "$motifs" -n -o "$RUN_DIR/report.allpeaks"
python "$WORKFLOW_DIR/validate_hits.py" --run-dir "$RUN_DIR"
touch "$RUN_DIR/completed.ok"
