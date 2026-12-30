#!/usr/bin/env bash
set -euo pipefail
: "${RUN_DIR:?}"
: "${BASE:?}"
source /flash/__vartfbridge__/conda/etc/profile.d/conda.sh
conda activate cbpn_tf
export PYTHONNOUSERSITE=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export TF_NUM_INTRAOP_THREADS="$OMP_NUM_THREADS"
export TF_NUM_INTEROP_THREADS=2
export TF_FORCE_GPU_ALLOW_GROWTH=true
i="$(printf '%02d' "$SLURM_ARRAY_TASK_ID")"
prefix="$RUN_DIR/shards/contrib.$i"
[[ ! -e "$prefix.profile_scores.h5" ]] || { echo 'Existing shard output: stop' >&2; exit 1; }
python -c 'import tensorflow as tf; g=tf.config.list_physical_devices("GPU"); print(g); assert g, "GPU unavailable"'
chrombpnet contribs_bw -m "$BASE/models/chrombpnet_nobias.h5" \
    -r "$RUN_DIR/shards/peaks.$i" \
    -g /__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa \
    -c /__vartfbridge__/shared/databases/golden_path_hg38/hg38.chrom.sizes \
    -pc profile -op "$prefix"
test -s "$prefix.profile_scores.h5"
test -s "$prefix.interpreted_regions.bed"
