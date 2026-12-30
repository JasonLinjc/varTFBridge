#!/usr/bin/env bash
set -euo pipefail
cd "$1"
shard="$(printf '%02d' "$SLURM_ARRAY_TASK_ID")"
meme=/__vartfbridge__/shared/TFBS_calling_benchmarking/docker_images/biotools_docker.sif
fimo=(/usr/bin/singularity exec --cleanenv --bind /__vartfbridge__/mount:/__vartfbridge__/mount "$meme" fimo)
"${fimo[@]}" --version
"${fimo[@]}" --text --thresh 1e-4 "$PWD/input/motifs.meme" "$PWD/scan/$shard.fa" > "$PWD/scan/$shard.tsv.part"
test -s "$PWD/scan/$shard.tsv.part"
mv "$PWD/scan/$shard.tsv.part" "$PWD/scan/$shard.tsv"
