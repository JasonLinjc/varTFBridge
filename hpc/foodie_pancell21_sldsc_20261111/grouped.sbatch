#!/usr/bin/env bash
set -euo pipefail
cd "$1"
batch="$2"
begin=$((SLURM_ARRAY_TASK_ID * 4))
failed=0
for ((i=begin; i<begin+4 && i<1000; i++)); do
    # The pilot owns index 73 of batch_01.
    [[ "$i" != 73 ]] || continue
    if ! SLURM_ARRAY_TASK_ID="$i" bash regression.sbatch "$PWD" "$batch"; then
        failed=1
    fi
done
exit "$failed"
