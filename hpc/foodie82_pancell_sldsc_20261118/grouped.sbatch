#!/usr/bin/env bash
set -euo pipefail
root=${1:?}
batch=${2:?}
total=$(($(wc -l < "$batch")-1))
begin=$((SLURM_ARRAY_TASK_ID*10))
failed=0
for ((i=begin;i<begin+10 && i<total;i++)); do
    if ! SLURM_ARRAY_TASK_ID="$i" bash "$root/regression.sbatch" "$root" "$batch"; then
        failed=1
    fi
done
exit "$failed"
