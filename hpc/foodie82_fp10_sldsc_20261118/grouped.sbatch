#!/usr/bin/env bash
set -euo pipefail
root=${1:?}
label=${2:?}
indices=$(sed -n "$((SLURM_ARRAY_TASK_ID+2))p" "$root/groups_${label}.tsv")
IFS=, read -ra tasks <<< "$indices"
failed=0
for i in "${tasks[@]}"; do
    if ! SLURM_ARRAY_TASK_ID="$i" bash "$root/regression.sbatch" "$root" "$root/tasks_${label}.tsv"; then failed=1; fi
done
exit "$failed"
