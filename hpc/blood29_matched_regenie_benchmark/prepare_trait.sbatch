#!/usr/bin/env bash
set -euo pipefail
root=${1:?run root}
manifest="$root/run_metadata/traits.tsv"
index=${SLURM_ARRAY_TASK_ID:?}
line=$(awk -F '\t' -v i="$index" 'NR>1 && $1==i {print; found=1; exit} END {if (!found) exit 1}' "$manifest")
IFS=$'\t' read -r task trait source <<< "$line"
python3 "$root/workflow/prepare_bolt_trait.py" --trait "$trait" --harmonized "$source" --root "$root"
