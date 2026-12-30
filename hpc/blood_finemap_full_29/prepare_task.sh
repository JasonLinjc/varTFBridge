#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$1
OUTPUT_ROOT=$2
TRAITS=$3
python3 "$SCRIPT_DIR/prepare.py" trait --root "$OUTPUT_ROOT" \
    --traits "$TRAITS" --task-id "${SLURM_ARRAY_TASK_ID:?}"
