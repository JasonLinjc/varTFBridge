#!/usr/bin/env bash
set -euo pipefail
python3 "$1/prepare_ma.py" prepare --output-root "$2" --task-id "${SLURM_ARRAY_TASK_ID:?}"
