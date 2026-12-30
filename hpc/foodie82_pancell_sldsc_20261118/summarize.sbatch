#!/usr/bin/env bash
set -euo pipefail
root=${1:?}
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MPLCONFIGDIR="$root/matplotlib_cache"
python3 "$root/summarize.py" "$root"
/__vartfbridge__/shared/software/Miniconda3/bin/python "$root/plot_summary.py" "$root"
touch "$root/summary_v1/executed.success"
