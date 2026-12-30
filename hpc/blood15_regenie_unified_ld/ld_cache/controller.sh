#!/usr/bin/env bash
set -euo pipefail
root=${1:?}
cd "$root/ld_cache_20261115"
sha256sum --quiet -c SHA256SUMS
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec /__vartfbridge__/shared/software/Miniconda3/bin/python -u resume.py "$root"
