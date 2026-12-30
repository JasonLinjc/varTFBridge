#!/usr/bin/env bash
set -euo pipefail
ROOT=$1
GCTB=/__vartfbridge__/shared/software/GCTB/2.5.4/gctb
THREADS=${SLURM_CPUS_PER_TASK:-8}
# Bound block-level concurrency and avoid nested BLAS thread pools.
export OMP_NUM_THREADS="$THREADS"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_MAX_ACTIVE_LEVELS=1
[[ -s "$ROOT/status/prepared.complete" ]]
[[ ! -e "$ROOT/imputed/MCH.imputed.ma" ]]
cd "$ROOT"
sha256sum --check "$ROOT/qc/input_ma.sha256"
printf 'Imputation resources: threads=%s memory_mb=%s\n' "$THREADS" "${SLURM_MEM_PER_NODE:-unknown}"
"$GCTB" --ldm-eigen "$ROOT/references/hg19" \
    --gwas-summary "$ROOT/input_ma/MCH.gwas.ma" --impute-summary \
    --thread "$THREADS" --seed 20260908 \
    --out "$ROOT/imputed/MCH"
[[ -s "$ROOT/imputed/MCH.imputed.ma" ]]
sha256sum "$ROOT/imputed/MCH.imputed.ma" > "$ROOT/qc/shared_imputed.sha256"
date -u +%Y-%m-%dT%H:%M:%SZ > "$ROOT/status/imputed.complete"
