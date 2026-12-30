#!/usr/bin/env bash
set -euo pipefail
ROOT=$1
case "${SLURM_ARRAY_TASK_ID:?}" in
    0) BUILD=hg19 ;;
    1) BUILD=hg38 ;;
    *) echo 'Invalid pilot array index' >&2; exit 2 ;;
esac
GCTB=/__vartfbridge__/shared/software/GCTB/2.5.4/gctb
[[ -s "$ROOT/status/imputed.complete" ]]
[[ ! -e "$ROOT/results/MCH_${BUILD}.snpRes" ]]
sha256sum --check "$ROOT/qc/shared_imputed.sha256"
"$GCTB" --gwfm RC --ldm-eigen "$ROOT/references/$BUILD" \
    --gwas-summary "$ROOT/imputed/MCH.imputed.ma" \
    --annot /__vartfbridge__/shared/databases/GCTB/hg19/annot_bolt_clean.txt \
    --gene-map /__vartfbridge__/shared/databases/GCTB/gene_map_hg38_hg19.txt \
    --genome-build "$BUILD" --seed 20260908 --chain-length 3000 --burn-in 1000 \
    --thread "${SLURM_CPUS_PER_TASK:-32}" --out "$ROOT/results/MCH_${BUILD}"
[[ -s "$ROOT/results/MCH_${BUILD}.snpRes" && -s "$ROOT/results/MCH_${BUILD}.lcsRes" ]]
date -u +%Y-%m-%dT%H:%M:%SZ > "$ROOT/status/${BUILD}.complete"
