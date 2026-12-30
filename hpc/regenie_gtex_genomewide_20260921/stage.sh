#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?}
STAGE=${2:?}
PYTHON=/__vartfbridge__/shared/software/Miniconda3/bin/python
RSCRIPT=/__vartfbridge__/shared/software/Miniconda3/bin/Rscript
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export POLARS_MAX_THREADS=${SLURM_CPUS_PER_TASK:-2}
cd "$ROOT"
case "$STAGE" in
    gwas)
        TRAITS=(HC HLDRC HLSRP HP IRF MCH MCHC MCV MRV MSCV RBC RBCDW RC RP)
        "$PYTHON" workflow/prepare.py gwas --root "$ROOT" --trait "${TRAITS[${SLURM_ARRAY_TASK_ID:?}]}"
        ;;
    eqtl)
        test -f "$ROOT/validation/collection_validation.json"
        ROW=$(awk -F '\t' -v n="${SLURM_ARRAY_TASK_ID:?}" 'NR==n+2 {print}' metadata/eqtl_tasks.tsv)
        IFS=$'\t' read -r TASK TISSUE CHROM <<< "$ROW"
        "$PYTHON" workflow/prepare.py eqtl --root "$ROOT" --tissue "$TISSUE" --chrom "$CHROM"
        ;;
    priority|background)
        test -f "$ROOT/validation/collection_validation.json"
        "$RSCRIPT" workflow/coloc.R "$ROOT" "${SLURM_ARRAY_TASK_ID:?}" "$STAGE"
        ;;
    collect_priority) "$PYTHON" workflow/collect.py --root "$ROOT" --phase priority ;;
    collect_all) "$PYTHON" workflow/collect.py --root "$ROOT" --phase all ;;
    *) exit 2 ;;
esac
