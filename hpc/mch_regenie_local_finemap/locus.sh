#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?}
MANIFEST=${2:?}
PYTHON=/__vartfbridge__/shared/software/Miniconda3/bin/python
FINEMAP=/__vartfbridge__/work/software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64
RSCRIPT=/__vartfbridge__/work/software/susieR_0.14.2/bin/Rscript
cd "$ROOT"
sha256sum --check "$ROOT/run_metadata/workflow.sha256"
ROW=$(awk -F '\t' -v i="${SLURM_ARRAY_TASK_ID:?}" 'NR==i+2 {print}' "$MANIFEST")
IFS=$'\t' read -r TASK TRAIT LOCUS CHROM START END LEAD POS P LOGP NVAR <<< "$ROW"
[[ -n "$LOCUS" && "$NVAR" -ge 2 && "$NVAR" -le 50000 ]]
LOC="$ROOT/loci/$LOCUS"
mkdir -p "$LOC/susie" "$LOC/finemap"
exec 9> "$LOC/run.lock"
flock -x 9
[[ ! -e "$LOC/ld.ld" && ! -e "$LOC/susie/fit.rds" && ! -e "$LOC/finemap/output.snp" ]]
trap 'printf "Job failed; preserve outputs for review.\n" > "$LOC/execution.failed"' ERR
THREADS=${SLURM_CPUS_PER_TASK:?}
export OMP_NUM_THREADS="$THREADS" OPENBLAS_NUM_THREADS="$THREADS" MKL_NUM_THREADS="$THREADS"
"$PYTHON" "$ROOT/workflow/ld_for_locus.py" --root "$ROOT" --locus "$LOCUS" --chrom "$CHROM"
FAILED=0
if "$FINEMAP" --sss --in-files "$LOC/finemap/master" --n-causal-snps 10 \
    --n-threads "$THREADS" --prob-cred-set 0.95 --log; then
    [[ -s "$LOC/finemap/output.snp" ]] && date -u +%FT%TZ > "$LOC/finemap/success" || FAILED=1
else FAILED=1; fi
if LD_REFERENCE_N=24986 MAX_CAUSAL=10 SUSIE_MAX_ITER=1000 \
    "$RSCRIPT" "$ROOT/workflow/run_susie.R" "$LOC/summary.tsv" "$LOC/ld.ld" "$LOC/susie"; then
    [[ -s "$LOC/susie/pip.tsv" ]] && date -u +%FT%TZ > "$LOC/susie/success" || FAILED=1
else FAILED=1; fi
if [[ "$FAILED" == 0 ]]; then
    printf 'Both methods executed; scientific QC still required.\n' > "$LOC/execution.complete"
else
    printf 'At least one method failed; preserve all outputs.\n' > "$LOC/execution.failed"
    exit 1
fi
