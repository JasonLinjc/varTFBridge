#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?}
case "${SLURM_ARRAY_TASK_ID:?}" in
    0) BUILD=hg19 ;;
    1) BUILD=hg38 ;;
    *) exit 2 ;;
esac
THREADS=${SLURM_CPUS_PER_TASK:?}
[[ "$THREADS" == 64 ]]
[[ -s "$ROOT/status/harmonized_qc.complete" ]]
[[ ! -e "$ROOT/results/MCH_${BUILD}.parRes" && ! -e "$ROOT/status/${BUILD}.complete" ]]
cd "$ROOT"
sha256sum --check "$ROOT/qc/shared_imputed.sha256"
sha256sum --check "$ROOT/run_metadata/workflow.sha256"
export OMP_NUM_THREADS="$THREADS" OMP_THREAD_LIMIT="$THREADS" OMP_DYNAMIC=FALSE
export OMP_MAX_ACTIVE_LEVELS=2 OMP_PROC_BIND=spread,close OMP_PLACES=cores
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
unset GOMP_CPU_AFFINITY KMP_AFFINITY OMP_NESTED
gcc -O2 -fopenmp "$ROOT/workflow/openmp_probe.c" -o "$ROOT/qc/openmp_probe_${BUILD}"
SRUN=/__vartfbridge__/slurm/srun
"$SRUN" --ntasks=1 --cpus-per-task="$THREADS" --cpu-bind=cores --distribution=block:block \
    "$ROOT/qc/openmp_probe_${BUILD}" "$THREADS"
"$SRUN" --ntasks=1 --cpus-per-task="$THREADS" --cpu-bind=cores --distribution=block:block \
    /__vartfbridge__/shared/software/Miniconda3/bin/python "$ROOT/workflow/monitor_exec.py" \
    --min-cpus "$THREADS" --log "$ROOT/qc/runtime_${BUILD}.jsonl" -- \
    /__vartfbridge__/shared/software/GCTB/2.5.4/gctb --gwfm RC \
    --ldm-eigen "$ROOT/references/$BUILD" --gwas-summary "$ROOT/imputed/MCH.imputed.ma" \
    --annot /__vartfbridge__/shared/databases/GCTB/hg19/annot_bolt_clean.txt \
    --gene-map /__vartfbridge__/shared/databases/GCTB/gene_map_hg38_hg19.txt \
    --genome-build "$BUILD" --seed 20260908 --chain-length 3000 --burn-in 1000 \
    --thread "$THREADS" --out "$ROOT/results/MCH_${BUILD}"
[[ -s "$ROOT/results/MCH_${BUILD}.snpRes" && -s "$ROOT/results/MCH_${BUILD}.lcsRes" ]]
date -u +%Y-%m-%dT%H:%M:%SZ > "$ROOT/status/${BUILD}.complete"
