#!/usr/bin/env bash
set -euo pipefail
PANEL=${1:?}
STAGE=${2:?}
PYTHON=/__vartfbridge__/shared/software/Miniconda3/bin/python
GCTB=/__vartfbridge__/shared/software/GCTB/2.5.4/gctb
SRUN=/__vartfbridge__/slurm/srun
ROW=$(awk -F '\t' -v id="${SLURM_ARRAY_TASK_ID:?}" 'NR == id + 1 {print}' "$PANEL/workflow/traits.tsv")
IFS=$'\t' read -r TRAIT LABEL SOURCE SOURCE_SHA SOURCE_BYTES <<< "$ROW"
[[ -n "$TRAIT" && "$TRAIT" != MCH && "$TRAIT" =~ ^[A-Z0-9]+$ ]]
ROOT="$PANEL/traits/$TRAIT"
cd "$ROOT"
sha256sum --check "$PANEL/run_metadata/workflow.sha256"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:?}" OMP_MAX_ACTIVE_LEVELS=1
case "$STAGE" in
    prepare)
        "$PYTHON" "$PANEL/workflow/wait_source.py" --source "$PANEL/source/$SOURCE" \
            --bytes "$SOURCE_BYTES" --sha256 "$SOURCE_SHA"
        "$PYTHON" "$PANEL/workflow/prepare.py" --root "$ROOT" --trait "$TRAIT" \
            --source "$PANEL/source/$SOURCE" --source-sha256 "$SOURCE_SHA" \
            --chain "$PANEL/source/hg19ToHg38.over.chain.gz"
        ;;
    impute)
        [[ -s "$ROOT/status/prepared.complete" && ! -e "$ROOT/imputed/$TRAIT.imputed.ma" ]]
        sha256sum --check "$ROOT/qc/input_ma.sha256"
        "$GCTB" --ldm-eigen "$ROOT/references/hg38" \
            --gwas-summary "$ROOT/input_ma/$TRAIT.gwas.ma" --impute-summary \
            --thread "$SLURM_CPUS_PER_TASK" --seed 20260908 --out "$ROOT/imputed/$TRAIT"
        [[ -s "$ROOT/imputed/$TRAIT.imputed.ma" ]]
        sha256sum "$ROOT/imputed/$TRAIT.imputed.ma" > "$ROOT/qc/shared_imputed.sha256"
        date -u +%Y-%m-%dT%H:%M:%SZ > "$ROOT/status/imputed.complete"
        ;;
    qc)
        [[ -s "$ROOT/status/imputed.complete" ]]
        sha256sum --check "$ROOT/qc/shared_imputed.sha256"
        "$PYTHON" "$PANEL/workflow/post_imputation_qc.py" --root "$ROOT" --trait "$TRAIT"
        ;;
    fit)
        THREADS=$SLURM_CPUS_PER_TASK
        [[ "$THREADS" == 64 && -s "$ROOT/status/harmonized_qc.complete" ]]
        [[ ! -e "$ROOT/results/${TRAIT}_hg38.parRes" && ! -e "$ROOT/status/hg38.complete" ]]
        sha256sum --check "$ROOT/qc/shared_imputed.sha256"
        export OMP_THREAD_LIMIT="$THREADS" OMP_DYNAMIC=FALSE OMP_MAX_ACTIVE_LEVELS=2
        export OMP_PROC_BIND=spread,close OMP_PLACES=cores
        unset GOMP_CPU_AFFINITY KMP_AFFINITY OMP_NESTED
        gcc -O2 -fopenmp "$PANEL/workflow/openmp_probe.c" -o "$ROOT/qc/openmp_probe"
        "$SRUN" --ntasks=1 --cpus-per-task="$THREADS" --cpu-bind=cores --distribution=block:block \
            "$ROOT/qc/openmp_probe" "$THREADS"
        "$SRUN" --ntasks=1 --cpus-per-task="$THREADS" --cpu-bind=cores --distribution=block:block \
            "$PYTHON" "$PANEL/workflow/monitor_exec.py" --min-cpus "$THREADS" \
            --log "$ROOT/qc/runtime_hg38.jsonl" -- \
            "$GCTB" --gwfm RC --ldm-eigen "$ROOT/references/hg38" \
            --gwas-summary "$ROOT/imputed/$TRAIT.imputed.ma" \
            --annot /__vartfbridge__/shared/databases/GCTB/hg19/annot_bolt_clean.txt \
            --gene-map /__vartfbridge__/shared/databases/GCTB/gene_map_hg38_hg19.txt \
            --genome-build hg38 --seed 20260908 --chain-length 3000 --burn-in 1000 \
            --thread "$THREADS" --out "$ROOT/results/${TRAIT}_hg38"
        [[ -s "$ROOT/results/${TRAIT}_hg38.snpRes" && -s "$ROOT/results/${TRAIT}_hg38.lcsRes" ]]
        date -u +%Y-%m-%dT%H:%M:%SZ > "$ROOT/status/hg38.complete"
        ;;
    export)
        [[ -s "$ROOT/status/hg38.complete" ]]
        "$PYTHON" "$PANEL/workflow/postfit.py" --root "$ROOT" --trait "$TRAIT"
        ;;
    *) exit 2 ;;
esac
