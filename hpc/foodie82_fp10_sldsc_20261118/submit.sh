#!/usr/bin/env bash
set -euo pipefail
root=${1:?}
cd "$root"
export PATH=/__vartfbridge__/slurm:$PATH
[[ ! -e jobs.tsv ]]
active=$(squeue -u "$USER" -r -h -o '%q|%T' | awk '$0=="normal|RUNNING"{n++} END{print n+0}')
[[ "$active" -le 126 ]] || { echo 'Keep at least 10 QoS running slots free before launching up to 64 project slots' >&2; exit 1; }
printf 'stage\tjob_id\tarray_tasks\tconcurrency\tdependency\n' > jobs.tsv
workflow=/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow
pipeline=/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline
runs=/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc
count() { awk 'END{print NR-1}' "$1"; }
n=$(count ld_tasks.tsv)
ld=$(sbatch --parsable -J foodie82_FP10_LD -p hygon,sugon,cpu1,cpu2 -c 4 --mem=32G -t 12:00:00 \
    --array="0-$((n-1))%48" -o "$root/logs/ld_%A_%a.out" -e "$root/logs/ld_%A_%a.err" \
    --export="ALL,WORKFLOW_ROOT=$workflow,PIPELINE_ROOT=$pipeline,GLOBAL_CONFIG=$pipeline/config.global.toml,RUNS_ROOT=$runs,TASKS_TSV=$root/ld_tasks.tsv" \
    "$workflow/run_external_annot_task.sh")
printf 'LD_scores\t%s\t%s\t48\t\n' "$ld" "$n" >> jobs.tsv
qc=$(sbatch --parsable -J foodie82_FP10_LD_QC -p cpu1,cpu2,cpu_short,hygon,sugon -c 1 --mem=4G -t 00:30:00 \
    --dependency="afterok:$ld" --kill-on-invalid-dep=yes -o "$root/logs/LD_QC_%j.out" -e "$root/logs/LD_QC_%j.err" \
    --wrap="PYTHONDONTWRITEBYTECODE=1 python3 '$root/ld_qc.py' '$root'")
printf 'LD_QC\t%s\t462_bundles\t1\tafterok:%s\n' "$qc" "$ld" >> jobs.tsv
ng=$(count groups_cached.tsv)
cached=$(sbatch --parsable -J foodie82_FP10_cached -p cpu1,cpu2,cpu_short,hygon,sugon -c 2 --mem=88G -t 03:00:00 \
    --array="0-$((ng-1))%16" -o "$root/logs/cached_%A_%a.out" -e "$root/logs/cached_%A_%a.err" \
    "$root/grouped.sbatch" "$root" cached)
printf 'cached_LD_regressions\t%s\t%s\t16\t\n' "$cached" "$ng" >> jobs.tsv
ng=$(count groups_new.tsv)
new=$(sbatch --parsable -J foodie82_FP10_new -p cpu1,cpu2,cpu_short,hygon,sugon -c 2 --mem=88G -t 03:00:00 \
    --array="0-$((ng-1))%48" --dependency="afterok:$qc" --kill-on-invalid-dep=yes \
    -o "$root/logs/new_%A_%a.out" -e "$root/logs/new_%A_%a.err" "$root/grouped.sbatch" "$root" new)
printf 'new_LD_regressions\t%s\t%s\t48\tafterok:%s\n' "$new" "$ng" "$qc" >> jobs.tsv
collector=$(sbatch --parsable -J foodie82_FP10_collect -p cpu1,cpu2,cpu_short,hygon,sugon -c 1 --mem=6G -t 01:00:00 \
    --dependency="afterany:$cached:$new" -o "$root/logs/collect_%j.out" -e "$root/logs/collect_%j.err" \
    --wrap="PYTHONDONTWRITEBYTECODE=1 python3 '$root/collect.py' '$root'")
printf 'collect_compare\t%s\t1\t1\tafterany:%s:%s\n' "$collector" "$cached" "$new" >> jobs.tsv
cat jobs.tsv
