#!/usr/bin/env bash
set -euo pipefail
root=${1:?}
index=${SLURM_ARRAY_TASK_ID:?}
row=$(sed -n "$((index+2))p" "$root/cap_tasks.tsv")
IFS=$'\t' read -r id cap replicate <<< "$row"
d="$root/cap_runs/k${cap}_rep${replicate}"
threads=${SLURM_CPUS_PER_TASK:?}
export OMP_NUM_THREADS="$threads" OPENBLAS_NUM_THREADS="$threads" MKL_NUM_THREADS="$threads"
bin=/__vartfbridge__/work/software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64
test ! -e "$d/output.snp"
"$bin" --sss --in-files "$d/master" --n-causal-snps "$cap" --prob-cred-set 0.95 --n-threads "$threads" --log
test -s "$d/output.snp" && test -s "$d/output.log_sss"
touch "$d/executed.success"
