#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
task=$((SLURM_ARRAY_TASK_ID/2))
cap=$((10+5*(SLURM_ARRAY_TASK_ID%2)))
src=$(awk -v i="$task" '$1==i{print $3;exit}' code/panel.tsv)
bin=/__vartfbridge__/work/software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64
dest=$PWD/out/$task.k$cap
mkdir "$dest"
test -s "$src/ld.ld"
test -s "$src/finemap/input.z"
test -s "$src/finemap/success"
cd "$dest"
n=$(awk -F ';' 'NR==2 {print int($7)}' "$src/finemap/master")
test "$n" -gt 0
printf 'z;ld;snp;config;cred;log;n_samples\n%s;%s;%s;%s;%s;%s;%s\n' "$src/finemap/input.z" "$src/ld.ld" "$dest/output.snp" "$dest/output.config" "$dest/output.cred" "$dest/output.log" "$n" >master
sha256sum "$bin" "$src/finemap/input.z" "$src/ld.snplist" "$src/summary.tsv" >inputs.sha256
set -x
"$bin" --sss --in-files "$dest/master" --n-causal-snps "$cap" --n-threads "$SLURM_CPUS_PER_TASK" --n-iter 100000 --n-conv-sss 100 --prob-conv-sss-tol 0.001 --n-configs-top 50000 --prior-std 0.05 --corr-config 0.95 --prob-cred-set 0.95 --log
test -s output.log_sss
test -s output.config
test "$(wc -l <output.snp)" -eq "$(wc -l <"$src/finemap/input.z")"
date -Is >computed
