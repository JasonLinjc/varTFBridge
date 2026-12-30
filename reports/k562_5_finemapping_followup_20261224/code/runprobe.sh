#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
read -r job task mac cap rep <<<"$(awk -v i=$SLURM_ARRAY_TASK_ID 'NR>1&&$1==i{print;exit}' code/probe_jobs.tsv)"
src=$(awk -v i="$task" '$1==i{print $3;exit}' code/panel.tsv)
base="$PWD/work/$task.m$mac"
dest="$PWD/work/job.$job"
test -s "small/$task.probe.json"
(cd "$base"; sha256sum -c hashes)
bin=/__vartfbridge__/work/software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64
mkdir "$dest"
cd "$dest"
n=$(awk -F ';' 'NR==2 {print int($7)}' "$src/finemap/master")
test "$n" -gt 0
printf 'z;ld;snp;config;cred;log;n_samples\n%s;%s;%s;%s;%s;%s;%s\n' "$base/input.z" "$base/ld.ld" "$dest/output.snp" "$dest/output.config" "$dest/output.cred" "$dest/output.log" "$n" >master
sha256sum "$bin" "$base/input.z" "$src/ld.snplist" "$src/summary.tsv" >inputs.sha256
set -x
"$bin" --sss --in-files "$dest/master" --n-causal-snps "$cap" --n-threads "$SLURM_CPUS_PER_TASK" --n-iter 100000 --n-conv-sss 100 --prob-conv-sss-tol 0.001 --n-configs-top 50000 --prior-std 0.05 --corr-config 0.95 --prob-cred-set 0.95 --log
test -s output.log_sss
test -s output.config
test "$(wc -l <output.snp)" -eq "$(wc -l <"$base/input.z")"
date -Is >computed
