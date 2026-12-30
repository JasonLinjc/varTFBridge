#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
method=$1
read -r job task scope panel cap rep <<<"$(awk -v j="$SLURM_ARRAY_TASK_ID" 'NR>1&&$1==j{print;exit}' code/$method.tsv)"
src=$(awk -v i="$task" '$1==i{print $3;exit}' code/panel.tsv)
base=$PWD/work/$task.$scope
dest=$PWD/work/$method.$job
test -s small/$task.matrices.json
(cd "$base/$panel"; sha256sum -c hashes)
mkdir "$dest"
cd "$dest"
n=$(awk -F ';' 'NR==2 {print int($7)}' "$src/finemap/master")
test "$n" -gt 0
if [ "$method" = fm ];then
    bin=/__vartfbridge__/work/software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64
    printf 'z;ld;snp;config;cred;log;n_samples\n%s;%s;%s;%s;%s;%s;%s\n' "$base/input.z" "$base/$panel/ld.ld" "$dest/output.snp" "$dest/output.config" "$dest/output.cred" "$dest/output.log" "$n" >master
    sha256sum "$bin" "$base/input.z" "$base/summary.tsv" >inputs.sha256
    "$bin" --sss --in-files "$dest/master" --n-causal-snps "$cap" --n-threads "$SLURM_CPUS_PER_TASK" --n-iter 100000 --n-conv-sss 100 --prob-conv-sss-tol 0.001 --n-configs-top 50000 --prior-std 0.05 --corr-config 0.95 --prob-cred-set 0.95 --log
    test -s output.log_sss
    test -s output.config
    test "$(wc -l <output.snp)" -eq "$(wc -l <"$base/input.z")"
else
    export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK SUSIE_SEED=20260915 MAX_CAUSAL=10 SUSIE_MAX_ITER=1000 LD_REFERENCE_N=24986
    if [ "$panel" = pf ]; then export LD_REFERENCE_N=337545; fi
    unset SUSIE_RESTART_RDS
    script=$(dirname "$(dirname "$src")")/workflow/run_susie.R
    test "$(sha256sum "$script"|cut -d' ' -f1)" = 70091f1407d526b370eacd41e55e3f90a9b687f83efa9e3dba711181cca7e7f3
    sed "s/^sample_size <- round.*/sample_size <- $n/" "$script" >run.R
    grep -Fx "sample_size <- $n" run.R
    sha256sum "$script" run.R "$base/summary.tsv" >inputs.sha256
    /__vartfbridge__/work/software/susieR_0.14.2/bin/Rscript run.R "$base/summary.tsv" "$base/$panel/ld.ld" "$dest"
    test -s diagnostics.tsv
    test "$(wc -l <pip.tsv)" -eq "$(wc -l <"$base/input.z")"
    cat diagnostics.tsv
fi
date -Is >computed
