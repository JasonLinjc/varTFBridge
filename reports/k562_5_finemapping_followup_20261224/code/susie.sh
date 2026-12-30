#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 OMP_NUM_THREADS=8 SUSIE_SEED=20260915 MAX_CAUSAL=10 SUSIE_MAX_ITER=1000 LD_REFERENCE_N=24986
unset SUSIE_RESTART_RDS
i=$SLURM_ARRAY_TASK_ID
d=$(awk -v i="$i" '$1==i{print $3;exit}' code/panel.tsv)
script=$(dirname "$(dirname "$d")")/workflow/run_susie.R
test "$(sha256sum "$script"|cut -d' ' -f1)" = 70091f1407d526b370eacd41e55e3f90a9b687f83efa9e3dba711181cca7e7f3
test ! -s "$d/susie/pip.tsv"
mkdir work/$i.su
/__vartfbridge__/work/software/susieR_0.14.2/bin/Rscript "$script" "$d/summary.tsv" "$d/ld.ld" "$PWD/work/$i.su"
test -s work/$i.su/pip.tsv
cat work/$i.su/diagnostics.tsv
