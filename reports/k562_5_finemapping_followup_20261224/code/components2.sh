#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
test ! -e receipts/RBC_effects.tsv
/__vartfbridge__/work/software/susieR_0.14.2/bin/Rscript code/components2.R
/__vartfbridge__/shared/software/Miniconda3/bin/python code/purity2.py 9
