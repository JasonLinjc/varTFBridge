#!/usr/bin/env bash
set -euo pipefail
OUTPUT_ROOT=${1:?}
SCRIPT_DIR=${2:?}
LOCUS_DIR=$OUTPUT_ROOT/loci/mean_platelet_volume_chr11_1_1196944
RETRY_DIR=$LOCUS_DIR/susie_retry_iter1000_L10
RSCRIPT=/__vartfbridge__/work/software/susieR_0.14.2/bin/Rscript
[[ ! -e "$RETRY_DIR" ]] || { echo 'Retry directory exists; inspect before resubmission' >&2; exit 1; }
SUSIE_MAX_ITER=1000 SUSIE_RESTART_RDS="$LOCUS_DIR/susie/fit.rds" MAX_CAUSAL=10 \
    LD_REFERENCE_N=24986 "$RSCRIPT" "$SCRIPT_DIR/run_susie.R" \
    "$LOCUS_DIR/summary.tsv" "$LOCUS_DIR/ld.ld" "$RETRY_DIR"
python3 - "$RETRY_DIR" <<'PY'
import csv, sys
from pathlib import Path
p=Path(sys.argv[1])
d={r['metric']:r['value'] for r in csv.DictReader((p/'diagnostics.tsv').open(), delimiter='\t')}
assert d['converged']=='TRUE', d
PY
date -u +%FT%TZ > "$RETRY_DIR/success"
# Preserve all original outputs, including the unconverged fit and its flags.
[[ ! -e "$LOCUS_DIR/susie_initial_iter200_L10" ]]
mv "$LOCUS_DIR/susie" "$LOCUS_DIR/susie_initial_iter200_L10"
ln -s susie_retry_iter1000_L10 "$LOCUS_DIR/susie"
python3 "$SCRIPT_DIR/collect.py" --root "$OUTPUT_ROOT" \
    --validate-manifest "$OUTPUT_ROOT/run_metadata/smoke_loci.tsv"
