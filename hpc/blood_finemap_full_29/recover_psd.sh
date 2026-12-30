#!/usr/bin/env bash
set -euo pipefail
OUTPUT_ROOT=${1:?}
SCRIPT_DIR=${2:?}
MANIFEST=$OUTPUT_ROOT/run_metadata/smoke_loci.tsv
LOCUS=$(awk -F '\t' -v i="${SLURM_ARRAY_TASK_ID:?}" 'NR>1 && $1==i {print $3}' "$MANIFEST")
[[ -n "$LOCUS" ]]
LOCUS_DIR=$OUTPUT_ROOT/loci/$LOCUS
ARCHIVE=$LOCUS_DIR/pre_psd_recovery
[[ ! -e "$ARCHIVE" ]] || { echo 'Archive exists; inspect before recovery' >&2; exit 1; }
mkdir "$ARCHIVE"
for ITEM in susie finemap summary.tsv input_qc.tsv n_samples.txt ld.ld ld.snplist; do
    if [[ -e "$LOCUS_DIR/$ITEM" || -L "$LOCUS_DIR/$ITEM" ]]; then
        mv "$LOCUS_DIR/$ITEM" "$ARCHIVE/$ITEM"
    fi
done
for SUFFIX in complete failed; do
    if [[ -e "$OUTPUT_ROOT/status/$LOCUS.$SUFFIX" ]]; then
        mv "$OUTPUT_ROOT/status/$LOCUS.$SUFFIX" "$ARCHIVE/status.$SUFFIX"
    fi
done
bash "$SCRIPT_DIR/run_locus.sh" "$MANIFEST" "$OUTPUT_ROOT" "$SCRIPT_DIR"
