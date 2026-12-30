#!/usr/bin/env bash
set -euo pipefail
WORKFLOW_DIR="$(cd "$(dirname "$0")" && pwd)"
SOURCE=/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/chrombpnet_finemo/GM12878_ATAC_20260908/hits.allpeaks/hits.bed
REPLICATE=GM12878CBPFINEMO20260909
[[ ! -d "$WORKFLOW_DIR/submission.claim" ]] || { echo 'Existing launch claim; stop.' >&2; exit 1; }
if [[ ! -s "$WORKFLOW_DIR/inputs/manifest.tsv" ]]; then
    python3 "$WORKFLOW_DIR/prepare_chrombpnet_finemo_beds.py" --source "$SOURCE" \
        --chrom-sizes /__vartfbridge__/shared/databases/golden_path_hg38/hg38.chrom.sizes \
        --output-dir "$WORKFLOW_DIR/inputs" --replicate "$REPLICATE" --cell GM12878
fi
REPLICATE="$REPLICATE" CELL=GM12878 bash "$WORKFLOW_DIR/submit.sh"
