#!/usr/bin/env bash
set -euo pipefail
WORKFLOW_DIR="$(cd "$(dirname "$0")" && pwd)"
COLLECT=/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc/collect
python3 "$WORKFLOW_DIR/compare_gm12878_cbp_foodie_ldsc.py" \
    --chrombpnet "$COLLECT/GM12878CBPFINEMO20260909_29traits_N408112_enrichment.tsv" \
    --foodie-raw "$COLLECT/FOODIE260818_GM12878_29traits_N408112_enrichment.tsv" \
    --foodie-fp10 "$COLLECT/FOODIE260818EXT1020_GM12878_29traits_N408112_enrichment.tsv" \
    --output-dir "$COLLECT/GM12878CBPFINEMO20260909_vs_FOODIE"
