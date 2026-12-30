#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 LOCUS_MANIFEST OUTPUT_ROOT WORKFLOW_DIR" >&2
    exit 2
fi

LOCUS_MANIFEST=$1
OUTPUT_ROOT=$2
SCRIPT_DIR=$3
TASK_INDEX="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
PLINK="${PLINK:-/__vartfbridge__/shared/software/Miniconda3/envs/GWAS/bin/plink}"
FINEMAP="${FINEMAP:-/__vartfbridge__/work/software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64}"
RSCRIPT="${RSCRIPT:-/__vartfbridge__/work/software/susieR_0.14.2/bin/Rscript}"
LD_PREFIX_PATTERN="${LD_PREFIX_PATTERN:-}"
if [[ -z "$LD_PREFIX_PATTERN" ]]; then
    LD_PREFIX_PATTERN='/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr{chrom}_GEL'
fi
MAX_VARIANTS="${MAX_VARIANTS:-15000}"

task_line=$(awk -F '\t' -v i="$TASK_INDEX" '
    NR > 1 && $1 == i {print; found=1; exit}
    END {if (!found) exit 1}
' "$LOCUS_MANIFEST")
IFS=$'\t' read -r task_id trait locus_id chrom start end lead_variant lead_position lead_p lead_log10p n_variants_raw <<< "$task_line"

locus_dir="$OUTPUT_ROOT/loci/$locus_id"
raw_summary="$locus_dir/summary.raw.tsv"
extract_file="$locus_dir/variants.extract"
ld_prefix="$locus_dir/ld"
bfile_prefix="${LD_PREFIX_PATTERN/\{chrom\}/$chrom}"
done_file="$OUTPUT_ROOT/status/$locus_id.complete"

[[ -x "$PLINK" ]] || { echo "Missing PLINK: $PLINK" >&2; exit 1; }
[[ -x "$FINEMAP" ]] || { echo "Missing FINEMAP: $FINEMAP" >&2; exit 1; }
[[ -x "$RSCRIPT" ]] || { echo "Missing Rscript: $RSCRIPT" >&2; exit 1; }
[[ -s "$raw_summary" ]] || { echo "Missing $raw_summary" >&2; exit 1; }
[[ -s "$extract_file" ]] || { echo "Missing $extract_file" >&2; exit 1; }
mkdir -p "$locus_dir/susie" "$locus_dir/finemap" "$OUTPUT_ROOT/status"

if [[ -s "$done_file" && -s "$locus_dir/susie/pip.tsv" && -s "$locus_dir/finemap/output.snp" ]]; then
    echo "Reusing completed locus $locus_id"
    exit 0
fi

if [[ ! -s "$ld_prefix.ld" || ! -s "$ld_prefix.snplist" ]]; then
    "$PLINK" \
        --bfile "$bfile_prefix" \
        --extract "$extract_file" \
        --maf 0.01 \
        --geno 0.02 \
        --keep-allele-order \
        --r square yes-really \
        --write-snplist \
        --threads "$THREADS" \
        --out "$ld_prefix"
fi

# PLINK 1.9 writes square matrices with tabs, whereas FINEMAP 1.4.2 requires
# literal spaces. SuSiE accepts either representation.
if LC_ALL=C grep -q $'\t' "$ld_prefix.ld"; then
    ld_tmp="${ld_prefix}.space.tmp.$$"
    trap 'rm -f "$ld_tmp"' EXIT
    tr '\t' ' ' < "$ld_prefix.ld" > "$ld_tmp"
    mv "$ld_tmp" "$ld_prefix.ld"
    trap - EXIT
fi

if [[ ! -s "$locus_dir/summary.tsv" || "$raw_summary" -nt "$locus_dir/summary.tsv" || "$ld_prefix.ld" -nt "$locus_dir/summary.tsv" ]]; then
    python3 "$SCRIPT_DIR/order_locus_inputs.py" \
        --raw-summary "$raw_summary" \
        --snplist "$ld_prefix.snplist" \
        --ld "$ld_prefix.ld" \
        --output-dir "$locus_dir" \
        --max-variants "$MAX_VARIANTS"
fi

if [[ ! -s "$locus_dir/susie/pip.tsv" ]]; then
    LD_REFERENCE_N=24986 MAX_CAUSAL=10 "$RSCRIPT" \
        "$SCRIPT_DIR/run_susie.R" \
        "$locus_dir/summary.tsv" \
        "$ld_prefix.ld" \
        "$locus_dir/susie"
fi

if [[ ! -s "$locus_dir/finemap/output.snp" ]]; then
    "$FINEMAP" \
        --sss \
        --in-files "$locus_dir/finemap/master" \
        --n-causal-snps 10 \
        --n-threads "$THREADS" \
        --log
fi

[[ -s "$locus_dir/susie/pip.tsv" ]] || { echo "Missing SuSiE PIP output" >&2; exit 1; }
[[ -s "$locus_dir/finemap/output.snp" ]] || { echo "Missing FINEMAP SNP output" >&2; exit 1; }
{
    printf 'trait\t%s\n' "$trait"
    printf 'locus_id\t%s\n' "$locus_id"
    printf 'completed_utc\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    printf 'plink\t%s\n' "$PLINK"
    printf 'susie_rscript\t%s\n' "$RSCRIPT"
    printf 'finemap\t%s\n' "$FINEMAP"
    printf 'ld_reference\t%s\n' "$bfile_prefix"
} > "$done_file"
echo "Completed SuSiE and FINEMAP for $locus_id"
