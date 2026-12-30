#!/usr/bin/env bash
set -euo pipefail
MANIFEST=${1:?}
OUTPUT_ROOT=${2:?}
SCRIPT_DIR=${3:?}
STAGE=${4:-all}
case "$STAGE" in all|ld|susie|finemap) ;; *) exit 2 ;; esac
TASK_INDEX=${5:-${SLURM_ARRAY_TASK_ID:?}}
THREADS=${SLURM_CPUS_PER_TASK:-8}
export OMP_NUM_THREADS="$THREADS" OPENBLAS_NUM_THREADS="$THREADS" MKL_NUM_THREADS="$THREADS"
PLINK=/__vartfbridge__/shared/software/Miniconda3/envs/GWAS/bin/plink
LD_PYTHON=/__vartfbridge__/shared/software/Miniconda3/bin/python
FINEMAP=/__vartfbridge__/work/software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64
RSCRIPT=/__vartfbridge__/work/software/susieR_0.14.2/bin/Rscript
TASK_LINE=$(awk -F '\t' -v i="$TASK_INDEX" 'NR>1 && $1==i {print; found=1; exit} END {if (!found) exit 1}' "$MANIFEST")
IFS=$'\t' read -r TASK TRAIT LOCUS CHROM START END LEAD POS P LOGP NVAR <<< "$TASK_LINE"
LOCUS_DIR=$OUTPUT_ROOT/loci/$LOCUS
LD_REF=/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr${CHROM}_GEL
mkdir -p "$OUTPUT_ROOT/status" "$OUTPUT_ROOT/ld_cache" "$LOCUS_DIR/susie" "$LOCUS_DIR/finemap"
if [[ -s "$OUTPUT_ROOT/status/$LOCUS.complete" ]]; then exit 0; fi
[[ "$NVAR" -ge 50 && "$NVAR" -le 30000 ]] || { echo 'Locus requires size review'; exit 2; }
if [[ "$STAGE" == all || "$STAGE" == ld ]]; then
CACHE_KEY=$(python3 - "$LD_REF" "$LOCUS_DIR/variants.extract" <<'PY'
import hashlib, pathlib, sys
h=hashlib.sha256(b'mean_imputed_A1_dosage_Gram_float64_maf.01_geno.02_v3_clamped_roundoff')
for suffix in ('.bed','.bim','.fam'):
    p=pathlib.Path(sys.argv[1]+suffix)
    st=p.stat()
    h.update(f'{p}:{st.st_size}:{st.st_mtime_ns}'.encode())
h.update(pathlib.Path(sys.argv[2]).read_bytes())
print(h.hexdigest())
PY
)
CACHE_DIR=$OUTPUT_ROOT/ld_cache/$CACHE_KEY
mkdir -p "$CACHE_DIR"
(
    flock -x 9
    if [[ ! -s "$CACHE_DIR/ready" ]]; then
        TEMP_DIR=$(mktemp -d "$CACHE_DIR/build.XXXXXX")
        "$LD_PYTHON" "$SCRIPT_DIR/make_ld.py" --bfile "$LD_REF" \
            --extract "$LOCUS_DIR/variants.extract" --out "$TEMP_DIR/ld"
        mv "$TEMP_DIR/ld.ld" "$CACHE_DIR/ld.ld"
        cp "$TEMP_DIR/ld.snplist" "$CACHE_DIR/ld.snplist"
        cp "$TEMP_DIR/ld.log" "$CACHE_DIR/ld.log"
        cp "$TEMP_DIR/ld.variant_qc.tsv" "$CACHE_DIR/ld.variant_qc.tsv"
        printf '%s\n' "$LD_REF" > "$CACHE_DIR/ready"
    fi
) 9> "$CACHE_DIR/lock"
ln -sfn "$CACHE_DIR/ld.ld" "$LOCUS_DIR/ld.ld"
ln -sfn "$CACHE_DIR/ld.snplist" "$LOCUS_DIR/ld.snplist"
python3 "$SCRIPT_DIR/order_locus_inputs.py" --raw-summary "$LOCUS_DIR/summary.raw.tsv" \
    --snplist "$LOCUS_DIR/ld.snplist" --ld "$LOCUS_DIR/ld.ld" \
    --output-dir "$LOCUS_DIR" --max-variants 30000
if [[ "$STAGE" == ld ]]; then
    date -u +%FT%TZ > "$LOCUS_DIR/ld_prepared.success"
    exit 0
fi
else
    [[ -s "$LOCUS_DIR/ld_prepared.success" && -s "$LOCUS_DIR/summary.tsv" && -s "$LOCUS_DIR/ld.ld" ]]
fi
# Independent stage jobs own separate output directories. A duplicate launch
# waits for its counterpart and rechecks the success marker before executing.
if [[ "$STAGE" != all ]]; then
    exec 8> "$LOCUS_DIR/$STAGE/stage.lock"
    flock -x 8
fi
FAILED=0
if [[ "$STAGE" != finemap && ! -s "$LOCUS_DIR/susie/success" ]]; then
    if LD_REFERENCE_N=24986 MAX_CAUSAL=10 "$RSCRIPT" "$SCRIPT_DIR/run_susie.R" \
        "$LOCUS_DIR/summary.tsv" "$LOCUS_DIR/ld.ld" "$LOCUS_DIR/susie"; then
        date -u +%FT%TZ > "$LOCUS_DIR/susie/success"
    else FAILED=1; fi
fi
if [[ "$STAGE" != susie && ! -s "$LOCUS_DIR/finemap/success" ]]; then
    if "$FINEMAP" --sss --in-files "$LOCUS_DIR/finemap/master" \
        --n-causal-snps 10 --n-threads "$THREADS" --log; then
        [[ -s "$LOCUS_DIR/finemap/output.snp" ]] && date -u +%FT%TZ > "$LOCUS_DIR/finemap/success" || FAILED=1
    else FAILED=1; fi
fi
if [[ "$FAILED" -eq 0 && -s "$LOCUS_DIR/susie/success" && -s "$LOCUS_DIR/finemap/success" && -s "$LOCUS_DIR/susie/pip.tsv" && -s "$LOCUS_DIR/finemap/output.snp" ]]; then
    printf 'Both methods executed; scientific QC is reported separately.\n' > "$OUTPUT_ROOT/status/$LOCUS.complete"
elif [[ "$FAILED" -ne 0 || "$STAGE" == all ]]; then
    printf 'At least one method failed; preserve outputs for recovery.\n' > "$OUTPUT_ROOT/status/$LOCUS.failed"
    exit 1
fi
