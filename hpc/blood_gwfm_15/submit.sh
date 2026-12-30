#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
COMMON="${COMMON_WORKFLOW_DIR:-$(cd "$SCRIPT_DIR/../biochemical_gwfm_28" && pwd)}"
OUTPUT_ROOT="${OUTPUT_ROOT:-/__vartfbridge__/work/blood15_gctb_eurcell_hg38_20260907}"
SBATCH="${SBATCH:-/__vartfbridge__/slurm/sbatch}"
PARTITION="${SLURM_PARTITION:-cpu1,cpu2}"
GWFM_CONCURRENT="${GWFM_CONCURRENT:-15}"
export LDM_EIGEN="${LDM_EIGEN:-/__vartfbridge__/work/GCTB/hg38_13M_eigen_coordinate_view_20260902}"
export ANNOTATION="${ANNOTATION:-$LDM_EIGEN/annot_baseline2.2_13M.snpid.txt}"
export GENE_MAP="${GENE_MAP:-$LDM_EIGEN/gene_map_hg38_hg19.txt}"
export GENOME_BUILD=hg38
for reference in "$ANNOTATION" "$GENE_MAP" "$LDM_EIGEN/snp.info" "$LDM_EIGEN/rsq0.5.pwld"; do
    [[ -s "$reference" ]] || { echo "Missing $reference" >&2; exit 1; }
done
mkdir -p "$OUTPUT_ROOT/run_metadata" "$OUTPUT_ROOT/log" "$OUTPUT_ROOT/status"
SUBMISSION="$OUTPUT_ROOT/run_metadata/submission.tsv"
[[ ! -e "$SUBMISSION" ]] || { echo 'Submission already recorded; inspect before resubmitting' >&2; exit 1; }
python3 "$SCRIPT_DIR/prepare_ma.py" manifest --output-root "$OUTPUT_ROOT"
TRAITS="$OUTPUT_ROOT/run_metadata/traits_15.tsv"
printf 'stage\tjob_id\n' > "$SUBMISSION"
prep=$(
    "$SBATCH" --parsable --job-name=blood15_ma --partition="$PARTITION" \
        --cpus-per-task=2 --mem=24G --time=12:00:00 --array=0-14%15 \
        --output="$OUTPUT_ROOT/log/prep.%A_%a.out" --error="$OUTPUT_ROOT/log/prep.%A_%a.err" \
        "$SCRIPT_DIR/prepare_task.sh" "$SCRIPT_DIR" "$OUTPUT_ROOT"
)
printf 'prepare\t%s\n' "$prep" >> "$SUBMISSION"
gwfm=$(
    "$SBATCH" --parsable --job-name=blood15_gctb_hg38 --partition="$PARTITION" \
        --cpus-per-task=32 --mem=400G --time=3-00:00:00 --array="0-14%$GWFM_CONCURRENT" \
        --dependency="aftercorr:$prep" \
        --output="$OUTPUT_ROOT/log/gwfm.%A_%a.out" --error="$OUTPUT_ROOT/log/gwfm.%A_%a.err" \
        "$COMMON/run_gwfm_task.sh" "$TRAITS" "$OUTPUT_ROOT"
)
printf 'gctb\t%s\n' "$gwfm" >> "$SUBMISSION"
collect=$(
    "$SBATCH" --parsable --job-name=blood15_collect --partition="$PARTITION" \
        --cpus-per-task=1 --mem=4G --time=03:00:00 --dependency="afterany:$gwfm" \
        --output="$OUTPUT_ROOT/log/collect.%j.out" --error="$OUTPUT_ROOT/log/collect.%j.err" \
        --wrap="python3 '$COMMON/collect_status.py' --traits '$TRAITS' --output-root '$OUTPUT_ROOT' --output '$OUTPUT_ROOT/run_metadata/status.tsv'"
)
printf 'collect\t%s\n' "$collect" >> "$SUBMISSION"
printf 'genome_build\thg38\nldm_eigen\t%s\nannotation\t%s\ngene_map\t%s\nanalysis_N\t408112\nLD_reference_N\t10000\n' \
    "$LDM_EIGEN" "$ANNOTATION" "$GENE_MAP" > "$OUTPUT_ROOT/run_metadata/references.tsv"
cat "$SUBMISSION"
