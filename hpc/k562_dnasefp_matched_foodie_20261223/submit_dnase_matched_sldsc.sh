#!/usr/bin/env bash
set -euo pipefail

ROOT=/__vartfbridge__/work/varTFBridge/k562_dnasefp_matched_foodie_20261223
SLDSC_ROOT=/__vartfbridge__/work/varTFBridge/k562_dnasefp_matched_sldsc_20261223
PIPELINE=/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline
CONFIG="$PIPELINE/config.global.toml"
SBATCH=/__vartfbridge__/slurm/sbatch
PART=cpu2
mkdir -p "$SLDSC_ROOT/logs" "$SLDSC_ROOT/annots" "$SLDSC_ROOT/results"

# Copy shared run_one_h2.py from the previous verified joint run
cp /__vartfbridge__/work/varTFBridge/k562_joint_sldsc_29traits_20261223/run_one_h2.py "$SLDSC_ROOT/"

cat > "$SLDSC_ROOT/annot.sbatch" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
SLDSC_ROOT="${1:?}"
BED="${2:?}"
PIPELINE=/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONPATH="$PIPELINE:$PIPELINE/.deps"
python3 "$SLDSC_ROOT/run_annot_chr.py" \
    --pipeline-root "$PIPELINE" \
    --global-config "$PIPELINE/config.global.toml" \
    --bed "$BED" \
    --stem "DNaseFP_matched_FOODIE_FP10" \
    --annot-dir "$SLDSC_ROOT/annots/DNaseFP_matched_FOODIE_FP10" \
    --chrom "$SLURM_ARRAY_TASK_ID" \
    --threads "${SLURM_CPUS_PER_TASK:-4}"
EOF

cat > "$SLDSC_ROOT/prep_joint.sbatch" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
SLDSC_ROOT="${1:?}"
export PYTHONDONTWRITEBYTECODE=1
python3 "$SLDSC_ROOT/prep_joint_dnase_matched.py" --root "$SLDSC_ROOT"
EOF

cat > "$SLDSC_ROOT/h2.sbatch" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
SLDSC_ROOT="${1:?}"
PIPELINE=/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONPATH="$PIPELINE:$PIPELINE/.deps"
line=$(sed -n "$((SLURM_ARRAY_TASK_ID+2))p" "$SLDSC_ROOT/tasks.tsv")
IFS=$'\t' read -r id model trait sumstats annot_dir results_dir expected <<< "$line"
echo "task=$id model=$model trait=$trait"
python3 "$SLDSC_ROOT/run_one_h2.py" \
    --pipeline-root "$PIPELINE" \
    --global-config "$PIPELINE/config.global.toml" \
    --trait "$trait" \
    --sumstats "$sumstats" \
    --stem "$model" \
    --annot-dir "$annot_dir" \
    --results-dir "$results_dir" \
    --threads "${SLURM_CPUS_PER_TASK:-2}"
EOF

cat > "$SLDSC_ROOT/collect.sbatch" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
SLDSC_ROOT="${1:?}"
export PYTHONDONTWRITEBYTECODE=1
python3 "$SLDSC_ROOT/collect_dnase_matched_sldsc.py" --root "$SLDSC_ROOT"
EOF

chmod +x "$SLDSC_ROOT"/*.sbatch

j_annot=$("$SBATCH" --parsable --job-name=dnmatch_ann --partition="$PART" --array="1-22%22" --cpus-per-task=4 --mem=32G --time=02:00:00 --output="$SLDSC_ROOT/logs/ann.%A_%a.out" --error="$SLDSC_ROOT/logs/ann.%A_%a.err" "$SLDSC_ROOT/annot.sbatch" "$SLDSC_ROOT" "$ROOT/DNaseFP_matched_FOODIE.FP10.bed3")
j_annot="${j_annot%%;*}"

j_prep=$("$SBATCH" --parsable --job-name=dnmatch_prep --partition="$PART" --dependency="afterok:$j_annot" --cpus-per-task=1 --mem=8G --time=00:30:00 --output="$SLDSC_ROOT/logs/prep.%j.out" --error="$SLDSC_ROOT/logs/prep.%j.err" "$SLDSC_ROOT/prep_joint.sbatch" "$SLDSC_ROOT")
j_prep="${j_prep%%;*}"

j_h2=$("$SBATCH" --parsable --job-name=dnmatch_h2 --partition="$PART" --dependency="afterok:$j_prep" --array="0-57%30" --cpus-per-task=2 --mem=96G --time=02:00:00 --output="$SLDSC_ROOT/logs/h2.%A_%a.out" --error="$SLDSC_ROOT/logs/h2.%A_%a.err" "$SLDSC_ROOT/h2.sbatch" "$SLDSC_ROOT")
j_h2="${j_h2%%;*}"

j_col=$("$SBATCH" --parsable --job-name=dnmatch_col --partition="$PART" --dependency="afterok:$j_h2" --cpus-per-task=1 --mem=4G --time=00:30:00 --output="$SLDSC_ROOT/logs/col.%j.out" --error="$SLDSC_ROOT/logs/col.%j.err" "$SLDSC_ROOT/collect.sbatch" "$SLDSC_ROOT")
j_col="${j_col%%;*}"

{
    printf 'stage\tjob_id\tdependency\tpartition\tresources\troot\tsubmitted_utc\n'
    ts=$(date -u +%Y-%m-%dT%H:%M:%SZ)
    printf 'annot_1_22\t%s\tnone\t%s\t4cpu/32G/2h\t%s\t%s\n' "$j_annot" "$PART" "$SLDSC_ROOT" "$ts"
    printf 'prep_joint\t%s\tafterok:%s\t%s\t1cpu/8G/30m\t%s\t%s\n' "$j_prep" "$j_annot" "$PART" "$SLDSC_ROOT" "$ts"
    printf 'h2_0_57\t%s\tafterok:%s\t%s\t2cpu/96G/2h(%%30)\t%s\t%s\n' "$j_h2" "$j_prep" "$PART" "$SLDSC_ROOT" "$ts"
    printf 'collect\t%s\tafterok:%s\t%s\t1cpu/4G/30m\t%s\t%s\n' "$j_col" "$j_h2" "$PART" "$SLDSC_ROOT" "$ts"
} > "$SLDSC_ROOT/jobs.tsv"

cat "$SLDSC_ROOT/jobs.tsv"
