#!/usr/bin/env bash
set -euo pipefail

SLDSC_ROOT=/__vartfbridge__/work/varTFBridge/k562_3partition_sldsc_20261224
PIPELINE=/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline
SBATCH=/__vartfbridge__/slurm/sbatch
PART=cpu2
mkdir -p "$SLDSC_ROOT/logs" "$SLDSC_ROOT/annots" "$SLDSC_ROOT/results"

# Reuse verified run_annot_chr.py and run_one_h2.py
cp /__vartfbridge__/work/varTFBridge/k562_dnasefp_matched_sldsc_20261223/run_annot_chr.py "$SLDSC_ROOT/"
cp /__vartfbridge__/work/varTFBridge/k562_joint_sldsc_29traits_20261223/run_one_h2.py "$SLDSC_ROOT/"

cat > "$SLDSC_ROOT/annot.sbatch" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
SLDSC_ROOT="${1:?}"
PIPELINE=/__vartfbridge__/shared/TFBS_calling_benchmarking/pipeline
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 PYTHONPATH="$PIPELINE:$PIPELINE/.deps"
idx=$((SLURM_ARRAY_TASK_ID - 1))
p_idx=$((idx / 22))
chrom=$(( (idx % 22) + 1 ))
PARTS=(FOODIE_only Shared_F_D DNaseFP_only)
STEM="${PARTS[$p_idx]}"
BED="$SLDSC_ROOT/beds/${STEM}.bed3"
echo "task=$SLURM_ARRAY_TASK_ID stem=$STEM chrom=$chrom"
python3 "$SLDSC_ROOT/run_annot_chr.py" \
    --pipeline-root "$PIPELINE" \
    --global-config "$PIPELINE/config.global.toml" \
    --bed "$BED" \
    --stem "$STEM" \
    --annot-dir "$SLDSC_ROOT/annots/$STEM" \
    --chrom "$chrom" \
    --threads "${SLURM_CPUS_PER_TASK:-4}"
EOF

cat > "$SLDSC_ROOT/prep.sbatch" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
SLDSC_ROOT="${1:?}"
export PYTHONDONTWRITEBYTECODE=1
python3 "$SLDSC_ROOT/prep_3part.py" --root "$SLDSC_ROOT"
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
python3 "$SLDSC_ROOT/collect_3part.py" --root "$SLDSC_ROOT"
EOF

chmod +x "$SLDSC_ROOT"/*.sbatch

j_annot=$("$SBATCH" --parsable --job-name=3part_ann --partition="$PART" --array="1-66%33" --cpus-per-task=4 --mem=32G --time=02:00:00 --output="$SLDSC_ROOT/logs/ann.%A_%a.out" --error="$SLDSC_ROOT/logs/ann.%A_%a.err" "$SLDSC_ROOT/annot.sbatch" "$SLDSC_ROOT")
j_annot="${j_annot%%;*}"

j_prep=$("$SBATCH" --parsable --job-name=3part_prep --partition="$PART" --dependency="afterok:$j_annot" --cpus-per-task=1 --mem=8G --time=00:30:00 --output="$SLDSC_ROOT/logs/prep.%j.out" --error="$SLDSC_ROOT/logs/prep.%j.err" "$SLDSC_ROOT/prep.sbatch" "$SLDSC_ROOT")
j_prep="${j_prep%%;*}"

j_h2=$("$SBATCH" --parsable --job-name=3part_h2 --partition="$PART" --dependency="afterok:$j_prep" --array="0-28%29" --cpus-per-task=2 --mem=96G --time=02:00:00 --output="$SLDSC_ROOT/logs/h2.%A_%a.out" --error="$SLDSC_ROOT/logs/h2.%A_%a.err" "$SLDSC_ROOT/h2.sbatch" "$SLDSC_ROOT")
j_h2="${j_h2%%;*}"

j_col=$("$SBATCH" --parsable --job-name=3part_col --partition="$PART" --dependency="afterok:$j_h2" --cpus-per-task=1 --mem=4G --time=00:30:00 --output="$SLDSC_ROOT/logs/col.%j.out" --error="$SLDSC_ROOT/logs/col.%j.err" "$SLDSC_ROOT/collect.sbatch" "$SLDSC_ROOT")
j_col="${j_col%%;*}"

{
    printf 'stage\tjob_id\tdependency\tpartition\tresources\troot\tsubmitted_utc\n'
    ts=$(date -u +%Y-%m-%dT%H:%M:%SZ)
    printf 'annot_1_66\t%s\tnone\t%s\t4cpu/32G/2h(%%33)\t%s\t%s\n' "$j_annot" "$PART" "$SLDSC_ROOT" "$ts"
    printf 'prep_3part\t%s\tafterok:%s\t%s\t1cpu/8G/30m\t%s\t%s\n' "$j_prep" "$j_annot" "$PART" "$SLDSC_ROOT" "$ts"
    printf 'h2_0_28\t%s\tafterok:%s\t%s\t2cpu/96G/2h(%%29)\t%s\t%s\n' "$j_h2" "$j_prep" "$PART" "$SLDSC_ROOT" "$ts"
    printf 'collect\t%s\tafterok:%s\t%s\t1cpu/4G/30m\t%s\t%s\n' "$j_col" "$j_h2" "$PART" "$SLDSC_ROOT" "$ts"
} > "$SLDSC_ROOT/jobs.tsv"

cat "$SLDSC_ROOT/jobs.tsv"
