#!/usr/bin/env bash
set -euo pipefail

: "${WORK_ROOT:?WORK_ROOT is required}"
: "${WORKFLOW_ROOT:?WORKFLOW_ROOT is required}"
: "${RUNS_ROOT:?RUNS_ROOT is required}"

SOURCE_DIR="$WORK_ROOT/source"
BUILD_DIR="$WORK_ROOT/build"
REPLICATE="CAGEFP10BLOOD29"
BED_DIR="$RUNS_ROOT/beds/$REPLICATE"
MANIFEST="$BED_DIR/manifest.tsv"
QC_MANIFEST="$WORK_ROOT/status/annotation_qc.tsv"
GTF="${GTF:-/__vartfbridge__/shared/databases/gencode/v49_hg38/gencode.v49.annotation.gtf}"
GLOBAL_PEAKS="$SOURCE_DIR/hg38_fair+new_CAGE_peaks_phase1and2.bed.gz"
MIN_TPM="${CAGE_MIN_TPM:-1}"
MIN_REPS="${CAGE_MIN_REPS:-2}"
BIOTOOLS_SIF="${BIOTOOLS_SIF:-/__vartfbridge__/shared/TFBS_calling_benchmarking/docker_images/biotools_docker.sif}"

command -v apptainer >/dev/null
[[ -s "$BIOTOOLS_SIF" ]] || { echo "Missing $BIOTOOLS_SIF" >&2; exit 1; }
[[ -s "$GLOBAL_PEAKS" ]] || { echo "Missing $GLOBAL_PEAKS" >&2; exit 1; }
[[ -s "$GTF" ]] || { echo "Missing $GTF" >&2; exit 1; }
mkdir -p "$BUILD_DIR" "$BED_DIR"
BEDTOOLS=(apptainer exec --bind /__vartfbridge__/mount:/__vartfbridge__/mount "$BIOTOOLS_SIF" bedtools)

autosomes_re='^chr([1-9]|1[0-9]|2[0-2])$'
gzip -dc "$GLOBAL_PEAKS" \
    | awk -v re="$autosomes_re" 'BEGIN {OFS="\t"} $1 ~ re && $3 > $2 {print}' \
    | LC_ALL=C sort -k1,1V -k2,2n -k3,3n \
    > "$BUILD_DIR/fantom5.robust_peaks.autosomes.bed9"

awk -F '\t' 'BEGIN {OFS="\t"}
    $0 !~ /^#/ && $3 == "transcript" {
        if ($7 == "+") print $1, $4 - 1, $4
        else if ($7 == "-") print $1, $5 - 1, $5
    }' "$GTF" \
    | awk -v re="$autosomes_re" '$1 ~ re && $3 > $2' \
    | LC_ALL=C sort -k1,1V -k2,2n -k3,3n \
    | "${BEDTOOLS[@]}" merge -i - \
    > "$BUILD_DIR/gencode.v49.transcript_tss.autosomes.bed"

printf 'cell\treplicate\tlibrary_tags\tctss_file\n' > "$BUILD_DIR/library_sizes.tsv"
for cell in K562 GM12878 HepG2; do
    maps=()
    libs=()
    for replicate in 1 2 3; do
        ctss_file="$(find "$SOURCE_DIR" -maxdepth 1 -name "${cell}.rep${replicate}.*.hg38.ctss.bed.gz" -print -quit)"
        [[ -s "$ctss_file" ]] || { echo "Missing CTSS for $cell replicate $replicate" >&2; exit 1; }
        ctss_bed="$BUILD_DIR/${cell}.rep${replicate}.ctss.autosomes.bed"
        library_tags="$(gzip -dc "$ctss_file" | awk '{sum += $5} END {printf "%.0f", sum}')"
        gzip -dc "$ctss_file" \
            | awk -v re="$autosomes_re" 'BEGIN {OFS="\t"} $1 ~ re && $3 > $2 {print}' \
            | LC_ALL=C sort -k1,1V -k2,2n -k3,3n \
            > "$ctss_bed"
        map_file="$BUILD_DIR/${cell}.rep${replicate}.peak_counts.bed"
        "${BEDTOOLS[@]}" map -a "$BUILD_DIR/fantom5.robust_peaks.autosomes.bed9" \
            -b "$ctss_bed" -c 5 -o sum -null 0 > "$map_file"
        maps+=("$map_file")
        libs+=("$library_tags")
        printf '%s\t%s\t%s\t%s\n' "$cell" "$replicate" "$library_tags" "$ctss_file" \
            >> "$BUILD_DIR/library_sizes.tsv"
    done

    active_bed9="$BUILD_DIR/${cell}.CAGEactive.bed9"
    paste "${maps[0]}" \
        <(cut -f10 "${maps[1]}") \
        <(cut -f10 "${maps[2]}") \
        | awk -v l1="${libs[0]}" -v l2="${libs[1]}" -v l3="${libs[2]}" \
            -v threshold="$MIN_TPM" -v min_reps="$MIN_REPS" \
             'BEGIN {OFS="\t"}
             {
                 active = ((($10 / l1 * 1000000) >= threshold) + (($11 / l2 * 1000000) >= threshold) + (($12 / l3 * 1000000) >= threshold))
                 if (active >= min_reps) print $1,$2,$3,$4,$5,$6,$7,$8,$9
             }' > "$active_bed9"

    active="$BUILD_DIR/${cell}.CAGEactive.bed3"
    promoter="$BUILD_DIR/${cell}.CAGEpromoter.bed3"
    distal="$BUILD_DIR/${cell}.CAGEdistal.bed3"
    cut -f1-3 "$active_bed9" | "${BEDTOOLS[@]}" sort -i - | "${BEDTOOLS[@]}" merge -i - > "$active"
    "${BEDTOOLS[@]}" window -u -w 1000 -a "$active" -b "$BUILD_DIR/gencode.v49.transcript_tss.autosomes.bed" \
        | "${BEDTOOLS[@]}" sort -i - | "${BEDTOOLS[@]}" merge -i - > "$promoter"
    "${BEDTOOLS[@]}" window -v -w 1000 -a "$active" -b "$BUILD_DIR/gencode.v49.transcript_tss.autosomes.bed" \
        | "${BEDTOOLS[@]}" sort -i - | "${BEDTOOLS[@]}" merge -i - > "$distal"

    if [[ "$cell" == "HepG2" ]]; then
        fp10="$RUNS_ROOT/beds/FOODIE260818EXT10/FOODIE260818EXT10.HepG2.FOODIE.FP10.hg38.bed3"
    else
        fp10="$RUNS_ROOT/beds/FOODIE260818EXT1020/FOODIE260818EXT1020.${cell}.FOODIE.FP10.hg38.bed3"
    fi
    [[ -s "$fp10" ]] || { echo "Missing FP10 BED: $fp10" >&2; exit 1; }

    for annotation in CAGEactive CAGEpromoter CAGEdistal; do
        cage_bed="$BUILD_DIR/${cell}.${annotation}.bed3"
        intersection="$BUILD_DIR/${cell}.FP10x${annotation}.bed3"
        "${BEDTOOLS[@]}" intersect -a "$fp10" -b "$cage_bed" -wo \
            | awk 'BEGIN {OFS="\t"} {
                start = ($2 > $5 ? $2 : $5)
                end = ($3 < $6 ? $3 : $6)
                if (end > start) print $1, start, end
              }' \
            | "${BEDTOOLS[@]}" sort -i - | "${BEDTOOLS[@]}" merge -i - > "$intersection"
    done
done

printf 'cell\tannotation\tintervals\tbp\tselected\treason\n' > "$QC_MANIFEST"
for cell in K562 GM12878 HepG2; do
    for annotation in CAGEactive CAGEpromoter CAGEdistal FP10xCAGEactive FP10xCAGEpromoter FP10xCAGEdistal; do
        source_file="$BUILD_DIR/${cell}.${annotation}.bed3"
        [[ -s "$source_file" ]] || { echo "Empty annotation: $source_file" >&2; exit 1; }
        read -r intervals bp < <(awk '{n++; bp += $3-$2} END {print n+0, bp+0}' "$source_file")
        if [[ "$annotation" == "FP10xCAGEdistal" ]]; then
            if [[ "$intervals" -lt 100 ]]; then
                reason="below_shared_minimum_of_100_regions"
            else
                reason="excluded_for_balanced_three_cell_comparison"
            fi
            printf '%s\t%s\t%s\t%s\tno\t%s\n' "$cell" "$annotation" "$intervals" "$bp" "$reason" >> "$QC_MANIFEST"
        else
            [[ "$intervals" -ge 100 ]] || { echo "Too few intervals in $source_file" >&2; exit 1; }
            printf '%s\t%s\t%s\t%s\tyes\tpasses_shared_minimum_of_100_regions\n' "$cell" "$annotation" "$intervals" "$bp" >> "$QC_MANIFEST"
        fi
    done
done

printf 'cell\tcell_slug\tannotation\tstem\tsource_file\tsource_intervals\toutput_intervals\toutput_bp\tsha256\n' > "$MANIFEST"
for cell in K562 GM12878 HepG2; do
    for annotation in CAGEactive CAGEpromoter CAGEdistal FP10xCAGEactive FP10xCAGEpromoter; do
        stem="$REPLICATE.${cell}.FANTOM5.${annotation}.hg38"
        source_file="$BUILD_DIR/${cell}.${annotation}.bed3"
        output_file="$BED_DIR/${stem}.bed3"
        [[ -s "$source_file" ]] || { echo "Empty annotation: $source_file" >&2; exit 1; }
        cp -f "$source_file" "$output_file"
        read -r intervals bp < <(awk '{n++; bp += $3-$2} END {print n+0, bp+0}' "$output_file")
        checksum="$(sha256sum "$output_file" | awk '{print $1}')"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$cell" "$cell" "$annotation" "$stem" "$source_file" "$intervals" \
            "$intervals" "$bp" "$checksum" >> "$MANIFEST"
    done
done

date -Is > "$WORK_ROOT/status/prepare.complete"
echo "Prepared 15 analysis annotations: $MANIFEST"
echo "Recorded all 18 candidate annotation sizes: $QC_MANIFEST"
