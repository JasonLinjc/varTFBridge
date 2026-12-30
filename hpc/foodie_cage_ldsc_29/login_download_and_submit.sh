#!/usr/bin/env bash
set -euo pipefail

WORK_ROOT="${WORK_ROOT:-/__vartfbridge__/ldsc/FANTOM5_CAGE_FOODIE_FP10_29_260902}"
WORKFLOW_ROOT="${WORKFLOW_ROOT:-/__vartfbridge__/ldsc/FOODIE_latest_260818_LDSC_hg38/workflow/cage29}"
SOURCE_DIR="$WORK_ROOT/source"
STATUS_DIR="$WORK_ROOT/status"
SOURCE_MANIFEST="$WORKFLOW_ROOT/source_manifest.tsv"
GLOBAL_PEAKS_NAME="hg38_fair+new_CAGE_peaks_phase1and2.bed.gz"
GLOBAL_PEAKS_URL="https://fantom.gsc.riken.jp/5/datafiles/reprocessed/hg38_latest/extra/CAGE_peaks/hg38_fair%2Bnew_CAGE_peaks_phase1and2.bed.gz"
DOWNLOAD_CONNECTIONS="${CAGE_DOWNLOAD_CONNECTIONS:-4}"

mkdir -p "$SOURCE_DIR" "$STATUS_DIR"
lock_dir="$STATUS_DIR/launch.lock"
if ! mkdir "$lock_dir" 2>/dev/null; then
    echo "Another CAGE download/submit process is active: $lock_dir" >&2
    exit 1
fi
trap 'rmdir "$lock_dir" 2>/dev/null || true' EXIT

[[ -s "$SOURCE_MANIFEST" ]] || { echo "Missing $SOURCE_MANIFEST" >&2; exit 1; }
if [[ -s "$STATUS_DIR/submission.tsv" ]]; then
    echo "CAGE jobs were already submitted"
    cat "$STATUS_DIR/submission.tsv"
    exit 0
fi

download_one() {
    local url="$1"
    local output="$2"
    if [[ -s "$output" ]] && gzip -t "$output" 2>/dev/null; then
        echo "Reusing $output"
        return
    fi
    local content_length
    content_length="$(curl -fsSIL "$url" | awk 'tolower($1) == "content-length:" {gsub("\\r", "", $2); print $2}' | tail -n 1)"
    if [[ ! "$content_length" =~ ^[0-9]+$ ]] || [[ "$DOWNLOAD_CONNECTIONS" -le 1 ]]; then
        curl -fsSL --retry 20 --retry-all-errors --retry-delay 5 --connect-timeout 30 \
            --continue-at - --output "$output.part" "$url"
        gzip -t "$output.part"
        mv "$output.part" "$output"
        return
    fi

    local parts_dir="${output}.parts"
    local chunk_size=$(( (content_length + DOWNLOAD_CONNECTIONS - 1) / DOWNLOAD_CONNECTIONS ))
    local part start end expected actual
    local pids=()
    mkdir -p "$parts_dir"
    for ((part = 0; part < DOWNLOAD_CONNECTIONS; part++)); do
        start=$((part * chunk_size))
        [[ "$start" -lt "$content_length" ]] || break
        end=$((start + chunk_size - 1))
        [[ "$end" -lt "$content_length" ]] || end=$((content_length - 1))
        expected=$((end - start + 1))
        actual="$(stat -c '%s' "$parts_dir/segment.$part" 2>/dev/null || printf 0)"
        if [[ "$actual" -eq "$expected" ]]; then
            continue
        fi
        curl -fsSL --retry 20 --retry-all-errors --retry-delay 5 --connect-timeout 30 \
            --range "$start-$end" \
            --output "$parts_dir/segment.$part" "$url" &
        pids+=("$!")
    done
    for part in "${pids[@]}"; do
        wait "$part"
    done
    : > "$output.concat"
    for ((part = 0; part < DOWNLOAD_CONNECTIONS; part++)); do
        [[ -s "$parts_dir/segment.$part" ]] || break
        cat "$parts_dir/segment.$part" >> "$output.concat"
    done
    actual="$(stat -c '%s' "$output.concat")"
    [[ "$actual" -eq "$content_length" ]] || {
        echo "Size mismatch for $output: expected $content_length, found $actual" >&2
        exit 1
    }
    gzip -t "$output.concat"
    mv "$output.concat" "$output"
}

download_one "$GLOBAL_PEAKS_URL" "$SOURCE_DIR/$GLOBAL_PEAKS_NAME"

active_downloads=0
while IFS=$'\t' read -r cell replicate accession output_name url; do
    [[ "$cell" == "cell" ]] && continue
    [[ -z "$cell" ]] && continue
    download_one "$url" "$SOURCE_DIR/$output_name" &
    active_downloads=$((active_downloads + 1))
    if [[ "$active_downloads" -ge 3 ]]; then
        wait -n
        active_downloads=$((active_downloads - 1))
    fi
done < "$SOURCE_MANIFEST"
wait

while IFS=$'\t' read -r cell replicate accession output_name url; do
    [[ "$cell" == "cell" ]] && continue
    [[ -z "$cell" ]] && continue
    gzip -t "$SOURCE_DIR/$output_name"
done < "$SOURCE_MANIFEST"

date -Is > "$STATUS_DIR/download.complete"
bash "$WORKFLOW_ROOT/submit_cage29.sh" | tee "$STATUS_DIR/submission.log"
