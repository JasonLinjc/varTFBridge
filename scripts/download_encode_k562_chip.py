#!/usr/bin/env python3
"""
Download K562 TF ChIP-seq narrowPeak BED files from ENCODE.

Queries the ENCODE REST API for all released TF ChIP-seq experiments
in K562 across ENCODE2/3/4, then downloads IDR thresholded peaks
(narrowPeak) for hg38 (GRCh38). Keeps only the best experiment per TF
by default.

Note: ENCODE2/3 uses output_type="optimal IDR thresholded peaks",
      ENCODE4 uses output_type="IDR thresholded peaks".

Usage:
    python scripts/download_encode_k562_chip.py --out-dir data/TF_ChIP/K562_narrowPeak --metadata-only
    python scripts/download_encode_k562_chip.py --out-dir data/TF_ChIP/K562_narrowPeak --dry-run
    python scripts/download_encode_k562_chip.py --out-dir data/TF_ChIP/K562_narrowPeak
    python scripts/download_encode_k562_chip.py --out-dir data/TF_ChIP/K562_narrowPeak --all-experiments
"""

import argparse
import json
import os
import time
import urllib.request
import urllib.parse
import urllib.error
from collections import defaultdict

ENCODE_BASE = "https://www.encodeproject.org"
HEADERS = {"Accept": "application/json"}


def encode_query(param_list: list[tuple]) -> list:
    """Query ENCODE search API and return all results."""
    url = f"{ENCODE_BASE}/search/?{urllib.parse.urlencode(param_list)}"
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req) as resp:
        data = json.loads(resp.read().decode())
    return data.get("@graph", [])


def get_k562_chip_experiments() -> list:
    """Search for K562 TF ChIP-seq experiments with award.rfa info."""
    print("Querying ENCODE for K562 TF ChIP-seq experiments...")
    params = [
        ("type", "Experiment"),
        ("assay_title", "TF ChIP-seq"),
        ("biosample_ontology.term_name", "K562"),
        ("status", "released"),
        ("assembly", "GRCh38"),
        ("format", "json"),
        ("limit", "all"),
        ("field", "accession"),
        ("field", "target.label"),
        ("field", "target.name"),
        ("field", "award.rfa"),
        ("field", "date_released"),
    ]
    results = encode_query(params)
    print(f"  Found {len(results)} experiments")
    return results


def get_narrowpeak_files() -> list:
    """Get all IDR narrowPeak files for K562 TF ChIP-seq (hg38).

    Queries both output types:
    - "optimal IDR thresholded peaks" (ENCODE2/3 pipeline)
    - "IDR thresholded peaks" with narrowPeak format (ENCODE4 pipeline)
    """
    common_params = [
        ("type", "File"),
        ("file_format", "bed"),
        ("assembly", "GRCh38"),
        ("status", "released"),
        ("biosample_ontology.term_name", "K562"),
        ("assay_title", "TF ChIP-seq"),
        ("format", "json"),
        ("limit", "all"),
        ("field", "accession"),
        ("field", "href"),
        ("field", "dataset"),
        ("field", "file_size"),
        ("field", "file_format_type"),
        ("field", "md5sum"),
        ("field", "output_type"),
    ]

    # ENCODE2/3: "optimal IDR thresholded peaks"
    print("Searching for optimal IDR thresholded peaks (ENCODE2/3)...")
    params_e23 = common_params + [("output_type", "optimal IDR thresholded peaks")]
    files_e23 = encode_query(params_e23)
    print(f"  Found {len(files_e23)} files")

    # ENCODE4: "IDR thresholded peaks" (narrowPeak format)
    print("Searching for IDR thresholded peaks (ENCODE4)...")
    params_e4 = common_params + [
        ("output_type", "IDR thresholded peaks"),
        ("file_format_type", "narrowPeak"),
    ]
    files_e4 = encode_query(params_e4)
    print(f"  Found {len(files_e4)} files")

    # Deduplicate by file accession
    seen = set()
    combined = []
    for f in files_e23 + files_e4:
        acc = f.get("accession", "")
        if acc not in seen:
            seen.add(acc)
            combined.append(f)

    print(f"  Combined (deduplicated): {len(combined)} files")
    return combined


def select_best_per_tf(file_records: list) -> list:
    """Select the best file per TF: prefer ENCODE4, then largest file_size."""
    tf_groups = defaultdict(list)
    for r in file_records:
        tf_groups[r["tf_name"]].append(r)

    selected = []
    for tf, records in sorted(tf_groups.items()):
        # Sort: ENCODE4 first, then by file_size descending
        records.sort(key=lambda x: (
            0 if x["award_rfa"] == "ENCODE4" else 1,
            -x["file_size"],
        ))
        best = records[0]
        best["selected"] = True
        best["alternatives"] = len(records) - 1
        selected.append(best)
        for r in records[1:]:
            r["selected"] = False
            r["alternatives"] = 0

    return selected


def download_file(href: str, out_path: str) -> bool:
    """Download a file from ENCODE."""
    url = f"{ENCODE_BASE}{href}"
    try:
        urllib.request.urlretrieve(url, out_path)
        return True
    except urllib.error.URLError as e:
        print(f"  ERROR downloading {url}: {e}")
        return False


def main():
    parser = argparse.ArgumentParser(
        description="Download K562 TF ChIP-seq narrowPeak from ENCODE (all phases)"
    )
    parser.add_argument("--out-dir", required=True,
                        help="Output directory for narrowPeak files")
    parser.add_argument("--dry-run", action="store_true",
                        help="List files without downloading")
    parser.add_argument("--metadata-only", action="store_true",
                        help="Save metadata TSV only, no downloads")
    parser.add_argument("--all-experiments", action="store_true",
                        help="Download all experiments per TF (default: best per TF)")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)

    # Step 1: Get experiments and build accession -> (TF, award_rfa) map
    experiments = get_k562_chip_experiments()
    exp_info = {}
    for exp in experiments:
        acc = exp.get("accession", "")
        target = exp.get("target", {})
        tf_label = target.get("label", "unknown") if isinstance(target, dict) else "unknown"
        award = exp.get("award", {})
        rfa = award.get("rfa", "unknown") if isinstance(award, dict) else "unknown"
        date = exp.get("date_released", "")
        exp_info[acc] = {"tf_name": tf_label, "award_rfa": rfa, "date_released": date}

    # Step 2: Get narrowPeak files (both ENCODE2/3 and ENCODE4 output types)
    files = get_narrowpeak_files()
    file_records = []
    for f in files:
        dataset = f.get("dataset", "")
        exp_acc = dataset.strip("/").split("/")[-1] if dataset else ""
        info = exp_info.get(exp_acc, {"tf_name": "unknown", "award_rfa": "unknown", "date_released": ""})

        file_records.append({
            "file_accession": f.get("accession", ""),
            "experiment_accession": exp_acc,
            "tf_name": info["tf_name"],
            "award_rfa": info["award_rfa"],
            "date_released": info["date_released"],
            "output_type": f.get("output_type", ""),
            "href": f.get("href", ""),
            "file_size": f.get("file_size", 0),
            "file_format_type": f.get("file_format_type", ""),
            "md5sum": f.get("md5sum", ""),
        })

    file_records.sort(key=lambda x: (x["tf_name"], x["experiment_accession"]))

    # --- Phase breakdown ---
    rfa_counts = defaultdict(int)
    rfa_tfs = defaultdict(set)
    for r in file_records:
        rfa_counts[r["award_rfa"]] += 1
        rfa_tfs[r["award_rfa"]].add(r["tf_name"])

    all_tfs = set(r["tf_name"] for r in file_records)

    print(f"\n{'='*60}")
    print(f"ENCODE phase breakdown ({len(file_records)} total files, {len(all_tfs)} TFs):")
    for rfa in ["ENCODE2", "ENCODE3", "ENCODE4"]:
        cnt = rfa_counts.get(rfa, 0)
        tf_cnt = len(rfa_tfs.get(rfa, set()))
        print(f"  {rfa}: {cnt} files, {tf_cnt} TFs")

    # Overlap summary
    e2 = rfa_tfs.get("ENCODE2", set())
    e3 = rfa_tfs.get("ENCODE3", set())
    e4 = rfa_tfs.get("ENCODE4", set())
    print(f"\nTF overlap:")
    print(f"  E2 only: {len(e2 - e3 - e4)}, E3 only: {len(e3 - e2 - e4)}, E4 only: {len(e4 - e2 - e3)}")
    print(f"  E2∩E3: {len((e2 & e3) - e4)}, E2∩E4: {len((e2 & e4) - e3)}, E3∩E4: {len((e3 & e4) - e2)}")
    print(f"  All three: {len(e2 & e3 & e4)}")
    print(f"  Union: {len(all_tfs)}")
    print(f"{'='*60}")

    # Step 3: Select best per TF (unless --all-experiments)
    if args.all_experiments:
        download_records = file_records
        print(f"\nAll experiments mode: {len(download_records)} files for {len(all_tfs)} TFs")
    else:
        download_records = select_best_per_tf(file_records)
        multi_exp_tfs = [r for r in download_records if r.get("alternatives", 0) > 0]
        # Count by rfa
        rfa_sel = defaultdict(int)
        for r in download_records:
            rfa_sel[r["award_rfa"]] += 1
        print(f"\nBest-per-TF: {len(download_records)} files ({len(multi_exp_tfs)} TFs had multiple experiments)")
        for rfa in ["ENCODE2", "ENCODE3", "ENCODE4"]:
            print(f"  Selected from {rfa}: {rfa_sel.get(rfa, 0)}")

    total_size_mb = sum(r["file_size"] for r in download_records) / 1e6
    print(f"Total download size: {total_size_mb:.1f} MB")

    # Save full metadata TSV
    meta_all_path = os.path.join(args.out_dir, "K562_ChIP_narrowPeak_all_files.tsv")
    with open(meta_all_path, "w") as fh:
        cols = ["file_accession", "experiment_accession", "tf_name", "award_rfa",
                "date_released", "output_type", "href", "file_size", "file_format_type", "md5sum"]
        fh.write("\t".join(cols) + "\n")
        for r in file_records:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"\nFull metadata saved to: {meta_all_path}")

    # Save selected metadata TSV
    meta_path = os.path.join(args.out_dir, "K562_ChIP_narrowPeak_metadata.tsv")
    with open(meta_path, "w") as fh:
        cols = ["file_accession", "experiment_accession", "tf_name", "award_rfa",
                "date_released", "output_type", "href", "file_size", "file_format_type", "md5sum"]
        fh.write("\t".join(cols) + "\n")
        for r in download_records:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"Selected metadata saved to: {meta_path}")

    if args.metadata_only:
        print("\nMetadata-only mode. Done.")
        return

    if args.dry_run:
        print(f"\nDry run — {len(download_records)} files that would be downloaded:")
        for r in download_records:
            size_kb = r["file_size"] / 1e3
            alt = f" (+{r.get('alternatives', 0)} alt)" if r.get("alternatives", 0) else ""
            print(f"  {r['tf_name']}\t{r['file_accession']}\t{size_kb:.0f} KB\t{r['award_rfa']}\t{r['experiment_accession']}{alt}")
        return

    # Step 4: Download files
    print(f"\nDownloading {len(download_records)} files to {args.out_dir}/ ...")
    downloaded = 0
    skipped = 0
    failed = 0
    for i, r in enumerate(download_records, 1):
        fname = f"{r['tf_name']}_{r['experiment_accession']}_{r['file_accession']}.bed.gz"
        out_path = os.path.join(args.out_dir, fname)

        if os.path.exists(out_path):
            skipped += 1
            continue

        print(f"  [{i}/{len(download_records)}] {fname} ...", end=" ", flush=True)
        ok = download_file(r["href"], out_path)
        if ok:
            downloaded += 1
            print("OK")
        else:
            failed += 1
            print("FAILED")

        # Be polite to ENCODE servers
        time.sleep(0.5)

    print(f"\nDone. Downloaded: {downloaded}, Skipped (existing): {skipped}, Failed: {failed}")


if __name__ == "__main__":
    main()
