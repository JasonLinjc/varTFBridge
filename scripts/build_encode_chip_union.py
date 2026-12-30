#!/usr/bin/env python3
"""Build a current ENCODE TF ChIP-seq peak union for one cell line."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import shutil
import subprocess
import tempfile
import time
import urllib.parse
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


ENCODE_ROOT = "https://www.encodeproject.org"
PEAK_PRIORITIES = (
    "optimal IDR thresholded peaks",
    "conservative IDR thresholded peaks",
    "IDR thresholded peaks",
)
AUTOSOMES = {f"chr{chrom}" for chrom in range(1, 23)}
FILE_FIELDS = (
    "accession",
    "dataset",
    "output_type",
    "date_created",
    "href",
    "target.label",
    "biological_replicates",
    "origin_batches",
    "analysis_step_version.name",
    "file_size",
    "md5sum",
)


def encode_search(params: list[tuple[str, str]]) -> list[dict[str, Any]]:
    query = urllib.parse.urlencode([*params, ("format", "json"), ("limit", "all")])
    request = urllib.request.Request(
        f"{ENCODE_ROOT}/search/?{query}",
        headers={"Accept": "application/json", "User-Agent": "varTFBridge/1.0"},
    )
    with urllib.request.urlopen(request, timeout=180) as response:
        payload = json.load(response)
    if payload.get("total", len(payload.get("@graph", []))) != len(payload.get("@graph", [])):
        raise RuntimeError("ENCODE search returned an incomplete result set")
    return payload.get("@graph", [])


def query_experiments(cell: str) -> list[dict[str, Any]]:
    return encode_search(
        [
            ("type", "Experiment"),
            ("assay_title", "TF ChIP-seq"),
            ("biosample_ontology.term_name", cell),
            ("status", "released"),
        ]
    )


def query_peak_files(cell: str, output_type: str) -> list[dict[str, Any]]:
    params = [
        ("type", "File"),
        ("assay_title", "TF ChIP-seq"),
        ("biosample_ontology.term_name", cell),
        ("status", "released"),
        ("assembly", "GRCh38"),
        ("file_format", "bed"),
        ("output_type", output_type),
    ]
    params.extend(("field", field) for field in FILE_FIELDS)
    return encode_search(params)


def dataset_accession(file_record: dict[str, Any]) -> str:
    return str(file_record["dataset"]).strip("/").split("/")[-1]


def select_files(
    experiments: list[dict[str, Any]],
    files_by_type: dict[str, list[dict[str, Any]]],
    cell: str,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    expected_summary = f"Homo sapiens {cell}"
    eligible = {
        experiment["accession"]: experiment
        for experiment in experiments
        if experiment.get("biosample_summary") == expected_summary
    }
    candidates: dict[str, dict[str, list[dict[str, Any]]]] = {}
    for output_type, records in files_by_type.items():
        for record in records:
            accession = dataset_accession(record)
            if accession in eligible:
                candidates.setdefault(accession, {}).setdefault(output_type, []).append(
                    record
                )

    selected: list[dict[str, Any]] = []
    missing: list[dict[str, Any]] = []
    for experiment_accession, experiment in sorted(eligible.items()):
        choice = None
        for output_type in PEAK_PRIORITIES:
            records = candidates.get(experiment_accession, {}).get(output_type, [])
            if records:
                choice = max(
                    records,
                    key=lambda record: (
                        str(record.get("date_created", "")),
                        str(record.get("accession", "")),
                    ),
                )
                break
        if choice is None:
            missing.append(experiment)
            continue
        target = experiment.get("target") or {}
        selected.append(
            {
                "experiment": experiment_accession,
                "target": target.get("label", ""),
                "biosample_summary": experiment.get("biosample_summary", ""),
                "lab": (experiment.get("lab") or {}).get("title", ""),
                "project": (experiment.get("award") or {}).get("project", ""),
                "file_accession": choice["accession"],
                "output_type": choice["output_type"],
                "date_created": choice.get("date_created", ""),
                "analysis_step": (choice.get("analysis_step_version") or {}).get(
                    "name", ""
                ),
                "biological_replicates": ",".join(
                    map(str, choice.get("biological_replicates", []))
                ),
                "origin_batches": ",".join(choice.get("origin_batches", [])),
                "file_size": choice.get("file_size", ""),
                "md5sum": choice.get("md5sum", ""),
                "download_url": urllib.parse.urljoin(ENCODE_ROOT, choice["href"]),
            }
        )
    return selected, missing


def md5sum(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download(record: dict[str, Any], download_dir: Path,
             cache: dict[str, Path] | None = None) -> Path:
    destination = download_dir / f"{record['file_accession']}.bed.gz"
    expected_md5 = str(record["md5sum"])
    if destination.is_file() and md5sum(destination) == expected_md5:
        return destination
    cached = (cache or {}).get(str(record["file_accession"]))
    if cached is not None and md5sum(cached) == expected_md5:
        shutil.copyfile(cached, destination)
        return destination
    temporary = destination.with_suffix(destination.suffix + ".tmp")
    last_error: Exception | None = None
    for attempt in range(1, 6):
        request = urllib.request.Request(
            str(record["download_url"]),
            headers={"User-Agent": "varTFBridge/1.0"},
        )
        try:
            temporary.unlink(missing_ok=True)
            with urllib.request.urlopen(
                request, timeout=300
            ) as response, temporary.open("wb") as output_handle:
                shutil.copyfileobj(response, output_handle)
            break
        except (OSError, TimeoutError, urllib.error.URLError) as error:
            last_error = error
            temporary.unlink(missing_ok=True)
            if attempt == 5:
                raise RuntimeError(
                    f"Download failed after {attempt} attempts for "
                    f"{record['file_accession']}"
                ) from last_error
            time.sleep(2**attempt)
    else:
        raise RuntimeError(f"Download failed for {record['file_accession']}")
    observed_md5 = md5sum(temporary)
    if observed_md5 != expected_md5:
        temporary.unlink(missing_ok=True)
        raise RuntimeError(
            f"MD5 mismatch for {record['file_accession']}: "
            f"expected {expected_md5}, observed {observed_md5}"
        )
    temporary.replace(destination)
    return destination


def count_lines(path: Path) -> int:
    with path.open("rb") as handle:
        return sum(1 for _ in handle)


def gzip_file(source: Path, destination: Path) -> None:
    with source.open("rb") as input_handle, gzip.open(destination, "wb") as output_handle:
        shutil.copyfileobj(input_handle, output_handle)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cell", default="GM12878")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--download-workers", type=int, default=8)
    parser.add_argument("--cache-dir", type=Path)
    parser.add_argument("--reuse-query-snapshot", action="store_true",
                        help="Resume the saved query after a download failure; do not re-query")
    args = parser.parse_args()

    if shutil.which("bedtools") is None:
        raise RuntimeError("bedtools must be available on PATH")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    download_dir = args.output_dir / "selected_files"
    download_dir.mkdir(exist_ok=True)

    snapshot_path = args.output_dir / "query_snapshot.json"
    if args.reuse_query_snapshot:
        with snapshot_path.open() as handle:
            snapshot = json.load(handle)
        if snapshot["cell"] != args.cell:
            raise ValueError("Snapshot cell does not match requested cell")
        experiments, files_by_type = snapshot["experiments"], snapshot["files_by_type"]
    else:
        print(f"Querying current ENCODE records for {args.cell} ...", flush=True)
        experiments = query_experiments(args.cell)
        files_by_type = {}
        for output_type in PEAK_PRIORITIES:
            files_by_type[output_type] = query_peak_files(args.cell, output_type)
            print(f"{args.cell}: {len(files_by_type[output_type])} {output_type} files", flush=True)
        snapshot = {"cell": args.cell, "query_time": datetime.now(timezone.utc).isoformat(),
                    "experiments": experiments, "files_by_type": files_by_type}
        with snapshot_path.open("w") as handle:
            json.dump(snapshot, handle)
    selected, missing = select_files(experiments, files_by_type, args.cell)
    if not selected:
        raise RuntimeError(f"No eligible {args.cell} TF ChIP-seq peak files found")

    manifest_path = args.output_dir / "manifest.tsv"
    manifest_columns = tuple(selected[0])
    with manifest_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=manifest_columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(selected)

    missing_path = args.output_dir / "experiments_without_selected_peaks.tsv"
    with missing_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(("experiment", "target", "biosample_summary"))
        for experiment in missing:
            writer.writerow(
                (
                    experiment.get("accession", ""),
                    (experiment.get("target") or {}).get("label", ""),
                    experiment.get("biosample_summary", ""),
                )
            )

    excluded = [e for e in experiments if e.get("biosample_summary") != f"Homo sapiens {args.cell}"]
    with (args.output_dir / "experiments_excluded_biosample.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(("experiment", "target", "biosample_summary"))
        for experiment in excluded:
            writer.writerow((experiment["accession"], (experiment.get("target") or {}).get("label", ""),
                             experiment.get("biosample_summary", "")))
    cache = {}
    if args.cache_dir:
        for path in args.cache_dir.rglob("*.bed.gz"):
            accession = path.name.removesuffix(".bed.gz").split("_")[-1]
            if accession.startswith("ENCFF"):
                cache[accession] = path
    print(f"Downloading/checking {len(selected)} selected {args.cell} peak files ...", flush=True)
    downloaded = []
    with ThreadPoolExecutor(max_workers=args.download_workers) as executor:
        for index, path in enumerate(executor.map(lambda r: download(r, download_dir, cache), selected), 1):
            downloaded.append(path)
            if index % 25 == 0 or index == len(selected):
                print(f"{args.cell}: verified {index}/{len(selected)} peak files", flush=True)

    with tempfile.TemporaryDirectory(
        prefix=f"encode_{args.cell.lower()}_chip_", dir=args.output_dir
    ) as temporary_dir:
        temporary = Path(temporary_dir)
        raw = temporary / "all_selected_peaks.bed"
        sorted_peaks = temporary / "all_selected_peaks.sorted.bed"
        union = temporary / "union.bed"
        peak_count = 0
        with raw.open("w", encoding="utf-8") as output_handle:
            for record, peak_path in zip(selected, downloaded):
                with gzip.open(peak_path, "rt") as input_handle:
                    for line in input_handle:
                        if not line or line.startswith("#"):
                            continue
                        fields = line.rstrip("\n").split("\t")
                        if (
                            len(fields) >= 3
                            and fields[0] in AUTOSOMES
                            and fields[1].isdigit()
                            and fields[2].isdigit()
                            and int(fields[2]) > int(fields[1])
                        ):
                            output_handle.write(
                                "\t".join(
                                    fields[:3]
                                    + [
                                        str(record["target"]),
                                        str(record["experiment"]),
                                        str(record["file_accession"]),
                                        str(record["output_type"]),
                                    ]
                                )
                                + "\n"
                            )
                            peak_count += 1

        with sorted_peaks.open("wb") as output_handle:
            subprocess.run(
                ["bedtools", "sort", "-i", str(raw)],
                check=True,
                stdout=output_handle,
            )
        with union.open("wb") as output_handle:
            subprocess.run(
                ["bedtools", "merge", "-i", str(sorted_peaks)],
                check=True,
                stdout=output_handle,
            )

        peaks_gz = args.output_dir / (
            f"{args.cell}.ENCODE.TF_ChIP.latest.GRCh38.peaks.bed.gz"
        )
        union_gz = args.output_dir / (
            f"{args.cell}.ENCODE.TF_ChIP.latest.GRCh38.union.bed.gz"
        )
        gzip_file(sorted_peaks, peaks_gz)
        gzip_file(union, union_gz)
        union_intervals = count_lines(union)
        with union.open(encoding="utf-8") as handle:
            union_bp = sum(
                int(fields[2]) - int(fields[1])
                for fields in (line.rstrip("\n").split("\t") for line in handle)
            )

    query_time = snapshot["query_time"]
    output_counts: dict[str, int] = {}
    for record in selected:
        key = str(record["output_type"])
        output_counts[key] = output_counts.get(key, 0) + 1
    readme_path = args.output_dir / "README.md"
    readme_path.write_text(
        "\n".join(
            [
                f"# Current ENCODE {args.cell} TF ChIP-seq peaks",
                "",
                f"ENCODE queried: `{query_time}`",
                "",
                "Selection:",
                "",
                "- released TF ChIP-seq experiments;",
                f"- biosample summary exactly `Homo sapiens {args.cell}`;",
                "- GRCh38 BED peak files;",
                "- one latest processed file per experiment within the highest-priority available output type; and",
                "- priority: optimal IDR, conservative IDR, then IDR thresholded peaks.",
                "",
                f"Selected experiments/files: **{len(selected)}**",
                f"Unique TF targets: **{len({record['target'] for record in selected})}**",
                f"Experiments without a selected reproducible peak file: **{len(missing)}**",
                f"Experiments excluded by biosample-summary matching: **{len(excluded)}**",
                f"Autosomal peak records: **{peak_count}**",
                f"Merged autosomal union intervals: **{union_intervals}**",
                f"Merged autosomal union bp: **{union_bp}**",
                "",
                "Selected output types:",
                "",
                *[f"- {key}: {value}" for key, value in output_counts.items()],
                "",
                "`manifest.tsv` provides experiment, target, file accession, processing",
                "date, checksum, and direct ENCODE download URL for every selected file.",
                "The historical `encRegTfbsClusteredWithCells` file is retained separately",
                "and is not an input to this current ENCODE union.",
                "",
            ]
        ),
        encoding="utf-8",
    )

    print(f"Selected experiments: {len(selected)}")
    print(f"Unique TF targets: {len({record['target'] for record in selected})}")
    print(f"Autosomal peak records: {peak_count}")
    print(f"Merged autosomal intervals: {union_intervals}")
    print(f"Manifest: {manifest_path}")
    print(f"Union: {union_gz}")


if __name__ == "__main__":
    main()
