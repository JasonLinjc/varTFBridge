#!/usr/bin/env python3
"""Stage verified public resources; aggregate replicate TPM without DE claims."""

import argparse
import csv
import gzip
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
import re
import time
import urllib.parse
import urllib.request


def digest(path, algorithm="sha256"):
    value = hashlib.new(algorithm)
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def write_json(path, value):
    with Path(path).open("x") as handle:
        json.dump(value, handle, indent=2)
        handle.write("\n")


def get_json(url):
    request = urllib.request.Request(url, headers={"Accept": "application/json"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(request, timeout=30) as response:
                return json.load(response)
        except (OSError, ValueError):
            if attempt == 2:
                raise
            time.sleep(2)


def stage(row, root):
    accession = row["accession"]
    metadata = get_json(f"https://www.encodeproject.org/files/{accession}/?format=json")
    assert metadata["accession"] == accession
    assert metadata["status"] == "released"
    assert metadata["assembly"] == "GRCh38"
    assert metadata["md5sum"] == row["md5"]
    assert metadata["file_size"] == int(row["bytes"])
    assert metadata["dataset"].strip("/").split("/")[-1] == row["dataset"]
    if row["role"] == "expression":
        assert metadata["genome_annotation"] == "V29"
        assert metadata["output_type"] == "transcript quantifications"
        assert metadata["biological_replicates"] == [int(row["replicate"])]
        step = metadata["analysis_step_version"]
        step_id = step["@id"] if isinstance(step, dict) else step
        assert "kallisto" in step_id
        suffix = ".tsv"
    else:
        assert metadata["output_type"] == "thresholded element gene links"
        assert any("encode_re2g" in a and "DNaseOnly" in a
                   for a in metadata.get("aliases", []))
        suffix = ".bed.gz"
    dataset = get_json(f"https://www.encodeproject.org/{metadata['dataset'].strip('/')}/?format=json")
    assert dataset["biosample_ontology"]["term_name"] == row["cell"]
    assert not dataset.get("biosample_treatments")
    for label, obj in [(accession, metadata), (row["dataset"], dataset)]:
        destination = root / "metadata" / f"{label}.json"
        if not destination.exists():
            write_json(destination, obj)
    url = metadata["cloud_metadata"]["url"]
    parsed = urllib.parse.urlparse(url)
    assert parsed.scheme == "https" and parsed.hostname == "encode-public.s3.amazonaws.com"
    destination = root / "input" / (accession + suffix)
    if not destination.exists():
        partial = destination.with_name(destination.name + ".partial")
        with urllib.request.urlopen(url, timeout=60) as response, partial.open("xb") as handle:
            while True:
                block = response.read(1024 * 1024)
                if not block:
                    break
                handle.write(block)
        assert partial.stat().st_size == int(row["bytes"])
        assert digest(partial, "md5") == row["md5"]
        partial.rename(destination)
    assert destination.stat().st_size == int(row["bytes"])
    assert digest(destination, "md5") == row["md5"]
    record = dict(row, path=str(destination), sha256=digest(destination), source_url=url)
    print(json.dumps({"verified": accession, "bytes": destination.stat().st_size}), flush=True)
    return record


def read_expression(path):
    records = {}
    controls = {}
    with Path(path).open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        assert {"target_id", "tpm"} <= set(reader.fieldnames)
        for row in reader:
            target, value = row["target_id"], float(row["tpm"])
            assert math.isfinite(value) and value >= 0
            parts = target.split("|")
            if re.fullmatch(r"ERCC-\d{5}", target) or target == "phiX174":
                assert target not in controls
                controls[target] = value
                continue
            assert len(parts) >= 6 and parts[0].startswith("ENST") and parts[1].startswith("ENSG")
            transcript, gene, symbol = parts[0], parts[1].split(".")[0], parts[5]
            assert transcript not in records
            records[transcript] = (gene, symbol, value)
    return records, controls


def write_expression(path, records):
    with path.open("x") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["transcript_id", "gene_id", "gene_name", "tpm"])
        for transcript, (gene, symbol, value) in sorted(records.items()):
            writer.writerow([transcript, gene, symbol, format(value, ".12g")])


def gene_totals(records):
    totals = defaultdict(float)
    for gene, symbol, value in records.values():
        totals[gene] += value
    return totals


def expression_pair(cell, rows, root):
    rows = sorted(rows, key=lambda row: int(row["replicate"]))
    assert [r["replicate"] for r in rows] == ["1", "2"]
    pairs = [read_expression(r["path"]) for r in rows]
    left, right = [p[0] for p in pairs]
    assert left.keys() == right.keys()
    mean = {}
    for transcript, (gene, symbol, value) in left.items():
        assert right[transcript][:2] == (gene, symbol)
        mean[transcript] = (gene, symbol, (value + right[transcript][2]) / 2)
    for label, records in [("rep1", left), ("rep2", right), ("mean", mean)]:
        write_expression(root / "prepared" / f"{cell}.{label}.transcripts.tsv", records)
        with (root / "prepared" / f"{cell}.{label}.genes.tsv").open("x") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["gene_id", "tpm"])
            writer.writerows(sorted(gene_totals(records).items()))
    totals = [gene_totals(x) for x in (left, right)]
    genes = sorted(totals[0])
    x = [math.log1p(totals[0][g]) for g in genes]
    y = [math.log1p(totals[1][g]) for g in genes]
    mx, my = sum(x) / len(x), sum(y) / len(y)
    denominator = math.sqrt(sum((v - mx)**2 for v in x) * sum((v - my)**2 for v in y))
    correlation = sum((a - mx) * (b - my) for a, b in zip(x, y)) / denominator
    detected = [{g for g in genes if t[g] >= 1} for t in totals]
    return {
        "cell": cell, "human_transcripts": len(mean), "stable_genes": len(genes),
        "replicate_log1p_gene_tpm_pearson": correlation,
        "genes_tpm_ge_1": [len(d) for d in detected],
        "genes_tpm_ge_1_jaccard": len(detected[0] & detected[1]) / len(detected[0] | detected[1]),
        "excluded_controls": [p[1] for p in pairs],
        "aggregation": "equal-weight mean of two biological-replicate transcript TPMs",
        "renormalized": False, "differential_expression_test": False,
    }


def check_links(row):
    cells, seen = Counter(), set()
    scores, genes, elements = [], set(), set()
    with gzip.open(row["path"], "rt") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        assert {"#chr", "start", "end", "TargetGene", "TargetGeneEnsemblID",
                "TargetGeneTSS", "CellType", "Score"} <= set(reader.fieldnames)
        for link in reader:
            start, end, tss = (int(link[k]) for k in ("start", "end", "TargetGeneTSS"))
            assert link["#chr"].startswith("chr") and 0 <= start < end and tss >= 0
            assert link["CellType"] == row["cell"]
            assert link["TargetGeneEnsemblID"].startswith("ENSG")
            score = float(link["Score"])
            assert math.isfinite(score) and 0 <= score <= 1
            key = (link["#chr"], start, end, link["TargetGeneEnsemblID"], tss)
            assert key not in seen
            seen.add(key)
            elements.add(key[:3])
            genes.add(key[3])
            scores.append(score)
            cells[link["CellType"]] += 1
    assert scores
    return {"accession": row["accession"], "cells": dict(cells), "rows": len(seen),
            "elements": len(elements), "target_genes": len(genes),
            "score_min": min(scores), "score_max": max(scores),
            "duplicate_link_keys": 0, "coordinate_errors": 0,
            "role": row["role"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--download-only", action="store_true")
    mode.add_argument("--validate-only", action="store_true")
    args = parser.parse_args()
    root = args.root
    for name in ("input", "metadata", "prepared", "results"):
        (root / name).mkdir(exist_ok=True, parents=True)
    if (root / "results" / "resource_validation.json").exists():
        raise FileExistsError("Completed resource validation already exists")
    if args.validate_only:
        inputs = json.loads((root / "results" / "verified_downloads.json").read_text())
        for row in inputs:
            path = Path(row["path"])
            assert path.stat().st_size == int(row["bytes"])
            assert digest(path, "md5") == row["md5"]
            assert digest(path) == row["sha256"]
    else:
        with args.manifest.open() as handle:
            inputs = [stage(row, root) for row in csv.DictReader(handle, delimiter="\t")]
        write_json(root / "results" / "verified_downloads.json", inputs)
    if args.download_only:
        print("DOWNLOADS_COMPLETED", flush=True)
        return
    expression = [
        expression_pair(cell, [r for r in inputs if r["cell"] == cell and
                                r["role"] == "expression"], root)
        for cell in ("K562", "GM12878", "HepG2")
    ]
    links = [check_links(row) for row in inputs if row["role"].startswith("re2g")]
    write_json(root / "results" / "resource_validation.json", {
        "passed_structural_checks": True, "expression": expression, "re2g": links,
        "primary_re2g": {"K562": "ENCFF976OKL", "GM12878": "ENCFF978BWG",
                         "HepG2": "ENCFF775WBY"},
        "alternative_re2g": {"HepG2": "ENCFF960GTR"},
        "claims": "Prepared resources only; no differential expression or cell specificity.",
    })
    print("RESOURCE_VALIDATION_COMPLETED", flush=True)


if __name__ == "__main__":
    main()
