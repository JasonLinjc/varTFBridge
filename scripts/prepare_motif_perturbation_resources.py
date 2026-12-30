#!/usr/bin/env python3
"""Stage five identity-verified DNase peak files for a technical pilot."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import urllib.parse
import urllib.request

from prepare_foodie_three_cell_resources import get_json, digest, write_json

FILES = [
    ("K562", "ENCSR000EOT", 1, "ENCFF821KDJ", 2371334, "bd89bb334f8ad767aab39292e36934a6"),
    ("K562", "ENCSR000EOT", 2, "ENCFF433TIR", 677911, "90426fbf4bfa4620a61bc751bfed7fe2"),
    ("GM12878", "ENCSR000EMT", 1, "ENCFF598KWZ", 561767, "02802ecaf3d6a6d7891f2816bdd42421"),
    ("GM12878", "ENCSR000EMT", 2, "ENCFF073ORT", 779359, "41fe6b32df0fe598fa1decf1b04a0c5c"),
    ("HepG2", "ENCSR000EJV", 1, "ENCFF341XEM", 894066, "2b7d8ced35b2e2479cc6ec5d3a54eb3f"),
]
SYMBOLS = {
    "GATA1", "GATA2", "KLF1", "NFE2", "TAL1::TCF3", "TAL1::GATA1",
    "E2F1", "E2F4", "E2F6", "TFDP1", "NRF1", "CTCF",
}


def main(args):
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out / "metadata").mkdir()
    (args.out / "input").mkdir()
    records = []
    for cell, experiment, rep, acc, size, md5 in FILES:
        url = f"https://www.encodeproject.org/files/{acc}/?format=json"
        m = get_json(url)
        assert m["status"] == "released" and m["assembly"] == "GRCh38"
        assert m["output_type"] == "peaks" and m["file_format_type"] == "narrowPeak"
        assert m["biosample_ontology"]["term_name"] == cell
        assert m["dataset"] == f"/experiments/{experiment}/"
        assert m["biological_replicates"] == [rep]
        assert m["file_size"] == size and m["md5sum"] == md5
        step = m["analysis_step_version"]
        step = step["@id"] if isinstance(step, dict) else step
        assert step == "/analysis-step-versions/dnase-call-hotspots-se-step-v-2-1/"
        write_json(args.out / "metadata" / f"{acc}.json", m)
        exp_path = args.out / "metadata" / f"{experiment}.json"
        if not exp_path.exists():
            e = get_json(f"https://www.encodeproject.org/experiments/{experiment}/?format=json")
            assert e["assay_title"] == "DNase-seq"
            write_json(exp_path, e)
        download = m["cloud_metadata"]["url"]
        parsed = urllib.parse.urlparse(download)
        assert parsed.scheme == "https" and parsed.hostname == "encode-public.s3.amazonaws.com"
        path = args.out / "input" / f"{acc}.bed.gz"
        with urllib.request.urlopen(download, timeout=60) as response, path.open("xb") as handle:
            handle.write(response.read())
        assert path.stat().st_size == size and digest(path, "md5") == md5
        rows = 0
        with gzip.open(path, "rt") as handle:
            for line in handle:
                fields = line.rstrip().split("\t")
                assert len(fields) == 10 and fields[0].startswith("chr")
                assert 0 <= int(fields[1]) < int(fields[2])
                rows += 1
        record = {
            "cell": cell, "replicate": rep, "accession": acc, "dataset": experiment,
            "path": str(path), "bytes": size, "md5": md5, "sha256": digest(path),
            "peaks": rows, "canonical_url": f"https://www.encodeproject.org/files/{acc}/",
            "audit_categories": {
                k: sorted({x["category"] for x in v}) for k, v in m.get("audit", {}).items()
            },
        }
        records.append(record)
        print(json.dumps(record), flush=True)
    identity = list(csv.DictReader(args.identity.open(), delimiter="\t"))
    selected = [r for r in identity if r["identity_status"] == "resolved"
                and r["human_tf_symbols"] in SYMBOLS]
    assert len(selected) == 14 and {r["human_tf_symbols"] for r in selected} == SYMBOLS
    with (args.out / "motif_panel.tsv").open("x") as handle:
        writer = csv.DictWriter(handle, selected[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(selected)
    write_json(args.out / "receipt.json", {
        "files": records, "motif_accessions": len(selected),
        "human_programs": len(SYMBOLS), "identity_sha256": digest(args.identity),
        "claim_boundary": "Exploratory technical pilot; ENCODE warnings retained.",
        "encode_skill_fallback": "Local rest_request.py failed: requests missing; official HTTPS via HPC stdlib.",
    })


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--identity", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    main(p.parse_args())
