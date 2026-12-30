#!/usr/bin/env python3
"""Extract existing exact-allele AlphaGenome rows; no inference or model execution."""
import argparse
import csv
import hashlib
import json
from pathlib import Path


def main(args):
    args.out.mkdir(parents=True, exist_ok=True)
    with args.source.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames
        rows = [row for row in reader if row["rsID"] == "rs4332427"]
    assert rows and {row["variant_id"] for row in rows} == {"chr10:24569461:A>G"}
    assert {row["biosample_name"] for row in rows} == {"K562"}
    selected = [row for row in rows if (
        row["gene_name"] in {"ARHGAP21", "PRTFDC1", "GPR158", "LINC01516"}
        or row["transcription_factor"] in {"GATA1", "GATA2"}
        or row["histone_mark"] == "H3K27ac"
        or row["output_type"] in {"ATAC", "DNASE"}
    )]
    with (args.out / "driver_alphagenome_raw_subset.tsv").open("w") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(selected)
    digest = hashlib.sha256()
    with args.source.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    provenance = dict(source=str(args.source.resolve()), sha256=digest.hexdigest(),
                      exact_variant_rows=len(rows), selected_rows=len(selected),
                      prediction_status="existing historical output; not rerun",
                      model_checkpoint="not established by this source table",
                      caution="Quantiles are not P values; RNA predictions do not establish a target gene.")
    (args.out / "alphagenome_extraction_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(json.dumps(provenance, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    main(parser.parse_args())
