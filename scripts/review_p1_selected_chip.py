#!/usr/bin/env python3
"""Bounded selected-collection K562 ChIP check; no genome-wide join or downloads."""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path


def main(args):
    data = json.loads(args.evidence.read_text())
    targets, tfs = {}, set()
    for candidate in data:
        for cell in candidate["p1_cells"]:
            if cell["cell"] != "K562":
                continue
            proteins = {p for label in cell["p1_tfs"] for p in label.split("::")}
            if candidate["rsid"] == "rs144204502":
                proteins.update(["E2F1", "E2F3", "E2F4", "E2F7"])
            if candidate["rsid"] == "rs57565032":
                proteins.add("CTCF")  # Specific competing mechanism in Sadowski 2019.
            targets[candidate["rsid"]] = (candidate["variant_key"], proteins)
            tfs.update(proteins)
    with (args.chip / "K562_ChIP_narrowPeak_metadata.tsv").open() as handle:
        metadata = list(csv.DictReader(handle, delimiter="\t"))
    chosen = [r for r in metadata if r["tf_name"] in tfs]
    matches, availability = [], []
    for rsid, (key, proteins) in targets.items():
        for tf in sorted(proteins):
            files = [r for r in chosen if r["tf_name"] == tf]
            availability.append(dict(rsid=rsid, tf=tf, selected_files=len(files)))
    for record in chosen:
        tf = record["tf_name"]
        path = args.chip / record["award_rfa"] / f"{tf}_{record['experiment_accession']}_{record['file_accession']}.bed.gz"
        if not path.exists():
            continue
        assert hashlib.md5(path.read_bytes()).hexdigest() == record["md5sum"]
        relevant = []
        for rsid, (key, proteins) in targets.items():
            if tf in proteins:
                chrom, pos, allele = key.split(":")
                relevant.append((rsid, "chr" + chrom, int(pos)-1, len(allele.split(">")[0])))
        with gzip.open(path, "rt") as handle:
            for line in handle:
                fields = line.rstrip().split("\t")
                if len(fields) < 3:
                    continue
                start, end = int(fields[1]), int(fields[2])
                for rsid, chrom, pos, width in relevant:
                    if fields[0] == chrom and start <= pos and pos+width <= end:
                        matches.append(dict(rsid=rsid, tf=tf, file=record["file_accession"],
                                            experiment=record["experiment_accession"],
                                            start0=start, end0=end, md5_verified=True,
                                            metadata_status=record.get("status", "not_in_local_metadata"),
                                            output_type=record["output_type"],
                                            url="https://www.encodeproject.org/"+record["file_accession"]+"/"))
    args.out.write_text(json.dumps(dict(
        matches=matches, availability=availability, scope="selected existing K562 peak collection only",
        limitation="Local metadata/hash and full-REF-span peak overlap; not a new antibody or live ENCODE review, not allele-specific binding. Missing file/peak is not biological absence."
    ), indent=2) + "\n")
    for rsid in targets:
        print(rsid, sorted({m['tf'] for m in matches if m['rsid']==rsid}), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--evidence", type=Path, required=True)
    p.add_argument("--chip", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    main(p.parse_args())
