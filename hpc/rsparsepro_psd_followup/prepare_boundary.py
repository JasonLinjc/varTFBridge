#!/usr/bin/env python3
"""Extend only the right edge of the monocyte locus by 500 kb."""
import csv
import gzip
import re
import subprocess
import sys
from pathlib import Path

from make_ld import make_ld


def main(root, pilot, harmonized, reference):
    old = pilot / "branches/monocyte_pct_full"
    ids = (old / "ld.snplist").read_text().splitlines()
    source = (old / "ld.ld").resolve().parent.name
    _, end = map(int, re.search(r"_chr1_(\d+)_(\d+)$", source).groups())
    with (old / "summary.tsv").open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        old_rows = list(reader)
        fields = reader.fieldnames
    assert [r["rsid"] for r in old_rows] == ids
    extension = 500_000
    added = []
    with gzip.open(harmonized, "rt") as f:
        reader = csv.DictReader(f, delimiter="\t")
        assert reader.fieldnames == fields
        for row in reader:
            if int(row["chromosome"]) > 1 or int(row["position"]) > end + extension:
                break
            if end < int(row["position"]) <= end+extension:
                added.append(row)
    combined = old_rows + added
    assert added and len({r["rsid"] for r in combined}) == len(combined)
    root.mkdir(exist_ok=True)
    with (root/"summary.raw.tsv").open("x") as f:
        writer = csv.DictWriter(f,fieldnames=fields,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(combined)
    (root/"variants.extract").write_text("".join(r["rsid"]+"\n" for r in combined))
    make_ld(reference, root/"variants.extract", root/"ld")
    new_ids = (root/"ld.snplist").read_text().splitlines()
    original_set = set(ids)
    if [s for s in new_ids if s in original_set] != ids:
        raise ValueError("Expanded branch changed the original SNP membership or order")
    if len(new_ids) <= len(ids):
        raise ValueError("Expanded branch has no added SNPs after LD QC")
    subprocess.run([sys.executable, str(Path(__file__).parent/"order_locus_inputs.py"),
                    "--raw-summary",str(root/"summary.raw.tsv"),
                    "--snplist",str(root/"ld.snplist"),"--ld",str(root/"ld.ld"),
                    "--output-dir",str(root)],check=True)
    with (root/"finemap/master").open() as f:
        original = next(csv.DictReader(f,delimiter=";"))
    assert (old/"n_samples.txt").read_text()==(root/"n_samples.txt").read_text()
    with (root/"cap_tasks.tsv").open("x") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(("index","cap","replicate"))
        for i in range(3):
            d=root/"cap_runs"/f"k20_rep{i+1}"
            d.mkdir(parents=True)
            record = {**original, **{k:str(d/f"output.{k}") for k in ("snp","config","cred","log")}}
            with (d/"master").open("x") as h:
                writer=csv.DictWriter(h,fieldnames=list(original),delimiter=";",lineterminator="\n")
                writer.writeheader()
                writer.writerow(record)
            w.writerow((i,20,i+1))
    print(f"Extended chr1 right edge from {end} to {end+extension}. Retained {len(ids)} old SNPs and {len(new_ids)-len(ids)} additional SNPs.")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
