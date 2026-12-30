#!/usr/bin/env python3
"""Create frozen branches on the existing PSD LD and GWAS SNP order."""
import csv
import sys
from pathlib import Path


def main(root, index):
    with (root / "branches.tsv").open() as handle:
        row = list(csv.DictReader(handle, delimiter="\t"))[index]
    source = Path(row["source"])
    output = root / "branches" / row["branch"]
    output.mkdir()
    ids = (source / "ld.snplist").read_text().splitlines()
    assert len(set(ids)) == len(ids)
    drop = set(row["exclude"].split(",")) if row["exclude"] else set()
    assert drop <= set(ids)
    excluded = sorted(ids.index(snp) for snp in drop)
    if excluded:
        starts, stops = [0, *(i+1 for i in excluded)], [*excluded, len(ids)]
        with (source / "ld.ld").open("rb") as old, (output / "ld.ld").open("xb") as new:
            count = 0
            for i, line in enumerate(old):
                count += 1
                if i in excluded:
                    continue
                cells = line.split()
                if len(cells) != len(ids):
                    raise ValueError(f"LD dimension mismatch at row {i+1}")
                new.write(b" ".join(cell for a, b in zip(starts, stops) for cell in cells[a:b]) + b"\n")
        assert count == len(ids)
        (output / "ld.snplist").write_text("".join(snp+"\n" for snp in ids if snp not in drop))
    else:
        for name in ("ld.ld", "ld.snplist"):
            (output / name).symlink_to(source / name)

    with (source / "summary.tsv").open() as handle:
        stats = list(csv.DictReader(handle, delimiter="\t"))
    assert [r["rsid"] for r in stats] == ids
    with (output / "rsparsepro_input.tsv").open("x") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("RSID", "Z"))
        writer.writerows((r["rsid"], r["z"]) for r in stats if r["rsid"] not in drop)
    print(row["branch"], len(ids)-len(drop), "variants", flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]), int(sys.argv[2]))
