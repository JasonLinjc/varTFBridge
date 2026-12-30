#!/usr/bin/env python3
"""Freeze original association inputs and build or reuse matching signed PSD LD."""
import csv
import hashlib
from pathlib import Path
import sys

from make_ld import make_ld


def main(root, index):
    with (root/"loci.tsv").open() as f:
        task=list(csv.DictReader(f, delimiter="\t"))[index]
    assert int(task["index"]) == index
    old=Path(task["original"])
    d=root/"loci"/task["panel"]/task["locus_id"]
    d.mkdir(parents=True)
    inputs={"ld.snplist":"snplist_sha256", "summary.tsv":"summary_sha256",
            "finemap/input.z":"finemap_z_sha256"}
    for file, digest in inputs.items():
        p=old/file
        assert hashlib.sha256(p.read_bytes()).hexdigest()==task[digest]
    with (old/"finemap/master").open() as f:
        previous=next(csv.DictReader(f, delimiter=";"))
    d_summary=d/"summary.tsv"
    d_summary.symlink_to(old/"summary.tsv")
    if task["ld_to_use"]:
        source=Path(task["ld_to_use"])
        for name in ("ld.ld","ld.snplist","ld.log","ld.variant_qc.tsv"):
            (d/name).symlink_to(source/name)
    else:
        reference=root/"reference"/f"UKB_Random25K_Euro_Unrelated_chr{task['chrom']}_GEL"
        # The list already passed the original panel's MAF/missingness screen.
        make_ld(reference, old/"ld.snplist", d/"ld", maf=0, geno=1)
    assert (d/"ld.snplist").read_bytes()==(old/"ld.snplist").read_bytes()
    assert (d/"ld.ld").stat().st_size>0
    if task["finemap_reuse"]:
        (d/"finemap").symlink_to(Path(task["finemap_reuse"]), target_is_directory=True)
    else:
        fdir=d/"finemap"
        fdir.mkdir()
        (fdir/"input.z").symlink_to(old/"finemap/input.z")
        new={**previous, "z":str(fdir/"input.z"), "ld":str(d/"ld.ld"),
             **{key:str(fdir/f"output.{key}") for key in ("snp","config","cred","log")}}
        with (fdir/"master").open("x") as f:
            writer=csv.DictWriter(f,fieldnames=list(previous),delimiter=";",lineterminator="\n")
            writer.writeheader()
            writer.writerow(new)
    (d/"prepared.success").touch()


if __name__ == "__main__":
    main(Path(sys.argv[1]),int(sys.argv[2]))
