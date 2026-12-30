#!/usr/bin/env python3
"""Inventory benchmark matrices and identify exact inputs eligible for reuse."""
import csv
import hashlib
import json
import sys
from pathlib import Path


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(root, base):
    var = base / "varTFBridge"
    rebuilt = var / "blood29_regenie28_psd_ld_20261112"
    pilot = var / "rsparsepro_psd_pilot_20261112"
    panels = (
        ("blood29_bolt", var / "blood29_matched_regenie_benchmark_hg38_20261111", 87),
        ("other28_regenie", var / "regenie_other28_susie_finemap_hg38_20261111", 84),
        ("biochemical28_regenie", base / "biochemical_28_finemap_compare_hg38_20260902", 79),
    )
    verified_ld = {r["locus_dir"]: rebuilt / "loci" / r["region_hg38"]
                   for r in rows(rebuilt / "ld_comparison.tsv") if float(r["ld_min_eigen_new"]) >= -1e-8}
    recent_finemap = {}
    for branch in ("mpv_full", "monocyte_pct_full", "aorta_full"):
        p = pilot / "branches" / branch
        if (p / "finemap/executed.success").is_file():
            recent_finemap[(p / "ld.ld").resolve()] = p
    selected = []
    for panel, source, expected in panels:
        manifest = rows(source / "run_metadata/benchmark_loci.tsv")
        assert len(manifest) == expected
        for locus in manifest:
            old = source / "loci" / locus["locus_id"]
            snps = (old / "ld.snplist").read_bytes()
            n = len(snps.splitlines())
            assert n == len(set(snps.splitlines())) and 50 <= n <= 15000
            assert all((old / f).stat().st_size for f in (
                "ld.ld", "summary.tsv", "finemap/input.z", "finemap/output.snp",
                "finemap/output.log_sss", "susie/pip.tsv", "susie/diagnostics.tsv"))
            new = verified_ld.get(str(old))
            f_reuse = None
            if new:
                metadata = json.loads((new / "ld.log").read_text())
                assert metadata["n"] == 24986 and metadata["variants"] == n
                assert (new / "ld.snplist").read_bytes() == snps
                f_reuse = recent_finemap.get((new / "ld.ld").resolve())
                if f_reuse and any((old / name).read_bytes() != (f_reuse / name).read_bytes()
                                   for name in ("finemap/input.z", "n_samples.txt")):
                    f_reuse = None
            selected.append(dict(panel=panel, trait=locus["trait"], locus_id=locus["locus_id"],
                                 chrom=locus["chrom"], original=str(old), n_snps=n,
                                 old_ld_method="PLINK_1.9_signed_square", snplist_sha256=sha(old/"ld.snplist"),
                                 summary_sha256=sha(old/"summary.tsv"), finemap_z_sha256=sha(old/"finemap/input.z"),
                                 ld_to_use=str(new) if new else "",
                                 finemap_reuse=str(f_reuse/"finemap") if f_reuse else ""))
    assert len({(r["panel"], r["locus_id"]) for r in selected}) == 250
    # Interleave panels so a single long queue does not monopolize one panel.
    selected.sort(key=lambda r: (r["n_snps"]//3000, r["trait"], r["panel"], r["locus_id"]))
    with (root / "loci.tsv").open("x") as f:
        writer = csv.DictWriter(f, fieldnames=["index", *selected[0]], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(dict(index=i, **r) for i,r in enumerate(selected))
    for panel, _, expected in panels:
        chunk = [r for r in selected if r["panel"] == panel]
        print(panel, expected, "reuse_ld", sum(bool(r["ld_to_use"]) for r in chunk),
              "reuse_finemap", sum(bool(r["finemap_reuse"]) for r in chunk), flush=True)
    print("Estimated aggregate LD text TB, excluding reused loci:",
          sum(r["n_snps"]**2*21 for r in selected if not r["ld_to_use"])/1e12, flush=True)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
