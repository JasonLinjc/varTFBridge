#!/usr/bin/env python3
"""Make the signed LD matrix and validate alleles before either model runs."""
import csv
import math
import subprocess
import sys
from pathlib import Path

from freeze import REF, digest, read
from make_ld import make_ld


def main(root, index, loc):
    row = read(root / "loci.tsv")[index]
    assert int(row["index"]) == index
    source = Path(row["source_region"])
    raw, extract = (source / name for name in ("summary.raw.tsv", "variants.extract"))
    assert digest(raw) == row["summary_sha256"] and digest(extract) == row["extract_sha256"], source
    chrom = row["chrom"]
    prefix = REF / f"UKB_Random25K_Euro_Unrelated_chr{chrom}_GEL"
    for r in read(root / "reference.tsv"):
        if not r["path"].startswith(str(prefix) + "."):
            continue
        s = Path(r["path"]).stat()
        assert (s.st_size, s.st_mtime_ns, s.st_ino) == tuple(int(r[k]) for k in ("bytes", "mtime_ns", "inode"))
    # The two source workflows already applied GWAS INFO/MAF and coordinate/allele checks.
    # Retain their reference MAF and missingness settings for all regional SNPs.
    make_ld(prefix, extract, loc / "ld", maf=.01, geno=.02)
    subprocess.run([sys.executable, str(root / "workflow/order_locus_inputs.py"), "--raw-summary", str(raw),
        "--snplist", str(loc / "ld.snplist"), "--ld", str(loc / "ld.ld"), "--output-dir", str(loc)], check=True)
    ordered = read(loc / "summary.tsv")
    fq = read(loc / "ld.variant_qc.tsv")
    assert [r["rsid"] for r in ordered] == [r["rsid"] for r in fq]
    variants = {r["rsid"]: r for r in ordered}
    with Path(str(prefix) + ".bim").open() as f:
        for line in f:
            c, snp, _, pos, a1, a2 = line.split()
            if snp in variants:
                r = variants.pop(snp)
                assert (c, pos, a1.upper(), a2.upper()) == tuple(r[k] for k in ("chromosome","position","allele1","allele2")), snp
    assert not variants
    with (loc / "frequency_qc.tsv").open("x") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["rsid","GWAS_A1_frequency","LD_A1_frequency","absolute_difference","LD_missing_rate"])
        for r, q in zip(ordered, fq):
            x, y = float(r["effect_allele_frequency"]), float(q["ld_a1_frequency"])
            beta, se, z, n = (float(r[k]) for k in ("beta","se","z","n"))
            assert all(map(math.isfinite, (x,y,beta,se,z,n))) and 0 <= x <= 1 and 0 <= y <= 1 and se > 0 and n > 0
            assert math.isclose(beta / se, z, rel_tol=1e-7, abs_tol=1e-9)
            w.writerow([r["rsid"], x, y, abs(x-y), q["missing_rate"]])
    (loc / "prepared.success").touch()


if __name__ == "__main__":
    main(Path(sys.argv[1]), int(sys.argv[2]), Path(sys.argv[3]))
