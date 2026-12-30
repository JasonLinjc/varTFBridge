#!/usr/bin/env python3
"""Signed LD as a mean-imputed genotype Gram matrix (PSD by construction).

BED coding follows https://www.cog-genomics.org/plink/1.9/formats#bed.
Participant genotypes stay in RAM; only aggregate LD and variant QC are saved.
"""
import argparse
import json
from pathlib import Path

import numpy as np


def decode(block, n):
    packed = np.frombuffer(block, dtype=np.uint8)
    codes = ((packed[:, None] >> np.array([0, 2, 4, 6], dtype=np.uint8)) & 3).ravel()[:n]
    return np.array([2., np.nan, 1., 0.])[codes]


def make_ld(prefix, extract, out, maf=.01, geno=.02):
    wanted = extract.read_text().split()
    if len(wanted) != len(set(wanted)):
        raise ValueError("Duplicate extraction IDs")
    wanted = set(wanted)
    with Path(str(prefix)+".fam").open() as handle:
        fam = [line.split() for line in handle]
    if any(r[2:4] != ["0", "0"] for r in fam):
        raise ValueError("This workflow requires the all-founder unrelated reference")
    n = len(fam)
    width = (n+3)//4
    selected = []
    with Path(str(prefix)+".bim").open() as handle:
        for index, line in enumerate(handle):
            row = line.split()
            if row[1] in wanted:
                selected.append((index, row[1]))
    if len(selected) != len(wanted) or len({s for _, s in selected}) != len(selected):
        raise ValueError("Missing or duplicate BIM extraction IDs")
    matrix = np.empty((len(selected), n), dtype=np.float64)
    ids, frequencies, missing_rates = [], [], []
    with Path(str(prefix)+".bed").open("rb") as handle:
        if handle.read(3) != b"\x6c\x1b\x01":
            raise ValueError("Expected variant-major PLINK BED")
        for index, snp in selected:
            handle.seek(3+index*width)
            block = handle.read(width)
            if len(block) != width:
                raise ValueError("Truncated BED")
            x = decode(block, n)
            missing = np.isnan(x)
            missing_rate = float(missing.mean())
            if missing_rate > geno or missing.all():
                continue
            mean = float(np.nanmean(x))
            freq = mean/2
            if min(freq, 1-freq) < maf:
                continue
            x -= mean
            x[missing] = 0  # Mean imputation on the original dosage scale.
            norm = np.linalg.norm(x)
            if norm == 0:
                continue
            matrix[len(ids)] = x/norm
            ids.append(snp)
            frequencies.append(freq)
            missing_rates.append(missing_rate)
    if len(ids) < 2:
        raise ValueError("Fewer than two polymorphic variants after QC")
    matrix = matrix[:len(ids)]
    print(f"Decoded {len(ids)} variants in {n} reference individuals", flush=True)
    R = matrix @ matrix.T
    del matrix
    # BLAS roundoff can produce 1+1e-14 for duplicate genotype vectors.
    # FINEMAP strictly rejects these; clamp only floating-point boundary error.
    if np.max(np.abs(R)) > 1+1e-10:
        raise ValueError("Gram correlations exceed numerical roundoff bounds")
    np.clip(R, -1, 1, out=R)
    np.fill_diagonal(R, 1)
    out.parent.mkdir(parents=True, exist_ok=True)
    # 17 significant digits retain double-precision aggregate correlations.
    np.savetxt(str(out)+".ld", R, fmt="%.17g", delimiter=" ")
    Path(str(out)+".snplist").write_text("".join(s+"\n" for s in ids))
    with Path(str(out)+".variant_qc.tsv").open("w") as handle:
        handle.write("rsid\tld_a1_frequency\tmissing_rate\n")
        for s, f, m in zip(ids, frequencies, missing_rates):
            handle.write(f"{s}\t{f}\t{m}\n")
    qc = dict(method="mean_imputed_centered_normalized_A1_dosage_Gram", n=n,
              variants=len(ids), requested_variants=len(wanted), maf_min=maf,
              missingness_max=geno, numpy_version=np.__version__,
              diagonal_max_error=float(np.max(np.abs(np.diag(R)-1))))
    if len(ids) <= 5000:
        qc["min_eigenvalue"] = float(np.linalg.eigvalsh(R)[0])
        if qc["min_eigenvalue"] < -1e-7:
            raise ValueError("Unexpected non-PSD Gram matrix")
    Path(str(out)+".log").write_text(json.dumps(qc, indent=2)+"\n")
    print(qc, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bfile", type=Path, required=True)
    p.add_argument("--extract", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    make_ld(a.bfile, a.extract, a.out)
