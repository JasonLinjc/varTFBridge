#!/usr/bin/env python3
"""Freeze the authorized 8,304 inputs and assess 944 large regions."""
import csv
import hashlib
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path("/__vartfbridge__/work/varTFBridge")
AUDIT = ROOT / "foodie82_ld_reuse_audit_20261113/inventory/deduplicated_fit_review.tsv"
SHA = "d2ccd9b1274e28d44034410a19a4b8c96fd2b511a451eba42b97ddb76617fbd1"
REF = ROOT.parent.parent / "databases/GWAS/hg38/UKB_Random25K_Euro"
BEDS = ROOT.parent.parent / "TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc/beds/FOODIE260818"
FASTA = ROOT.parent.parent / "databases/golden_path_hg38/hg38.fa"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    with path.open("x") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def freeze(row):
    loc = Path(row["source_region"])
    raw, extract = (loc / n for n in ("summary.raw.tsv", "variants.extract"))
    raw_data, id_data = raw.read_bytes(), extract.read_bytes()
    ids = id_data.splitlines()
    assert len(ids) == len(set(ids)) == int(row["n_variants_raw"]), loc
    return dict(row, summary_sha256=hashlib.sha256(raw_data).hexdigest(),
                extract_sha256=hashlib.sha256(id_data).hexdigest())


def main(out):
    assert digest(AUDIT) == SHA
    rows = read(AUDIT)
    fits = [r for r in rows if r["action"] == "new_unified_fit_footprint_SNV"]
    assert len(fits) == 8304 and all(50 <= int(r["n_variants_raw"]) <= 15000 for r in fits)
    assert len({(r["panel"], r["trait"], r["locus_id"]) for r in fits}) == len(fits)
    large = [r for r in rows if int(r["n_variants_raw"]) > 15000 and r["example_variant"]]
    assert len(large) == 944
    assess = []
    for row in large:
        n = int(row["n_variants_raw"])
        assess.append(dict(row, raw_square_ld_GiB=round(8 * n * n / 2**30, 3),
                           raw_text_ld_estimated_GiB=round(21 * n * n / 2**30, 3),
                           dosage_workspace_GiB=round(8 * n * 24986 / 2**30, 3),
                           assessment="15k_to_30k_existing_capacity_range" if n <= 30000
                           else "above_30k_region_boundary_and_memory_review"))
    write(out / "large_region_assessment.tsv", assess)
    refs = []
    for chrom in range(1, 23):
        for suffix in ("bed", "bim", "fam"):
            p = REF / f"UKB_Random25K_Euro_Unrelated_chr{chrom}_GEL.{suffix}"
            st = p.stat()
            refs.append(dict(path=str(p), bytes=st.st_size, mtime_ns=st.st_mtime_ns, inode=st.st_ino))
    write(out / "reference.tsv", refs)
    beds = [r for r in read(BEDS / "manifest.tsv") if r["annotation"] == "FPraw"]
    assert len(beds) == len({r["cell"] for r in beds}) == 21
    for row in beds:
        p = BEDS / (row["stem"] + ".bed3")
        assert digest(p) == row["sha256"], p
    write(out / "footprints.tsv", [dict(cell=r["cell"], sha256=r["sha256"],
                                      path=str(BEDS / (r["stem"] + ".bed3"))) for r in beds])
    with ThreadPoolExecutor(max_workers=8) as pool:
        fits = list(pool.map(freeze, fits))
    fits.sort(key=lambda r: (int(r["n_variants_raw"]), r["panel"], r["trait"], r["locus_id"]))
    for i, r in enumerate(fits):
        r["index"] = i
    write(out / "loci.tsv", fits)
    pilots = []
    for panel in sorted({r["panel"] for r in fits}):
        subset = [r for r in fits if r["panel"] == panel]
        pilots.extend([subset[len(subset) // 8], subset[len(subset) // 2], subset[-1]])
    (out / "pilot.tsv").write_text("index\n" + "".join(f"{r['index']}\n" for r in pilots))
    rest = [r for r in fits if r["index"] not in {p["index"] for p in pilots}]
    # Interleave size bands across waves. Bundles retain similar matrix sizes.
    for i in range(8):
        members = rest[i::8]
        bundles = [",".join(str(r["index"]) for r in members[j:j+6]) for j in range(0, len(members), 6)]
        (out / f"batch_{i:02}.tsv").write_text("indices\n" + "\n".join(bundles) + "\n")
    assert len(rest) + len(pilots) == 8304
    (out / "freeze.json").write_text(json.dumps(dict(source=str(AUDIT), sha256=SHA, fits=len(fits),
        pilot=len(pilots), batches=8, large_assessment=len(large),
        fasta=str(FASTA), fasta_fai_sha256=digest(Path(str(FASTA)+".fai")),
        ld_text_upper_estimate_bytes=sum(21*int(r["n_variants_raw"])**2 for r in fits)), indent=2) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
