#!/usr/bin/env python3
"""Share only the reference LD bundle. Keep each GWAS input and QC local."""
import csv
import fcntl
import hashlib
import json
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "workflow"))
import ld_for_locus

HERE = Path(__file__).resolve().parent
SUFFIXES = (".ld", ".snplist", ".variant_qc.tsv", ".log")
FIELDS = ("chromosome", "position", "allele1", "allele2")
BUILD = ld_for_locus.make_ld


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def native_order(prefix, wanted):
    result = {}
    with Path(str(prefix) + ".bim").open() as handle:
        for line in handle:
            chrom, snp, _, pos, a1, a2 = line.split()
            if snp in wanted:
                if snp in result:
                    raise ValueError(f"Duplicate reference ID {snp}")
                result[snp] = [chrom, pos, a1.upper(), a2.upper()]
    if result.keys() != wanted:
        raise ValueError("SNP extraction and native BIM differ")
    return result


def check_summary(loc, extract_ids, native):
    seen = set()
    for row in rows(loc / "summary.raw.tsv"):
        snp = row["rsid"]
        if snp in seen or snp not in native or [row[k] for k in FIELDS] != native[snp]:
            raise ValueError(f"Reference coordinates/ordered alleles differ for {loc.name}: {snp}")
        seen.add(snp)
    if seen != extract_ids:
        raise ValueError(f"Summary and SNP extraction differ for {loc.name}")


def reference(prefix):
    records = [r for r in rows(ROOT / "reference.tsv") if r["path"].startswith(str(prefix) + ".")]
    if len(records) != 3:
        raise ValueError("Incomplete frozen reference metadata")
    for row in records:
        st = Path(row["path"]).stat()
        if (st.st_size, st.st_mtime_ns, st.st_ino) != tuple(int(row[k]) for k in ("bytes", "mtime_ns", "inode")):
            raise ValueError(f"Changed frozen reference: {row['path']}")
    return records


def verify_bundle(bundle, native, requested):
    qc = json.loads((bundle / "ld.log").read_text())
    ids = (bundle / "ld.snplist").read_text().splitlines()
    selected = set(ids)
    if ids != [snp for snp in native if snp in selected]:
        raise ValueError("LD SNP order differs from native BIM")
    if (qc["n"], qc["method"], qc["maf_min"], qc["missingness_max"], qc["requested_variants"], qc["variants"]) != (
            24986, "mean_imputed_centered_normalized_A1_dosage_Gram", 0, .02, requested, len(ids)):
        raise ValueError("LD metadata differs from the frozen fit")
    if [r["rsid"] for r in rows(bundle / "ld.variant_qc.tsv")] != ids:
        raise ValueError("LD QC rows and SNP rows differ")
    if not (bundle / "ld.ld").is_file() or (bundle / "ld.ld").stat().st_size == 0:
        raise ValueError("Missing LD matrix")


def shared_build(prefix, extract, out, maf, geno):
    group_map = {r["locus_id"]: r for r in rows(HERE / "targets.tsv")}
    group = group_map.get(out.parent.name)
    if group is None:
        return BUILD(prefix, extract, out, maf=maf, geno=geno)
    digest = sha(extract)
    if digest != group["sha256"] or (maf, geno) != (0, .02):
        raise ValueError(f"LD cache key mismatch: {extract}")
    refs = reference(prefix)
    key = hashlib.sha256(json.dumps([str(prefix), refs, digest, maf, geno, sha(ROOT / "workflow/make_ld.py")],
                                   sort_keys=True).encode()).hexdigest()
    cache = ROOT / "shared_ld_cache_20261115"
    cache.mkdir(exist_ok=True)
    entry = cache / key
    wanted = set(extract.read_text().splitlines())
    with (cache / (key + ".lock")).open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        hit = entry.is_dir()
        if hit:
            native = json.loads((entry / "native_order.json").read_text())
            check_summary(out.parent, wanted, native)
        else:
            native = native_order(prefix, wanted)
            check_summary(out.parent, wanted, native)
            with tempfile.TemporaryDirectory(dir=cache, prefix=key + ".") as scratch:
                staging = Path(scratch) / "entry"
                staging.mkdir()
                BUILD(prefix, extract, staging / "ld", maf=maf, geno=geno)
                verify_bundle(staging, native, len(wanted))
                (staging / "native_order.json").write_text(json.dumps(native))
                (staging / "reference.json").write_text(json.dumps(refs))
                staging.rename(entry)
        verify_bundle(entry, native, len(wanted))
    for suffix in SUFFIXES:
        Path(str(out) + suffix).symlink_to(entry / ("ld" + suffix))
    (out.parent / "shared_ld_provenance.json").write_text(json.dumps({
        "cache_hit": hit, "cache_entry": str(entry), "extract_sha256": digest,
        "snp_order": "native BIM", "allele_direction": "native A1 dosage",
    }, indent=2) + "\n")


if __name__ == "__main__":
    ld_for_locus.make_ld = shared_build
    loc_root, locus, chrom = sys.argv[1:]
    ld_for_locus.main(Path(loc_root), locus, int(chrom))
