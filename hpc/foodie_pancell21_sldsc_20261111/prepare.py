"""Inventory the 21 x (29 + 28) raw FOODIE/NDR S-LDSC regressions."""
import csv
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

SHARE = Path("/__vartfbridge__/shared")
DATA = Path("/__vartfbridge__/ldsc")
BENCH = SHARE / "TFBS_calling_benchmarking"
RUNS = BENCH / "BM_sc_data/gwas_trait_validation/runs/ldsc"
PIPELINE = BENCH / "pipeline"
BED = RUNS / "beds/FOODIE260818/manifest.tsv"
BLOOD = DATA / "gwas_munged_29_blood_traits_rmMHC_N408112_20260819"
BIOCHEM = DATA / "gwas_munged_28_biomarkers_rmMHC_20260901"
REFERENCE = Path("/__vartfbridge__/references/public_data/LDSCore_file")
WEIGHTS = REFERENCE / "weights_GRCh38/weights.hm3_noMHC."
FREQ = REFERENCE / "frq_GRCh38/1000G.mac5eur."
ANNOTATIONS = ("FPraw", "NDRraw")
BLOOD_MAP = "baso baso_p eo eo_p hct hgb hlr hlr_p irf lymph:lym lymph_p:lym_p mch mchc mcv mono mono_p mpv mrv mscv neut neut_p pct pdw plt rbc rdw_cv ret ret_p wbc"
METRICS = ("Prop._SNPs", "Prop._h2", "Prop._h2_std_error", "Enrichment", "Enrichment_std_error",
           "Enrichment_p", "Coefficient", "Coefficient_std_error", "Coefficient_z-score")


def load(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    with path.open("x", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def nonempty(path):
    return path.is_file() and path.stat().st_size > 0


def log_for(path):
    return path.with_suffix(".log")


def validated_result(path, task):
    if not all(nonempty(x) for x in (path, log_for(path))):
        return False
    log = log_for(path).read_text(errors="replace")
    stem = task["stem"]
    expected = {
        "h2": task["sumstats"], "ref-ld-chr": str(RUNS / "split_annot" / stem / f"{stem}."),
        "w-ld-chr": str(WEIGHTS), "frqfile-chr": str(FREQ),
    }
    if not all(re.search(rf"--{key}\s+{re.escape(value)}(?:\s|$)", log) for key, value in expected.items()):
        return False
    if "Analysis finished" not in log or not all(f"--{x}" in log for x in ("overlap-annot", "invert-anyway")):
        return False
    raw = load(path)
    custom = [r for r in raw if r["Category"] == f"{stem}L2_0"]
    if len(raw) != 98 or len(custom) != 1 or not all(m in custom[0] for m in METRICS):
        return False
    return True


def plan(work):
    bed = [r for r in load(BED) if r["annotation"] in ANNOTATIONS]
    assert len(bed) == 42 and len({r["cell"] for r in bed}) == 21
    for item in bed:
        stem = item["stem"]
        bed_file = BED.parent / f"{stem}.bed3"
        assert hashlib.sha256(bed_file.read_bytes()).hexdigest() == item["sha256"]
        directory = RUNS / "split_annot" / stem
        for chrom in range(1, 23):
            for suffix in ("l2.ldscore.gz", "l2.M", "l2.M_5_50", "annot"):
                assert nonempty(directory / f"{stem}.{chrom}.{suffix}"), (stem, chrom, suffix)
    bio = sorted(BIOCHEM.glob("*.sumstats.gz"))
    assert len(bio) == 28
    blood = []
    for name in BLOOD_MAP.split():
        source, _, output = name.partition(":")
        blood.append((output or source, BLOOD / f"{source}_EUR_CELL_2020_deMHC.gwas_munged.all.sumstats.gz"))
    assert len(blood) == 29
    traits = {"blood29": blood, "biochemical28": [(x.name.removesuffix(".sumstats.gz"), x) for x in bio]}
    for items in traits.values():
        assert all(nonempty(path) for _, path in items)
    assert (BLOOD / "sample_size_manifest.tsv").is_file()
    source_dirs = sorted((RUNS / "results").glob("FOODIE260818*"))
    historical = {}
    for folder in source_dirs:
        if folder.is_dir():
            for result in folder.glob("*_ldsc.results"):
                historical.setdefault(result.name, []).append(result)
    tasks, missing = [], []
    for panel, entries in traits.items():
        for item in sorted(bed, key=lambda r: (r["cell_slug"], r["annotation"])):
            for trait, sumstats in entries:
                stem = item["stem"]
                filename = f"{trait}_baseline_plus_{stem}_ldsc.results"
                task = {
                    "task_id": len(tasks), "panel": panel, "cell": item["cell"], "cell_slug": item["cell_slug"],
                    "annotation": item["annotation"], "stem": stem, "trait": trait,
                    "sumstats": str(sumstats), "expected_result": str(work / "results" / panel / filename),
                    "prior_result": "", "legacy_incompatible_count": 0,
                }
                candidates = historical.get(filename, [])
                valid = [p for p in candidates if validated_result(p, task)]
                if valid:
                    if len(valid) > 1:
                        def metrics(path):
                            return [r for r in load(path) if r["Category"] == f"{stem}L2_0"][0]
                        assert all(metrics(p) == metrics(valid[0]) for p in valid), valid
                    task["prior_result"] = str(valid[0])
                else:
                    missing.append(task)
                task["legacy_incompatible_count"] = len(candidates) - len(valid)
                tasks.append(task)
    assert len(tasks) == 2394
    write(work / "tasks_all.tsv", tasks)
    write(work / "tasks_missing.tsv", missing)
    for i in range(0, len(missing), 1000):
        write(work / f"batch_{i//1000:02d}.tsv", missing[i:i+1000])
    result = {
        "expected": len(tasks), "reuse": len(tasks)-len(missing), "missing": len(missing),
        "reuse_by_panel": dict(Counter(t["panel"] for t in tasks if t["prior_result"])),
        "missing_by_panel": dict(Counter(t["panel"] for t in missing)),
        "rejected_legacy_candidates": sum(t["legacy_incompatible_count"] for t in tasks),
    }
    (work / "inventory.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    plan(Path(sys.argv[1]))
