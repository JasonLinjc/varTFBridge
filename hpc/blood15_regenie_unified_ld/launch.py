#!/usr/bin/env python3
"""Freeze and submit the 15 newly sourced REGENIE traits."""
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

BASE = Path("/__vartfbridge__/work")
PROJECT = BASE / "varTFBridge"
UPLOAD = PROJECT / "blood29_regenie_additional15_source_20261113"
ERY = BASE / "mch_regenie_clump_susie_finemap_hg38_20260918" / "workflow"
COMPARISON = PROJECT / "foodie82_unified_ld_20261113"
SLURM = Path("/__vartfbridge__/slurm")
TRAITS = set("WBC Neutrophill NP Lymphocyte LP Monocyte MP Eosinophill EP Basophill BP Platelet_count MPV PDW Platelet_crit".split())
REUSE = ("prepare.py", "harmonization.py", "prepare_mch.py", "clump_mch.py",
         "make_ld.py", "ld_for_locus.py", "order_locus_inputs.py", "run_susie.R", "locus.sh",
         "submit_mch.py", "launch_clump.py")
PYTHON = "/__vartfbridge__/shared/software/Miniconda3/bin/python"


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, data, columns):
    with path.open("x") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def submit(root, stage, *, partition, cores, memory, time, array="", dep="", args=()):
    cmd = [str(SLURM / "sbatch"), "--parsable", "--no-requeue",
           f"--chdir={root}", f"--partition={partition}", f"--cpus-per-task={cores}",
           f"--mem={memory}", f"--time={time}", f"--job-name=rg15_{stage}",
           f"--output={root}/logs/{stage}.%A_%a.log"]
    if array:
        cmd.append(f"--array={array}")
    if dep:
        cmd.extend((f"--dependency={dep}", "--kill-on-invalid-dep=yes"))
    cmd.extend((str(root / "workflow/job.sh"), str(root), stage, *args))
    job = subprocess.check_output(cmd, text=True).strip().split(";")[0]
    if not job.isdigit():
        raise RuntimeError(f"Inspect scheduler for ambiguous submission: {job}")
    with (root / "jobs.tsv").open("a") as handle:
        handle.write(f"{stage}\t{job}\t{dep}\t{array}\t{cores}\t{memory}\t{time}\n")
    print(stage, job, flush=True)
    return job


def freeze(root):
    workflow = root / "workflow"
    sources = rows(UPLOAD / "verified_transfer_manifest.tsv")
    for row in sources:
        row["trait"] = row["source_file"].split(".", 1)[0]
        path = Path(row["hpc_path"])
        if path.parent != UPLOAD / "gwas" or path.stat().st_size != int(row["gzip_bytes"]):
            raise ValueError(path)
    if len(sources) != 15 or {r["trait"] for r in sources} != TRAITS:
        raise ValueError("Expected 15 unique verified REGENIE files")
    for name in ("logs", "traits"):
        (root / name).mkdir()
    write(root / "sources.tsv", sources, list(sources[0]))
    for name in REUSE:
        shutil.copyfile(ERY / name, workflow / name)
    for name in ("collect.py", "model_reader.py", "freeze.py"):
        shutil.copyfile(COMPARISON / "workflow" / name, workflow / ("comparison_collect.py" if name == "collect.py" else name))
    for name in ("footprints.tsv", "freeze.json", "reference.tsv"):
        shutil.copyfile(COMPARISON / name, root / name)
    if len(rows(root / "footprints.tsv")) != 21:
        raise ValueError("Expected 21 FOODIE footprint sets")
    for name, old, new in [
        ("clump_mch.py", "f'MCHclump_chr", "f'{TRAIT}clump_chr"),
        ("locus.sh", '"$ROOT/run_metadata/workflow.sha256"', '"$ROOT/../../workflow.sha256"'),
    ]:
        path = workflow / name
        data = path.read_text()
        if data.count(old) != 1:
            raise ValueError(f"Unexpected template contents {name}: {old}")
        path.write_text(data.replace(old, new))
    for row in sources:
        trait = row["trait"]
        directory = root / "traits" / trait
        directory.mkdir()
        for name in ("qc", "raw", "loci", "manifests", "clumps"):
            (directory / name).mkdir()
        (directory / "workflow").symlink_to(workflow)
    for p in workflow.glob("*.py"):
        compile(p.read_text(), str(p), "exec")
    for p in list(workflow.glob("*.sh")):
        subprocess.run(["bash", "-n", str(p)], check=True)
    immutable = [*sorted(p for p in workflow.iterdir() if p.is_file()),
                 *(root / name for name in ("sources.tsv", "footprints.tsv", "freeze.json", "reference.tsv"))]
    (root / "workflow.sha256").write_text("".join(f"{sha(p)}  {p}\n" for p in immutable))
    (root / "provenance.json").write_text(json.dumps(dict(
        gwas="2025-08-06 REGENIE WGS common variants; independently transferred with dual SHA-256 receipts",
        reuse_new_traits=0, reused_erythroid_traits=14, template=str(ERY),
        footprint_source=str(COMPARISON / "footprints.tsv"),
        ld="hg38 UKB Random25K EUR GEL, 24986, mean-imputed normalized A1 dosage Gram",
        clump=dict(p1=5e-8, p2=.01, r2=.1, kb=1000, flank_bp=500000),
        deferred="hg38 chr6 25–34 Mb overlapping windows; >50000 SNPs; <2 SNPs",
        source_labels="Preserve source labels, including LP pending phenotype codebook cross-check",
        models=dict(SuSiE_L=10, SuSiE_max_iter=1000, FINEMAP_k=10, coverage=.95)),
        indent=2) + "\n")
    with (root / "jobs.tsv").open("x") as handle:
        handle.write("stage\tjob_id\tdependency\tarray\tcores\tmemory\twalltime\n")


def launch(root):
    freeze(root)
    subprocess.run([PYTHON, str(root / "workflow/run.py"), str(root), "preflight"], check=True)
    source = submit(root, "source", partition="cpu2", cores=4, memory="24G", time="04:00:00", array="0-14%3")
    chrom = submit(root, "chrom", partition="cpu2", cores=4, memory="48G", time="04:00:00", array="0-329%12", dep=f"afterok:{source}")
    submit(root, "dispatch", partition="cpu2", cores=1, memory="4G", time="01:00:00", dep=f"afterok:{chrom}")


if __name__ == "__main__":
    launch(Path(sys.argv[1]).resolve())
