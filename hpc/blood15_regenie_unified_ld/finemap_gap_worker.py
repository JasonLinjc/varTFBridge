#!/usr/bin/env python3
"""Recover exactly one missing FINEMAP result after its original task exits."""

import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from datetime import datetime


SLURM = Path("/__vartfbridge__/slurm")
FINEMAP = Path(
    "/__vartfbridge__/work/software/finemap_1.4.2/"
    "finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64"
)
TERMINAL = {
    "COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY",
    "NODE_FAIL", "BOOT_FAIL", "DEADLINE", "PREEMPTED", "REVOKED",
}


def rows(path, delimiter="\t"):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def run(argv, **kwargs):
    subprocess.run(argv, check=True, **kwargs)


def slurm(command, *args):
    return subprocess.check_output(
        [SLURM / command, *args], text=True, timeout=45
    ).splitlines()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def receipt(output, status, **details):
    result = dict(status=status, observed_at=datetime.now().astimezone().isoformat(), **details)
    with (output / "receipt.json").open("x") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    print(json.dumps(result), flush=True)


def validate_ld(path, original):
    ld = json.loads((path / "ld.log").read_text())
    ids = (path / "ld.snplist").read_text().splitlines()
    ordered = rows(path / "summary.tsv")
    raw = {x["rsid"]: x for x in rows(original / "summary.raw.tsv")}
    actual = rows(path / "ld.variant_qc.tsv")
    assert ld["method"] == "mean_imputed_centered_normalized_A1_dosage_Gram"
    assert ld["n"] == 24986 and ld["maf_min"] == 0 and ld["missingness_max"] == 0.02
    assert ld["variants"] == len(ids) == len(ordered) == len(actual) == len(set(ids))
    assert ids == [x["rsid"] for x in ordered] == [x["rsid"] for x in actual]
    assert all(x == raw[x["rsid"]] for x in ordered)
    assert all(abs(float(x["ld_a1_frequency"]) - float(y["ld_a1_frequency"])) <= 0.0001
               for x, y in zip(ordered, actual))
    assert all(abs(float(x["effect_allele_frequency"]) - float(y["ld_a1_frequency"])) <= 0.1001
               for x, y in zip(ordered, actual))
    return ids


def validate_finemap(path, ids, model_result):
    pip, credible, meta = model_result(path, "finemap", ids, check_marker=False)
    cap = meta["posterior_at_cap"]
    return dict(
        variants=len(ids), pip_sum=float(pip.sum()), top_snp=str(pip.idxmax()),
        top_pip=float(pip.max()), credible_set_count=len(credible), **meta,
        cap_review=bool(float(pip.sum()) >= 9.5 or (cap is not None and cap >= 0.9)),
    )


def main(root, stage, index):
    row = rows(stage / "targets.tsv")[index]
    parent, trait, locus = (row[k] for k in ("parent", "trait", "locus_id"))
    assert re.fullmatch(r"\d+_\d+", parent)
    assert re.fullmatch(r"[A-Za-z_]+clump_chr\d+_\d+_\d+", locus)
    assert re.fullmatch(r"[A-Za-z_]+", trait)
    original = root / "traits" / trait / "loci" / locus
    output = stage / "loci" / locus
    output.mkdir(exist_ok=False)
    job_id = os.environ["SLURM_JOB_ID"]
    context = dict(parent=parent, job=job_id, locus=locus, original=str(original))
    try:
        parent_states = [
            line.split("|")[1].split()[0].rstrip("+")
            for line in slurm("sacct", "-S", "2026-11-13", "-nXP", "-j", parent,
                              "-o", "JobID,State")
            if line.split("|")[0] == parent
        ]
        if len(parent_states) != 1 or parent_states[0] not in TERMINAL:
            raise RuntimeError("Original task has not been confirmed terminal")
        active = [line.strip().split("|") for line in slurm(
            "squeue", "-h", "-r", "-u", os.environ["USER"],
            "-t", "PENDING,RUNNING,COMPLETING,SUSPENDED,CONFIGURING",
            "-o", "%i|%q|%T")]
        if any(task == parent for task, _, _ in active):
            raise RuntimeError("Original task remains visible in the active queue")

        # Slurm singleton serializes these recovery jobs; leave at least 10 normal
        # running slots after counting this worker. No fitting above that threshold.
        normal = sum(qos == "normal" and state in {"RUNNING", "COMPLETING", "CONFIGURING"}
                     for _, qos, state in active)
        context.update(parent_state=parent_states[0], normal_slots_used=normal)
        if not 1 <= normal <= 190:
            receipt(output, "held_qos_reserve", **context)
            return
        run(["sha256sum", "--quiet", "-c", root / "workflow.sha256"], cwd=root)
        run(["sha256sum", "--quiet", "-c", stage / "frozen.sha256"], cwd=stage)
        sys.path.insert(0, str(root / "workflow"))
        from model_reader import model_result
        from prepare_mch import LD_PATTERN

        prefix = LD_PATTERN.format(chrom=int(row["chrom"]))
        reference = {r["path"]: r for r in rows(root / "reference.tsv")}
        for suffix in (".bed", ".bim", ".fam"):
            path = Path(prefix + suffix)
            st = path.stat()
            saved = reference[str(path)]
            assert (st.st_size, st.st_mtime_ns, st.st_ino) == tuple(
                int(saved[key]) for key in ("bytes", "mtime_ns", "inode")
            ), f"Frozen reference changed: {path}"

        for name, column in (("summary.raw.tsv", "summary_sha256"),
                             ("variants.extract", "extract_sha256")):
            assert digest(original / name) == row[column], f"Input changed: {name}"

        fm = original / "finemap"
        old_ld = (original / "ld_prepared.success").is_file()
        if fm.joinpath("success").is_file() or fm.joinpath("executed.success").is_file():
            if not old_ld:
                raise RuntimeError("Original FINEMAP marked complete but LD receipt is absent")
            metrics = validate_finemap(original, validate_ld(original, original), model_result)
            receipt(output, "skipped_original_available", **context, finemap=metrics)
            return
        if fm.joinpath("output.snp").is_file() and fm.joinpath("output.snp").stat().st_size:
            # A payload without a marker could be complete or truncated. Do not
            # start another fit without first adjudicating this original payload.
            if not old_ld:
                raise RuntimeError("Unmarked FINEMAP payload has no verified original LD")
            metrics = validate_finemap(original, validate_ld(original, original), model_result)
            receipt(output, "original_unmarked_requires_review", **context, finemap=metrics)
            return
        if not old_ld and ((original / "ld.ld").exists() or
                           (original / "execution.failed").exists()):
            raise RuntimeError("Original LD build was attempted but did not pass; inspect before retry")

        for name in ("summary.raw.tsv", "variants.extract"):
            shutil.copyfile(original / name, output / name)
        if old_ld:
            ids = validate_ld(original, original)
            for name in ("ld.ld", "ld.snplist", "ld.log", "ld.variant_qc.tsv",
                         "ld_summary_qc.json", "ld_prepared.success"):
                (output / name).symlink_to(original / name)
            run([sys.executable, root / "workflow/order_locus_inputs.py",
                 "--raw-summary", output / "summary.raw.tsv", "--snplist", output / "ld.snplist",
                 "--ld", output / "ld.ld", "--output-dir", output,
                 "--min-variants", "2", "--max-variants", "50000"])
            assert ids == validate_ld(output, original)
            ld_source = "original_validated_matrix"
        else:
            run([sys.executable, root / "workflow/ld_for_locus.py", "--root", stage,
                 "--locus", locus, "--chrom", row["chrom"]])
            ids = validate_ld(output, original)
            ld_source = "built_with_original_hg38_reference_and_frozen_inputs"
        context.update(ld_source=ld_source)
        with (output / "finemap/runner.log").open("x") as handle:
            run([FINEMAP, "--sss", "--in-files", output / "finemap/master",
                 "--n-causal-snps", "10", "--n-threads", os.environ["SLURM_CPUS_PER_TASK"],
                 "--prob-cred-set", "0.95", "--log"], stdout=handle, stderr=subprocess.STDOUT)
        metrics = validate_finemap(output, ids, model_result)
        with (output / "finemap/success").open("x") as handle:
            handle.write(datetime.now().astimezone().isoformat() + "\n")
        receipt(output, "validated_recovery_output", **context, finemap=metrics)
    except Exception as exc:
        receipt(output, "held_or_failed_requires_review", **context, error=str(exc))
        raise


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]))
