#!/usr/bin/env python3
"""Run the frozen GWAS clumping and local fine-mapping workflow."""
import csv
import gzip
import json
import os
import subprocess
import sys
from collections import Counter
from pathlib import Path

import clump_mch
import pandas as pd

from comparison_collect import Reference, interval_index, screen
from launch import BASE, PYTHON, rows, submit, write
from model_reader import model_result

MHC = (25_000_000, 34_000_000)
MANIFEST = ["index", *clump_mch.prep.MANIFEST[1:], "disposition"]


def configure_source(root, entry):
    prep = clump_mch.prep
    prep.SOURCE = Path(entry["hpc_path"])
    prep.SOURCE_SHA = entry["gzip_sha256"]
    fasta = Reference(json.loads((root / "freeze.json").read_text())["fasta"])
    # Confirm the uploaded coordinate and REF convention on a deterministic
    # sample before reusing the native-hg38 matching workflow.
    sample = pd.read_csv(prep.SOURCE, sep="\t", nrows=50_000,
                         usecols=["CHROM", "GENPOS", "ALLELE0", "ALLELE1"])
    snvs = sample[sample.ALLELE0.isin(list("ACGT")) & sample.ALLELE1.isin(list("ACGT"))]
    sample = snvs.iloc[::max(1, len(snvs) // 2048)]
    n = len(sample)
    matches = sum(r.ALLELE0 == fasta.base(f"chr{r.CHROM}", int(r.GENPOS) - 1)
                  for r in sample.itertuples(index=False))
    fasta.file.close()
    if n < 100 or matches / n < .95:
        raise ValueError(f"Source hg38 REF audit failed: {matches}/{n}")
    return dict(sample_snvs=n, matching_hg38_ref=matches,
                raw_sha256_transfer_receipt=entry["raw_sha256"])


def dispatch(root, sources):
    manifest = []
    for entry in sources:
        trait = entry["trait"]
        directory = root / "traits" / trait
        for chrom in range(1, 23):
            for row in rows(directory / "manifests" / f"chr{chrom}.tsv"):
                row["index"] = len(manifest)
                row["trait"] = trait
                row.pop("task_id")
                size = int(row["n_variants_raw"])
                if chrom == 6 and int(row["start"]) <= MHC[1] and int(row["end"]) >= MHC[0]:
                    reason = "defer_MHC_overlap"
                elif size > 50000:
                    reason = "defer_over_50000"
                elif size < 2:
                    reason = "defer_fewer_than_two"
                else:
                    reason = "standard" if size <= 15000 else "large"
                row["disposition"] = reason
                manifest.append(row)
    if len({r["locus_id"] for r in manifest}) != len(manifest):
        raise ValueError("Duplicate clump IDs")
    write(root / "loci.tsv", manifest, MANIFEST)
    counts = Counter(r["disposition"] for r in manifest)
    (root / "region_counts.json").write_text(json.dumps(counts, indent=2) + "\n")
    jobs = []
    for label, partition, cores, memory, walltime, limit in (
        ("standard", "cpu2", 8, "96G", "3-00:00:00", 16),
        ("large", "sugon", 16, "384G", "7-00:00:00", 4),
    ):
        candidates = sorted((r for r in manifest if r["disposition"] == label),
                            key=lambda r: (int(r["n_variants_raw"]), r["index"]))
        previous = ""
        for start in range(0, len(candidates), 1000):
            batch = candidates[start:start + 1000]
            name = f"{label}_{start // 1000}"
            write(root / f"{name}.tsv", batch, MANIFEST)
            previous = submit(root, name, partition=partition, cores=cores, memory=memory,
                              time=walltime, array=f"0-{len(batch)-1}%{limit}",
                              dep=f"afterany:{previous}" if previous else "", args=(name,))
            jobs.append(previous)
    submit(root, "collect", partition="cpu2", cores=2, memory="32G", time="12:00:00",
           dep="afterany:" + ":".join(jobs) if jobs else "")


def fit(root, name, index):
    row = rows(root / f"{name}.tsv")[index]
    directory = root / "traits" / row["trait"]
    manifest = directory / "manifests" / f"fit_{row['index']}.tsv"
    record = {k: row[k] for k in clump_mch.prep.MANIFEST if k != "task_id"}
    write(manifest, [dict(task_id=0, **record)], clump_mch.prep.MANIFEST)
    env = dict(os.environ, SLURM_ARRAY_TASK_ID="0")
    subprocess.run(["bash", str(root / "workflow/locus.sh"), str(directory), str(manifest)],
                   env=env, check=True)


def collect(root):
    output = root / "collection"
    output.mkdir()
    (output / "loci").symlink_to(root / "collected_loci")
    (root / "collected_loci").mkdir()
    footprint = interval_index(root)
    ref = Reference(json.loads((root / "freeze.json").read_text())["fasta"])
    status_rows = []
    hits = 0
    with gzip.open(output / "footprint_hits.tsv.gz.part", "wt") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow("index panel trait locus_id duplicate_input_panel rsid chr pos REF ALT effect_allele other_allele beta se n p susie_pip finemap_pip susie_converged finemap_search_converged finemap_cap_flag af_difference ld_mac cell screening_status".split())
        for row in rows(root / "loci.tsv"):
            loc = root / "traits" / row["trait"] / "loci" / row["locus_id"]
            status = dict(row, state=row["disposition"])
            status_rows.append(status)
            if row["disposition"].startswith("defer_"):
                continue
            if not (loc / "ld_prepared.success").is_file():
                status["state"] = "ld_failed" if (loc / "execution.failed").exists() else "ld_missing"
                continue
            ids = (loc / "ld.snplist").read_text().splitlines()
            ld = json.loads((loc / "ld.log").read_text())
            if ld["n"] != 24986 or ld["variants"] != len(ids) or ld["method"] != "mean_imputed_centered_normalized_A1_dosage_Gram":
                status["state"] = "ld_qc_mismatch"
                continue
            models = []
            for method in ("susie", "finemap"):
                try:
                    if not (loc / method / "success").is_file():
                        raise ValueError("Missing execution marker")
                    pip, sets, meta = model_result(loc, method, ids, check_marker=False)
                except (OSError, KeyError, ValueError) as exc:
                    status[method + "_error"] = str(exc)
                    continue
                models.append((pip, meta))
                status[method + "_converged"] = meta["converged"]
                status[method + "_cs_count"] = len(sets)
                if method == "susie":
                    diag = pd.read_csv(loc / "susie/diagnostics.tsv", sep="\t").set_index("metric").value.to_dict()
                    for field in ("causal_limit_review", "boundary_review", "rss_mismatch_status", "rss_mismatch_s"):
                        status[field] = diag.get(field, "")
                else:
                    cap = meta["posterior_at_cap"]
                    status["finemap_cap_flag"] = bool(pip.sum() >= 9.5 or (cap is not None and cap >= .9))
                    status["finemap_posterior_at_cap"] = cap
                    status["finemap_cs_status"] = meta.get("cs_status", "available_or_map_k0")
            status["state"] = "dual_outputs_verified" if len(models) == 2 else "missing_or_invalid_method"
            if len(models) != 2:
                continue
            # Reuse the standard FOODIE projection, with native frequency fields.
            proxy = root / "collected_loci" / row["index"]
            proxy.mkdir()
            (proxy / "summary.tsv").symlink_to(loc / "summary.tsv")
            with (proxy / "frequency_qc.tsv").open("x") as stream:
                writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
                writer.writerow(["rsid", "LD_A1_frequency", "absolute_difference", "LD_missing_rate"])
                summary = rows(loc / "summary.tsv")
                frequencies = rows(loc / "ld.variant_qc.tsv")
                if len(summary) != len(frequencies):
                    raise ValueError(f"LD frequency SNP count mismatch: {loc}")
                for left, right in zip(summary, frequencies):
                    if left["rsid"] != right["rsid"]:
                        raise ValueError(f"LD frequency SNP order mismatch: {loc}")
                    ld_af = float(right["ld_a1_frequency"])
                    writer.writerow([left["rsid"], ld_af, abs(float(left["effect_allele_frequency"]) - ld_af), right["missing_rate"]])
            hits += screen(output, dict(row, panel="blood15_regenie", duplicate_input_panel=""),
                           status, models, footprint, ref, out)
    ref.file.close()
    (output / "footprint_hits.tsv.gz.part").rename(output / "footprint_hits.tsv.gz")
    fields = list(dict.fromkeys(key for row in status_rows for key in row))
    write(output / "region_status.tsv", status_rows, fields)
    (output / "summary.json").write_text(json.dumps(dict(
        loci=len(status_rows), states=Counter(r["state"] for r in status_rows),
        hit_rows=hits, cells=21, pip_gate=.1), indent=2) + "\n")


def main(root, stage, args):
    sources = rows(root / "sources.tsv")
    if stage == "preflight":
        print(json.dumps(configure_source(root, sources[0])), flush=True)
        for chrom in range(1, 23):
            if not (clump_mch.prep.FREQUENCIES / f"chr{chrom}.frq").is_file():
                raise FileNotFoundError(f"Missing cached frequencies for chr{chrom}")
        for path in (clump_mch.PLINK, BASE / "software/finemap_1.4.2/finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64",
                     BASE / "software/susieR_0.14.2/bin/Rscript"):
            if not os.access(path, os.X_OK):
                raise FileNotFoundError(path)
    elif stage == "source":
        entry = sources[int(os.environ["SLURM_ARRAY_TASK_ID"])]
        audit = configure_source(root, entry)
        directory = root / "traits" / entry["trait"]
        clump_mch.split(directory)
        (directory / "qc/hg38_source_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    elif stage == "chrom":
        i, j = divmod(int(os.environ["SLURM_ARRAY_TASK_ID"]), 22)
        chrom = j + 1
        trait = sources[i]["trait"]
        clump_mch.TRAIT = trait
        directory = root / "traits" / trait
        reference = clump_mch.prep.LD_PATTERN.format(chrom=chrom)
        expected = [r for r in rows(root / "reference.tsv") if r["path"].startswith(reference + ".")]
        if len(expected) != 3:
            raise ValueError(f"Reference manifest incomplete for chr{chrom}")
        for row in expected:
            st = Path(row["path"]).stat()
            if (st.st_size, st.st_mtime_ns, st.st_ino) != tuple(int(row[k]) for k in ("bytes", "mtime_ns", "inode")):
                raise ValueError(f"LD reference changed: {row['path']}")
        clump_mch.chromosome(directory, chrom)
    elif stage == "dispatch":
        dispatch(root, sources)
    elif stage == "collect":
        collect(root)
    else:
        fit(root, args[0], int(os.environ["SLURM_ARRAY_TASK_ID"]))


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2], sys.argv[3:])
