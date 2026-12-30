#!/usr/bin/env python3
"""Preserved-input FINEMAP sensitivity core; SOURCE is set by workflow.py."""
import argparse
import hashlib
import itertools
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import time

import numpy as np
import pandas as pd

SOURCE = Path(
    "/__vartfbridge__/work/erythroid14_regenie_clump_finemap_hg38_20260919/"
    "traits/MCH/loci/MCHclump_chr19_9671411_16642797"
)
BINARY = Path(
    "/__vartfbridge__/work/software/finemap_1.4.2/"
    "finemap_v1.4.2_x86_64/finemap_v1.4.2_x86_64"
)
TARGET = "rs187500777"
TASKS = [(cap, rep) for cap in (10, 20, 30) for rep in (1, 2, 3)]
FROZEN = [
    "finemap/input.z", "finemap/output.snp", "finemap/output.log_sss", "finemap/output.config", "ld.variant_qc.tsv",
    "summary.tsv", "ld.snplist",
    "ld_summary_qc.json", "n_samples.txt",
]


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(16 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_json(path, value):
    with path.open("x") as handle:
        json.dump(value, handle, indent=2, ensure_ascii=False, allow_nan=False)
        handle.write("\n")


def ld_stat():
    s = (SOURCE / "ld.ld").stat()
    return dict(bytes=s.st_size, mtime_ns=s.st_mtime_ns, inode=s.st_ino)


def prepare(root):
    inputs = root / "inputs"
    inputs.mkdir()
    z = pd.read_csv(SOURCE / "finemap/input.z", sep=r"\s+")
    names = (SOURCE / "ld.snplist").read_text().splitlines()
    assert len(z) > 1000 and list(z.rsid) == names
    assert not z.rsid.duplicated().any() and z.rsid.eq(TARGET).sum() == 1
    assert np.isfinite(z[["beta", "se", "maf"]]).all().all()
    assert z.se.gt(0).all()
    frozen_names = FROZEN + [str(p.relative_to(SOURCE)) for p in sorted((SOURCE/"finemap").glob("output.cred*"))]
    source_hashes = {name: digest(SOURCE / name) for name in frozen_names}
    # A single streaming LD hash, on Slurm, avoids nine redundant 39-GB reads.
    stat_before = ld_stat()
    ld_hash = digest(SOURCE / "ld.ld")
    assert ld_stat() == stat_before
    shutil.copyfile(SOURCE / "finemap/input.z", inputs / "input.z")
    assert digest(inputs / "input.z") == source_hashes["finemap/input.z"]
    binary_hash = digest(BINARY)
    help_result = subprocess.run([str(BINARY), "--help"], capture_output=True,
                                 text=True, check=True)
    (inputs / "binary_help.txt").write_text(help_result.stdout)
    metadata = dict(
        source=str(SOURCE), resolved_source=str(SOURCE.resolve()),
        source_hashes=source_hashes, ld_path=str(SOURCE / "ld.ld"),
        ld_sha256=ld_hash, ld_stat=stat_before, binary=str(BINARY),
        binary_sha256=binary_hash, current_version="1.4.2",
        original_log_version="1.4.1 banner; original binary hash unknown", n_samples=int((SOURCE / "n_samples.txt").read_text()),
        variants=len(z), target=TARGET,
        input_candidate=json.loads(z[z.rsid.eq(TARGET)].to_json(orient="records")),
        rng="Fresh FINEMAP processes using native RNG; no controlled seeds asserted. "
            "Do not report nominal replicate numbers as controlled random seeds.",
        preservation="Original results and inputs are read only; no QC overrides.",
    )
    write_json(inputs / "manifest.json", metadata)
    rows = []
    for index, (cap, rep) in enumerate(TASKS):
        d = root / "runs" / f"k{cap}_rep{rep}"
        d.mkdir(parents=True)
        paths = [inputs / "input.z", SOURCE / "ld.ld", d / "output.snp",
                 d / "output.config", d / "output.cred", d / "output.log"]
        (d / "master").write_text(
            "z;ld;snp;config;cred;log;n_samples\n"
            + ";".join(map(str, paths)) + f";{metadata['n_samples']}\n"
        )
        rows.append(dict(index=index, cap=cap, replicate=rep, directory=str(d)))
    pd.DataFrame(rows).to_csv(root / "tasks.tsv", sep="\t", index=False)
    write_json(root / "PREPARED.json", dict(variants=len(z), tasks=len(rows)))
    print(json.dumps(dict(stage="prepared", variants=len(z), tasks=len(rows))), flush=True)


def parse_log(path):
    log = path.read_text()
    block = log.split("- Post-Pr(# of causal SNPs is k)   :")[-1]
    posterior = {int(k): float(p) for k, p in re.findall(
        r"^\s+(\d+) -> ([0-9.eE+\-]+)\s*$", block, re.M
    )}
    if not posterior:
        raise ValueError(f"No posterior model-size distribution: {path}")
    match = re.search(r"(\d+) configurations evaluated[^\n]*converged after (\d+) iterations", log)
    expected = re.search(r"Post-expected # of causal SNPs\s*:\s*([0-9.eE+\-]+)", log)
    bf = re.search(r"Log10-BF of >= one causal SNP\s*:\s*([0-9.eE+\-]+)", log)
    return dict(
        posterior_k=posterior, posterior_at_cap=posterior[max(posterior)],
        map_k=max(posterior, key=posterior.get),
        expected_k=float(expected.group(1)) if expected else None,
        log10bf=float(bf.group(1)) if bf else None,
        search_converged=bool(match),
        configurations_evaluated=int(match.group(1)) if match else None,
        iterations=int(match.group(2)) if match else None,
    )


def read_snps(path, expected_ids):
    d = pd.read_csv(path, sep=r"\s+")
    assert not d.rsid.duplicated().any() and set(d.rsid) == set(expected_ids)
    assert np.isfinite(d.prob).all() and d.prob.between(0, 1).all()
    return d.set_index("rsid")


def run(root, index):
    cap, rep = TASKS[index]
    d = root / "runs" / f"k{cap}_rep{rep}"
    m = json.loads((root / "inputs/manifest.json").read_text())
    assert ld_stat() == m["ld_stat"] and digest(BINARY) == m["binary_sha256"]
    assert digest(root / "inputs/input.z") == m["source_hashes"]["finemap/input.z"]
    if list(d.glob("output.*")) or (d / "command.json").exists():
        raise RuntimeError(f"Existing outputs preserved; use a new run directory: {d}")
    threads = os.environ.get("SLURM_CPUS_PER_TASK", "16")
    cmd = [str(BINARY), "--sss", "--in-files", str(d / "master"),
           "--n-causal-snps", str(cap), "--n-threads", threads,
           "--n-conv-sss", "1000", "--prob-conv-sss-tol", "0.0001",
           "--n-iter", "1000000", "--n-configs-top", "50000",
           "--prior-std", "0.05", "--corr-config", "0.95",
           "--prob-cred-set", "0.95", "--log"]
    write_json(d / "command.json", dict(
        command=cmd, start_time_unix_ns=time.time_ns(), pid=os.getpid(),
        job=os.environ.get("SLURM_JOB_ID"), array_task=index,
        rng=m["rng"], repeat=rep, cap=cap,
    ))
    with (d / "stdout.txt").open("x") as out, (d / "stderr.txt").open("x") as err:
        proc = subprocess.run(cmd, stdout=out, stderr=err, cwd=d)
    if proc.returncode:
        write_json(d / "FAILED.json", dict(returncode=proc.returncode))
        raise SystemExit(proc.returncode)
    ids = pd.read_csv(root / "inputs/input.z", sep=r"\s+", usecols=["rsid"]).rsid
    snps = read_snps(d / "output.snp", ids)
    metrics = parse_log(d / "output.log_sss")
    assert ld_stat() == m["ld_stat"]
    configs = pd.read_csv(d / "output.config", sep=r"\s+")
    numerical = dict(negative_h2_count=int((pd.to_numeric(configs.h2, errors="coerce") < 0).sum()),
                     missing_sd_config_count=int(configs['sd'].astype(str).str.contains(r"(?i)(?:^|,)(?:-?nan|na)(?:,|$)").sum()),
                     nonfinite_log10bf_count=int((~np.isfinite(pd.to_numeric(configs.log10bf, errors="coerce"))).sum()))
    metrics.update(numerical)
    metrics.update(target_pip=float(snps.loc[TARGET, "prob"]), cap=cap, replicate=rep,
                   pip_sum=float(snps.prob.sum()), snp_sha256=digest(d / "output.snp"),
                   config_sha256=digest(d / "output.config"))
    write_json(d / "COMPLETE.json", metrics)
    print(json.dumps(metrics), flush=True)


def credible_sets(path):
    """Parse FINEMAP's model-size-conditional credible sets, without pooling k."""
    d = pd.read_csv(path, sep=r"\s+", comment="#", dtype=str)
    result = []
    for column in d.columns:
        if not re.fullmatch(r"cred\d+", column):
            continue
        members = set(d[column].dropna()) - {"NA"}
        if TARGET in members:
            probabilities = pd.to_numeric(d.loc[d[column].eq(TARGET),
                                               "prob" + column[4:]], errors="raise")
            result.append(dict(set_id=column, size=len(members),
                               members=sorted(members),
                               target_conditional_set_probability=float(probabilities.iloc[0])))
    return result


def collect(root):
    out = root / "comparison"
    out.mkdir()
    m = json.loads((root / "inputs/manifest.json").read_text())
    source_unchanged = all(digest(SOURCE / name) == value
                           for name, value in m["source_hashes"].items())
    assert source_unchanged and ld_stat() == m["ld_stat"]
    ids = pd.read_csv(root / "inputs/input.z", sep=r"\s+", usecols=["rsid"]).rsid
    old = read_snps(SOURCE / "finemap/output.snp", ids)
    frames, map_sets, records, cs_records, failures = {"original_k10": old}, {}, [], [], []
    old_log = parse_log(SOURCE / "finemap/output.log_sss")
    map_sets["original_k10"] = credible_sets(SOURCE / f"finemap/output.cred{old_log['map_k']}")
    records.append(dict(run="original_k10", cap=10, replicate=0,
                        target_pip=float(old.loc[TARGET, "prob"]),
                        pip_sum=float(old.prob.sum()), **old_log))
    for cap, rep in TASKS:
        name = f"k{cap}_rep{rep}"
        d = root / "runs" / name
        if not (d / "COMPLETE.json").exists():
            failures.append(name)
            continue
        metrics = json.loads((d / "COMPLETE.json").read_text())
        snps = read_snps(d / "output.snp", ids)
        frames[name] = snps
        metrics.update(run=name, target_rank=int(snps.prob.rank(method="min", ascending=False)[TARGET]))
        records.append(metrics)
        map_sets[name] = credible_sets(d / f"output.cred{metrics['map_k']}")
        for k, mass in metrics["posterior_k"].items():
            path = d / f"output.cred{k}"
            if path.exists() and (float(mass) >= .01 or int(k) == metrics["map_k"]):
                cs_records.append(dict(run=name, model_k=int(k), model_posterior=mass,
                                       target_sets=credible_sets(path)))
    flat = [{k: v for k, v in r.items() if k != "posterior_k"} for r in records]
    pd.DataFrame(flat).to_csv(out / "run_summary.tsv", sep="\t", index=False)
    pairs = []
    for a, b in itertools.combinations(frames, 2):
        av = frames[a].prob.reindex(ids).to_numpy()
        bv = frames[b].prob.reindex(ids).to_numpy()
        aa = set().union(*(set(s["members"]) for s in map_sets[a]))
        bb = set().union(*(set(s["members"]) for s in map_sets[b]))
        pairs.append(dict(run_a=a, run_b=b,
                          target_pip_difference=float(abs(frames[a].loc[TARGET, "prob"] - frames[b].loc[TARGET, "prob"])),
                          max_all_variant_pip_difference=float(np.max(np.abs(av-bv))),
                          pearson_all_variant_pip=float(np.corrcoef(av, bv)[0, 1]),
                          target_map_cs_jaccard=len(aa & bb)/len(aa | bb) if aa | bb else None,
                          both_target_in_map_cs=bool(aa and bb)))
    pd.DataFrame(pairs).to_csv(out / "pairwise_comparison.tsv", sep="\t", index=False)
    write_json(out / "credible_set_comparison.json", dict(
        interpretation="Each set is conditional on model size k; its probability is not marginal PIP.",
        map_model_target_sets=map_sets, target_sets_by_supported_model_size=cs_records))
    large = [r for r in records if r["run"] != "original_k10" and r["cap"] > 10]
    cap_stats = []
    for cap in (10, 20, 30):
        rr = [r for r in records if r["run"] != "original_k10" and r["cap"] == cap]
        if rr:
            cap_stats.append(dict(cap=cap, complete=len(rr),
                                  target_pip_min=min(r["target_pip"] for r in rr),
                                  target_pip_max=max(r["target_pip"] for r in rr),
                                  maximum_posterior_at_cap=max(r["posterior_at_cap"] for r in rr),
                                  all_search_converged=all(r["search_converged"] for r in rr),
                                  different_search_config_outputs=len({r["config_sha256"] for r in rr})))
    complete = len(large) == 6 and not failures
    pip_stable = complete and max(r["target_pip"] for r in large)-min(r["target_pip"] for r in large) <= .05
    uncapped = complete and all(r["posterior_at_cap"] < .05 for r in large)
    high_pip = complete and all(r["target_pip"] >= .9 for r in large)
    converged = complete and all(r["search_converged"] for r in large)
    cs_present = complete and all(map_sets[r["run"]] for r in large)
    jaccards = [p["target_map_cs_jaccard"] for p in pairs
                if p["run_a"].startswith(("k20_", "k30_"))
                and p["run_b"].startswith(("k20_", "k30_"))]
    cs_stable = complete and len(jaccards) == 15 and all(j is not None and j >= .8 for j in jaccards)
    numerical_warning = any(any(r.get(k, 0) > 0 for k in ['negative_h2_count', 'missing_sd_config_count', 'nonfinite_log10bf_count']) for r in large)
    # Stability is distinct from high posterior support; do not reject a stable
    # low-PIP result solely because the variant is absent from credible sets.
    region_pairs = [p for p in pairs if p['run_a'].startswith(('k20_', 'k30_')) and p['run_b'].startswith(('k20_', 'k30_'))]
    region_stable = complete and len(region_pairs) == 15 and all(p['max_all_variant_pip_difference'] <= .05 for p in region_pairs)
    cs_stably_absent = complete and all(not map_sets[r['run']] for r in large)
    stability_pass = all([complete, converged, uncapped, pip_stable, region_stable, cs_stable or cs_stably_absent]) and not numerical_warning
    result = dict(
        stability_screen_pass=stability_pass,
        regional_all_variant_pip_stability=region_stable,
        target_CS_stably_absent=cs_stably_absent,
        completed_new_runs=len(records)-1, expected_new_runs=9, failed_or_missing=failures,
        original_sources_sha256_unchanged=source_unchanged,
        original_ld_stat_unchanged=ld_stat() == m["ld_stat"],
        original_qc_or_priority_modified=False, cap_summaries=cap_stats,
        larger_cap_screen=dict(all_runs_complete=complete, searches_converged=converged,
                               posterior_at_cap_below_005=uncapped,
                               target_pip_range_at_most_005=pip_stable,
                               all_target_pip_at_least_09=high_pip,
                               target_in_all_map_model_credible_sets=cs_present,
                               all_map_target_cs_jaccard_at_least_08=cs_stable),
        numerical_warnings_in_larger_cap_runs=any(any(r.get(k, 0) > 0 for k in ['negative_h2_count','missing_sd_config_count','nonfinite_log10bf_count']) for r in large),
        genetic_sensitivity_screen_pass=all([complete, converged, uncapped, pip_stable, high_pip, cs_present, cs_stable]) and not any(any(r.get(k, 0) > 0 for k in ['negative_h2_count','missing_sd_config_count','nonfinite_log10bf_count']) for r in large),
        decision_scope="This is a sensitivity screen, not a calibrated error rate or automatic QC override. "
                       "Review credible sets, LD consistency, TF binding and competing targets before experimental promotion.",
        other_method_same_trait=dict(method="GCTB", status="not_matched_not_zero"),
        source_versions=dict(help="1.4.2", log="1.4.1", note="Current binary itself has discordant help/log banners; no asserted version change"),
        rng=m["rng"],
    )
    write_json(out / "summary.json", result)
    print(json.dumps(result), flush=True)
    if failures:
        raise SystemExit("Incomplete runs preserved and reported; no promotion")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["prepare", "run", "collect"])
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--index", type=int)
    args = parser.parse_args()
    if args.mode == "prepare":
        prepare(args.root)
    elif args.mode == "run":
        run(args.root, args.index if args.index is not None else int(os.environ["SLURM_ARRAY_TASK_ID"]))
    else:
        collect(args.root)
