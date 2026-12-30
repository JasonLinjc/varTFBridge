#!/usr/bin/env python3
"""Summarize current per-trait computation status from frozen project manifests."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime
import hashlib
import json
from pathlib import Path
import re


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, records):
    with path.open("x") as handle:
        writer = csv.DictWriter(handle, list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def nonempty(path):
    try:
        return path.stat().st_size > 0
    except FileNotFoundError:
        return False


def marker(directory):
    return any((directory / name).is_file() for name in ("success", "executed.success"))


def inspect(task):
    row, locus, susie_override = task
    row = dict(row)
    finemap = locus / "finemap"
    susie = susie_override or locus / "susie"
    fm_done = marker(finemap) and nonempty(finemap / "output.snp")
    su_done = marker(susie) and nonempty(susie / "pip.tsv") and nonempty(susie / "diagnostics.tsv")
    diag = {r["metric"]: r["value"] for r in read(susie / "diagnostics.tsv")} if su_done else {}
    converged = diag.get("converged", "unknown").upper()
    fm_converged = False
    cap = None
    if fm_done and nonempty(finemap / "output.log_sss"):
        log = (finemap / "output.log_sss").read_text(errors="replace")
        fm_converged = bool(re.search(r"configurations evaluated[^\n]*converged after", log))
        match = re.search(r"n-causal-snps\s*:\s*(\d+)", log)
        limit = int(match.group(1)) if match else None
        posterior = {int(k): float(v) for k, v in re.findall(r"^\s+(\d+) -> ([0-9.eE+\-]+)\s*$", log.split("- Post-Pr(# of causal SNPs is k)   :")[-1], re.M)}
        if limit is not None:
            cap = posterior.get(limit)
    row.update(
        result_locus=str(locus), selected_susie_directory=str(susie),
        finemap_complete=int(fm_done), susie_complete=int(su_done),
        susie_converged=int(su_done and converged == "TRUE"),
        susie_not_converged=int(su_done and converged == "FALSE"),
        susie_convergence_unknown=int(su_done and converged not in {"TRUE", "FALSE"}),
        finemap_search_converged=int(fm_converged),
        finemap_cap_review=int(cap is not None and cap >= .9),
        historical_failure=int(nonempty(locus / "execution.failed")),
        recovery_selected=int(susie_override is not None),
        recovered_susie_complete=int(susie_override is not None and su_done),
        both_complete=int(fm_done and su_done),
    )
    return row


def main(project, output):
    output.mkdir(parents=True, exist_ok=False)
    started = datetime.now().astimezone().isoformat(timespec="seconds")
    inventory = project / "foodie82_ld_reuse_audit_20261113/inventory"
    baseline = read(inventory / "trait_reuse_summary.tsv")
    old = read(inventory / "region_inventory.tsv")
    broad = project / "foodie82_unified_ld_20261113"
    new_rows = read(broad / "loci.tsv")
    new_map = {(a["panel"], a["locus_id"]): a for a in new_rows}
    alias = {}
    for row in new_rows:
        for panel in row.get("duplicate_input_panel", "").split(","):
            if panel:
                alias[panel, row["locus_id"]] = row

    tasks = []
    excluded = []
    for row in old:
        core = dict(panel=row["panel"], trait=row["trait"], source_trait=row["source_trait"],
                    locus_id=row["locus_id"], action=row["action"], planned=1, deferred=0,
                    mhc_deferred=0, oversized_deferred=0, shared_fit=0)
        if row["action"] == "reuse_unified_outputs_preserve_QC":
            loc = Path(row["source_region"])
            if row["panel"] in {"biochemical28_regenie", "other28_regenie"}:
                loc = project / "benchmark_unified_ld_20261112/loci" / row["panel"] / row["locus_id"]
            tasks.append((core, loc, None))
        elif (row["panel"], row["locus_id"]) in new_map or (row["panel"], row["locus_id"]) in alias:
            canonical = new_map.get((row["panel"], row["locus_id"])) or alias[row["panel"], row["locus_id"]]
            core["shared_fit"] = int(canonical["panel"] != row["panel"])
            loc = broad / "loci" / canonical["index"]
            tasks.append((core, loc, None))
        else:
            core.update(planned=0, deferred=1,
                        oversized_deferred=int(row["action"] in {"oversized_design_review", "size_design_review"}))
            excluded.append(core)

    blood = project / "blood15_regenie_unified_ld_20261113"
    recovery = blood / "susie_ld_overflow_20261117"
    recoveries = {r["locus_id"]: recovery / "results" / r["locus_id"] for r in read(recovery / "regions.tsv")}
    latest = read(blood / "loci.tsv")
    for row in latest:
        deferred = row["disposition"].startswith("defer_")
        core = dict(panel="blood15_regenie", trait=row["trait"], source_trait=row["trait"],
                    locus_id=row["locus_id"], action=row["disposition"], planned=int(not deferred),
                    deferred=int(deferred), mhc_deferred=int(row["disposition"] == "defer_MHC_overlap"),
                    oversized_deferred=int(row["disposition"] == "defer_over_50000"), shared_fit=0)
        if deferred:
            excluded.append(core)
        else:
            tasks.append((core, blood / "traits" / row["trait"] / "loci" / row["locus_id"], recoveries.get(row["locus_id"])))
    keys = [(a[0]["panel"], a[0]["trait"], a[0]["locus_id"]) for a in tasks] + [(a["panel"],a["trait"],a["locus_id"]) for a in excluded]
    if len(keys) != len(set(keys)):
        raise ValueError("Duplicate per-source trait-region keys")
    numeric = ["planned", "deferred", "mhc_deferred", "oversized_deferred", "shared_fit",
               "finemap_complete", "susie_complete", "susie_converged", "susie_not_converged",
               "susie_convergence_unknown", "finemap_search_converged", "finemap_cap_review",
               "historical_failure", "recovery_selected", "recovered_susie_complete", "both_complete"]
    counts = {(r["panel"],r["trait"]): Counter() for r in baseline}
    for trait in sorted({a["trait"] for a in latest}):
        counts["blood15_regenie", trait] = Counter()
    locations = {}
    region_status = output / "region_status.tsv"
    with region_status.open("x") as handle, ThreadPoolExecutor(max_workers=12) as pool:
        writer = None
        completed = 0
        for row in pool.map(inspect, tasks):
            if writer is None:
                writer = csv.DictWriter(handle, list(row), delimiter="\t", lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            c = counts[row["panel"], row["trait"]]
            c["regions"] += 1
            c.update({name: int(row[name]) for name in numeric})
            completed += 1
            if completed % 3000 == 0:
                handle.flush()
                print(f"Inspected {completed}/{len(tasks)} method-output directories", flush=True)
    for row in excluded:
        c=counts[row["panel"],row["trait"]]
        c["regions"] += 1
        c.update({name:int(row.get(name,0)) for name in numeric})
    records = []
    source_lookup = {(a["panel"],a["trait"]):a["gwas_source"] for a in baseline}
    original_counts = {(a["panel"],a["trait"]):int(a["regions"]) for a in baseline}
    for (panel,trait), c in sorted(counts.items()):
        if panel != "blood15_regenie" and c["regions"] != original_counts[panel,trait]:
            raise ValueError(f"Manifest denominator changed {panel} {trait}")
        if c["susie_complete"] != c["susie_converged"]+c["susie_not_converged"]+c["susie_convergence_unknown"]:
            raise ValueError(f"SuSiE convergence counts do not reconcile {panel} {trait}")
        records.append(dict(panel=panel, trait=trait, **{name:c[name] for name in ["regions"]+numeric},
                            remaining_finemap=c["planned"]-c["finemap_complete"],
                            remaining_susie=c["planned"]-c["susie_complete"],
                            remaining_dual=c["planned"]-c["both_complete"],
                            gwas_source=source_lookup.get((panel,trait),str(blood/"sources.tsv"))))
    assert len(records)==114
    blood_total = sum(r["planned"] for r in records if r["panel"]=="blood15_regenie")
    assert blood_total==5323
    write(output/"trait_progress.tsv",records)
    ended=datetime.now().astimezone().isoformat(timespec="seconds")
    summary=dict(observation_start=started,observation_end=ended,dataset_trait_rows=len(records),
                 baseline_unique_trait_names=82,panel_counts=dict(Counter(r["panel"]for r in records)),
                 output_definition="Nonempty method output plus an existing method-native success marker (including touch markers). SuSiE additionally requires diagnostics; convergence is reported separately.",
                 scopes="Prior 82-phenotype inventory across 99 GWAS-source records, plus 15 additional REGENIE blood records.",
                 deferred_definition="Regions outside current fit manifests, including size/footprint scope review, oversized regions and declared MHC deferrals.",
                 provenance_note="The blood15 run inherited an unrelated freeze.json. Its own loci.tsv and region_counts.json define the blood15 denominator.",
                 recovered_outputs="Successful isolated recovery outputs are selected additively, retaining original failure counts.",
                 scientific_qc="This table summarizes computational status, SuSiE convergence and FINEMAP cap/search flags; remaining scientific QC is retained in the regional records.",
                 totals_by_panel={panel:{n:sum(r[n]for r in records if r['panel']==panel)for n in ('regions','planned','finemap_complete','susie_complete','susie_converged','susie_not_converged','remaining_dual','deferred','shared_fit')}for panel in sorted({r['panel']for r in records})})
    (output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary),flush=True)
    for row in records:
        if row["panel"]=="blood15_regenie": print(json.dumps(row),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("project",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    main(args.project,args.output)
