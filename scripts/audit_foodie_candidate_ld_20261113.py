#!/usr/bin/env python3
"""Inventory LD provenance for the frozen 14-trait panel and 210 FOODIE candidates."""
import argparse
import bisect
import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

LD_METHOD = "mean_imputed_centered_normalized_A1_dosage_Gram"
REFERENCE = ("/__vartfbridge__/shared/databases/GWAS/hg38/"
             "UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr{chrom}_GEL")


def read(path, delimiter="\t"):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def write(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def json_read(path):
    return json.loads(path.read_text())


def nonempty(path):
    return path.is_file() and path.stat().st_size > 0


def workflow_matches(path):
    workflow = path / "workflow"
    runner = (workflow / "ld_for_locus.py").read_text()
    builder = (workflow / "make_ld.py").read_text()
    return (REFERENCE in (workflow / "prepare_mch.py").read_text()
            and "make_ld(Path(LD_PATTERN.format(" in runner
            and LD_METHOD in builder)


def region_check(row, root, status, workflow_ok, oversized):
    locus = root / "loci" / row["locus_id"]
    ld = locus / "ld.ld"
    log = locus / "ld.log"
    master = locus / "finemap/master"
    output = locus / "finemap/output.snp"
    snplist = locus / "ld.snplist"
    qc = locus / "ld_summary_qc.json"
    artifact_ready = all(nonempty(path) for path in (ld, log, master, output, snplist, qc))
    metadata = json_read(log) if nonempty(log) else {}
    input_qc = json_read(qc) if nonempty(qc) else {}
    master_rows = read(master, ";") if nonempty(master) else []
    master_row = master_rows[0] if len(master_rows) == 1 else {}
    ld_match = bool(master_row and Path(master_row["ld"]).resolve() == ld.resolve())
    z_match = bool(master_row and Path(master_row["z"]).resolve() == (locus / "finemap/input.z").resolve())
    shape_match = (metadata.get("variants") == input_qc.get("variants") == int(status["variants"]))
    is_unified = (artifact_ready and workflow_ok and ld_match and z_match and shape_match
                  and metadata.get("method") == LD_METHOD and metadata.get("n") == 24986
                  and input_qc.get("ld_reference_n") == 24986
                  and "hg38 BIM A1" in input_qc.get("allele_order", ""))
    return dict(trait=row["trait"], locus_id=row["locus_id"], chromosome=row["chrom"],
                start=row["start"], end=row["end"], branch="oversized" if oversized else "ordinary",
                source_region=str(locus), ld_source=str(ld.resolve()), ld_log=str(log),
                reference=REFERENCE.format(chrom=row["chrom"]) if workflow_ok else "",
                ld_method=metadata.get("method"), ld_n=metadata.get("n"),
                finemap_variants=status["variants"], finemap_execution=status["finemap"],
                susie_success_marker=status.get("susie_success", ""),
                ld_qc_artifacts_present=artifact_ready, ld_master_match=ld_match,
                z_master_match=z_match, ld_dimension_metadata_match=shape_match,
                ld_status=("verified_unified" if is_unified else "requires_provenance_review"))


def panel_inventory(base):
    panel = base / "erythroid14_regenie_clump_finemap_hg38_20260919"
    ordinary = base / "ordinary_finemap_only_20260928"
    oversized = base / "oversized_finemap_only_20260929"
    # The launch manifest covers 13 traits. The MCH pilot was linked separately.
    traits = sorted([row["trait"] for row in read(panel / "traits.tsv")] + ["MCH"])
    assert len(traits) == len(set(traits)) == 14
    large_roots = {(r["trait"], r["locus_id"]): Path(r["root"])
                   for r in json_read(oversized / "all_tasks.json")}
    status = {(r["trait"], r["locus_id"]): r
              for path in (ordinary, oversized) for r in read(path / "finemap_status.tsv")}
    assert len(status) == 4848 and len(large_roots) == 15
    workflow_qc, inventory = {}, {}
    for trait in traits:
        original = panel / "traits" / trait
        for row in read(original / "manifests/all_loci.tsv"):
            key = trait, row["locus_id"]
            assert key not in inventory and row["trait"] == trait
            source = large_roots.get(key, original)
            if source not in workflow_qc:
                workflow_qc[source] = workflow_matches(source)
            inventory[key] = region_check(row, source, status[key], workflow_qc[source], key in large_roots)
    assert set(status) == set(inventory)
    return traits, inventory


def candidate_review(evidence, traits, inventory):
    candidates = read(evidence / "small/all210_readable_summary.tsv")
    frozen = read(evidence / "evidence/all14_genetic_tier_overlay.tsv.gz")
    cases = read(evidence / "small/representative_cases.tsv")
    assert len(candidates) == len({r["variant_key"] for r in candidates}) == 210
    assert len(frozen) == len({(r["variant_key"], r["trait"], r["locus_id"]) for r in frozen}) == 1984
    assert {r["variant_key"] for r in frozen} == {r["variant_key"] for r in candidates}
    grouped, bounds = defaultdict(list), {}
    for (trait, _), item in inventory.items():
        grouped[trait, item["chromosome"]].append(item)
    for key, items in grouped.items():
        items.sort(key=lambda r: int(r["start"]))
        bounds[key] = [int(r["start"]) for r in items]
        assert all(int(a["end"]) < int(b["start"]) for a, b in zip(items, items[1:]))

    by_key = defaultdict(list)
    for row in frozen:
        by_key[row["variant_key"], row["trait"]].append(row)
        assert (row["trait"], row["locus_id"]) in inventory
    pairs, representatives = [], []
    case_by_key = {r["variant_key"]: r for r in cases}
    for candidate in candidates:
        key = candidate["variant_key"]
        chrom, pos, _ = key.split(":")
        pos = int(pos)
        for trait in traits:
            records = by_key[key, trait]
            windows = grouped.get((trait, chrom), [])
            i = bisect.bisect_right(bounds.get((trait, chrom), []), pos) - 1
            window = windows[i] if i >= 0 and pos <= int(windows[i]["end"]) else None
            if records:
                assert all(window and window["locus_id"] == r["locus_id"] for r in records)
            status = ("frozen_record_available" if records else "inside_window_no_frozen_record"
                      if window else "outside_regenie_analysis_windows")
            for record in records or [{}]:
                row = dict(variant_key=key, rsid=candidate["rsid"], trait=trait,
                           selected_trait=candidate["selected_trait"] == trait,
                           frozen_tier=candidate["current_tier"],
                           coverage=status, locus_id=window["locus_id"] if window else "",
                           ld_status=window["ld_status"] if window else "not_applicable",
                           finemap_pip=record.get("finemap_pip"),
                           gctb_pip_separate=record.get("gctb_PIP"),
                           scientific_qc=record.get("scientific_qc"),
                           regional_qc=record.get("scientific_qc_region"),
                           susie_status=record.get("susie_status"),
                           audit_basis=record.get("audit_basis"),
                           audit_source=record.get("audit_source"),
                           audit_usable=record.get("audit_usable"),
                           audit_pip_min=record.get("audit_pip_min"),
                           audit_pip_max=record.get("audit_pip_max"),
                           kmax10_saturation_screen=record.get("kmax10_saturation_screen"),
                           gctb_rhat_flag=record.get("gctb_rhat_flag"))
                pairs.append(row)
                if key in case_by_key and row["selected_trait"]:
                    representatives.append({**row, "manuscript_role": case_by_key[key]["manuscript_role"]})
    assert len(pairs) == 2940 and len(representatives) == 5
    return pairs, representatives


def main(base, out):
    evidence = base / "varTFBridge/foodie210_evidence_tiers_20261106"
    traits, inventory = panel_inventory(base)
    pairs, cases = candidate_review(evidence, traits, inventory)
    candidate_loci = {(r["trait"], r["locus_id"]) for r in pairs
                      if r["coverage"] == "frozen_record_available"}
    out.mkdir(exist_ok=False)
    write(out / "panel_ld_inventory.tsv", list(inventory.values()))
    write(out / "candidate_trait_ld_overlay.tsv", pairs)
    write(out / "representative_cases.tsv", cases)
    stats = []
    for trait in traits:
        regions = [r for (t, _), r in inventory.items() if t == trait]
        records = [r for r in pairs if r["trait"] == trait]
        counts = Counter(r["coverage"] for r in records)
        stats.append(dict(trait=trait, total_regions=len(regions),
                          ordinary=sum(r["branch"] == "ordinary" for r in regions),
                          oversized=sum(r["branch"] == "oversized" for r in regions),
                          verified_unified=sum(r["ld_status"] == "verified_unified" for r in regions),
                          validated_finemap_execution=sum(r["finemap_execution"] == "validated_execution" for r in regions),
                          ordinary_susie_success_marker=sum(r["susie_success_marker"] == "True" for r in regions),
                          candidate_regions=sum((r["trait"], r["locus_id"]) in candidate_loci for r in regions),
                          frozen_candidate_records=counts["frozen_record_available"],
                          inside_window_no_frozen_record=counts["inside_window_no_frozen_record"],
                          outside_windows=counts["outside_regenie_analysis_windows"]))
    write(out / "trait_summary.tsv", stats)
    manifest = {}
    for subpath in ("small/all210_readable_summary.tsv", "small/representative_cases.tsv",
                    "evidence/all14_genetic_tier_overlay.tsv.gz"):
        p = evidence / subpath
        manifest[str(p)] = hashlib.sha256(p.read_bytes()).hexdigest()
    (out / "source_checksums.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print("Regions:", Counter(r["ld_status"] for r in inventory.values()), flush=True)
    print("Candidate coverage:", Counter(r["coverage"] for r in pairs), flush=True)
    print("Candidate regions:", len(candidate_loci), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    main(args.base, args.output)
