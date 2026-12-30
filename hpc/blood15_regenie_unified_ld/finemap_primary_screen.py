#!/usr/bin/env python3
"""Versioned FINEMAP-first FOODIE screening; never write into the fit tree."""

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, records, fields=None):
    fields = fields or list(dict.fromkeys(k for r in records for k in r))
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "xt") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def mark(path):
    return any((path / f).is_file() for f in ("success", "executed.success"))


def nonempty(path):
    try:
        return path.stat().st_size > 0
    except FileNotFoundError:
        return False


def design_key(value):
    m = re.fullmatch(r"(?:chr)?([0-9XY]+):(\d+):([ACGT])>([ACGT])", value)
    return m.groups() if m else None


def susie_status(original, override, job, deferred):
    if deferred:
        return "deferred", "", {}
    for path in (override, original / "susie"):
        if mark(path) and nonempty(path / "pip.tsv") and nonempty(path / "diagnostics.tsv"):
            diag = {r["metric"]: r["value"] for r in read(path / "diagnostics.tsv")}
            state = {"TRUE": "converged_output", "FALSE": "nonconverged_output"}.get(
                diag.get("converged"), "convergence_unknown_output")
            return state, str(path), diag
    state = job.get("state", "")
    if state == "TIMEOUT":
        # A serial job's timeout is not necessarily a timeout of its second region.
        state = "timeout_no_output" if job.get("susie_entered") == "yes" else "parent_timeout_stage_unknown"
    elif state in {"RUNNING", "PENDING", "COMPLETING", "CONFIGURING"}:
        state = "active_no_output"
    elif state:
        state = "no_output_" + state.lower()
    else:
        state = "no_output_state_unclassified"
    return state, "", {}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


HIT_COLS = """index trait locus_id variant_key rsid chrom position ref alt effect_allele
other_allele beta se n p finemap_pip finemap_map_cs ld_mac af_difference
footprint_cells cell_count finemap_source susie_state matches_frozen_case
matches_frozen_210 genetic_scope""".split()


def screen(root, stage, part, parts, only):
    assert sha(root / "loci.tsv") == (stage / "manifest.sha256").read_text().strip()
    sys.path.insert(0, str(root / "workflow"))
    from comparison_collect import Reference, interval_index
    from model_reader import model_result

    out = stage / (f"part_{part:02d}" if not only else "smoke")
    out.mkdir()
    fp = interval_index(root)  # checks all original BED SHA256 receipts
    assert len(read(root / "footprints.tsv")) == 21
    fasta = json.loads((root / "freeze.json").read_text())["fasta"]
    ref = Reference(fasta)
    panels = root.parent / "foodie210_evidence_tiers_20261106/small"
    panel210 = {design_key(r["variant_key"]): r for r in read(panels / "all210_readable_summary.tsv")}
    cases_path = root.parent / "foodie210_erythroid14_ld_audit_20261113/inventory/representative_cases.tsv"
    cases = defaultdict(list)
    for r in read(cases_path):
        k = design_key(r["variant_key"])
        if k:
            cases[k].append(r)
    panel210.pop(None, None)
    held_ld = {r["locus"] for r in read(stage / "ld_gwas_review.tsv")}
    jobs = {r["locus_hg38"]: r for r in read(stage / "scheduler_snapshot.tsv")}
    receipt = root / "finemap_gap_after_parent_20261119"
    overflow = root / "susie_ld_overflow_20261117/results"
    manifest = read(root / "loci.tsv")
    subset = [r for i, r in enumerate(manifest) if (r["index"] in only if only else i % parts == part)]
    all_qc, all_hits = [], []
    for i, r in enumerate(subset):
        if i % 100 == 0:
            print(f"part {part}: {i}/{len(subset)}", flush=True)
        loc = r["locus_id"]
        deferred = r["disposition"].startswith("defer_")
        ori = root / "traits" / r["trait"] / "loci" / loc
        recovery = receipt / "loci" / loc
        job = jobs.get(loc, {})
        state, src, sd = susie_status(ori, overflow / loc, job, deferred)
        qc = dict(r, susie_state=state, susie_source=src,
                  susie_iterations=sd.get("iterations", ""), susie_cs_count=sd.get("credible_sets", ""),
                  susie_rss_status=sd.get("rss_mismatch_status", ""),
                  tracked_slurm_task=job.get("slurm_task", ""), tracked_slurm_state=job.get("state", ""),
                  susie_in_finemap_first_screen=False, finemap_screen_qc="no_output",
                  reviewed_ld_gwas_warning=loc in held_ld, n_hits=0, finemap_source="")
        all_qc.append(qc)
        if deferred:
            qc["finemap_screen_qc"] = "deferred"
            continue
        # Prefer original results; a recovery must have passed its own validation.
        src_fm = ori
        if not (mark(ori / "finemap") and nonempty(ori / "finemap/output.snp")):
            rv = recovery / "receipt.json"
            if not rv.is_file() or json.loads(rv.read_text())["status"] != "validated_recovery_output":
                continue
            src_fm = recovery
        qc["finemap_source"] = str(src_fm / "finemap")
        try:
            ids = (src_fm / "ld.snplist").read_text().splitlines()
            ld = json.loads((src_fm / "ld.log").read_text())
            if not (mark(src_fm / "finemap") and (src_fm / "ld_prepared.success").is_file()
                    and ld["n"] == 24986 and ld["variants"] == len(ids) == len(set(ids))
                    and ld["method"] == "mean_imputed_centered_normalized_A1_dosage_Gram"):
                raise ValueError("LD or FINEMAP provenance/order receipt not valid")
            pip, cs, fm = model_result(src_fm, "finemap", ids, check_marker=False)
            cap = fm["posterior_at_cap"]
            cs_state = fm.get("cs_status", "available_or_map_k0")
            cap_flag = float(pip.sum()) >= 9.5 or (cap is not None and cap >= 0.9)
            qc.update(finemap_search_converged=fm["converged"], finemap_cap=cap,
                      finemap_sum_pip=float(pip.sum()), finemap_cap_flag=cap_flag,
                      finemap_cs_count=len(cs), finemap_cs_status=cs_state, finemap_n_snps=len(ids))
            reasons = []
            if not fm["converged"]:
                reasons.append("search_not_verified_converged")
            if cap is None or not math.isfinite(cap) or not 0 <= cap <= 1:
                reasons.append("cap_posterior_invalid")
            if cap_flag:
                reasons.append("causal_cap_review")
            if cs_state == "map_model_file_missing":
                reasons.append(cs_state)
            if loc in held_ld:
                reasons.append("historical_LD_GWAS_diagnostic_review")
            if reasons:
                qc["finemap_screen_qc"] = "hold:" + ";".join(reasons)
                continue
            sm = pd.read_csv(src_fm / "summary.tsv", sep="\t", dtype={"rsid": str})
            fq = pd.read_csv(src_fm / "ld.variant_qc.tsv", sep="\t", dtype={"rsid": str})
            if sm.rsid.tolist() != ids or fq.rsid.tolist() != ids:
                raise ValueError("LD / summary / frequency ID order mismatch")
            if not (np.isfinite(sm[["beta", "se", "n", "z", "effect_allele_frequency"]]).all().all()
                    and np.isfinite(fq[["ld_a1_frequency", "missing_rate"]]).all().all()
                    and (sm.se > 0).all() and (sm.n > 0).all()
                    and np.allclose(sm.ld_a1_frequency, fq.ld_a1_frequency, atol=0.0001, rtol=0)
                    and (abs(sm.effect_allele_frequency-fq.ld_a1_frequency) <= 0.1001).all()):
                raise ValueError("summary/LD frequency or finite-value checks failed")
            z = pd.read_csv(src_fm / "finemap/input.z", sep=r"\s+", dtype={"rsid": str})
            if not (z.rsid.tolist() == ids and z.allele1.equals(sm.allele1) and z.allele2.equals(sm.allele2)
                    and np.allclose(z.beta, sm.beta, atol=1e-10, rtol=1e-6)
                    and np.allclose(z.se, sm.se, atol=1e-10, rtol=1e-6)):
                raise ValueError("FINEMAP Z order or effect alleles mismatch")
            eligible = pip[pip >= 0.1]
            member = set().union(*cs.values())
            sm["af_difference"] = abs(sm.effect_allele_frequency - fq.ld_a1_frequency)
            sm["ld_mac"] = np.rint(49972*(1-fq.missing_rate)*np.minimum(
                fq.ld_a1_frequency, 1-fq.ld_a1_frequency))
            sm = sm.loc[sm.rsid.isin(eligible.index)].copy()
            chrom = "chr" + r["chrom"]
            cells_for_chrom = fp.get(chrom, {})
            hits = []
            for x in sm.itertuples(index=False):
                if x.af_difference > 0.1 or x.ld_mac < 20:
                    continue
                a1, a2, pos = x.allele1, x.allele2, int(x.position)
                if a1 not in ("A", "C", "G", "T") or a2 not in ("A", "C", "G", "T") or a1 == a2:
                    continue
                cells = []
                for cell, (starts, ends) in cells_for_chrom.items():
                    k = bisect_right(starts, pos - 1) - 1
                    if k >= 0 and pos - 1 < ends[k]:
                        cells.append(cell)
                if not cells:
                    continue
                ref_base = ref.base(chrom, pos - 1)
                if ref_base not in (a1, a2):
                    continue
                alt = a2 if a1 == ref_base else a1
                key = (r["chrom"], str(pos), ref_base, alt)
                hits.append(dict(index=r["index"], trait=r["trait"], locus_id=loc,
                                 variant_key=f"{r['chrom']}:{pos}:{ref_base}>{alt}", rsid=x.rsid,
                                 chrom=chrom, position=pos, ref=ref_base, alt=alt,
                                 effect_allele=a1, other_allele=a2, beta=x.beta, se=x.se, n=x.n, p=x.p,
                                 finemap_pip=float(eligible[x.rsid]), finemap_map_cs=x.rsid in member,
                                 ld_mac=int(x.ld_mac), af_difference=float(x.af_difference),
                                 footprint_cells=";".join(sorted(cells)), cell_count=len(cells),
                                 finemap_source=str(src_fm / "finemap"), susie_state=state,
                                 matches_frozen_case=key in cases, matches_frozen_210=key in panel210,
                                 genetic_scope="FINEMAP_screen_only_not_functional_validation"))
            qc.update(finemap_screen_qc="pass_screen", n_hits=len(hits))
            all_hits.extend(hits)
        except (OSError, KeyError, ValueError, AssertionError) as exc:
            qc.update(finemap_screen_qc="invalid_or_unreadable", finemap_error=str(exc))
    ref.file.close()
    write(out / "region_status.tsv", all_qc)
    write(out / "footprint_hits.tsv.gz", all_hits, HIT_COLS)
    (out / "DONE.json").write_text(json.dumps(dict(regions=len(all_qc), hits=len(all_hits))))


def merge(root, stage, parts):
    manifest = read(root / "loci.tsv")
    statuses, hits = [], []
    for i in range(parts):
        part = stage / f"part_{i:02d}"
        receipt = json.loads((part / "DONE.json").read_text())
        sub_qc = read(part / "region_status.tsv")
        with gzip.open(part / "footprint_hits.tsv.gz", "rt") as f:
            sub_hits = list(csv.DictReader(f, delimiter="\t"))
        assert (len(sub_qc), len(sub_hits)) == (receipt["regions"], receipt["hits"])
        statuses.extend(sub_qc)
        hits.extend(sub_hits)
    write_collection(manifest, stage / "collection", statuses, hits)


def write_collection(manifest, out, statuses, hits):
    manifest_map = {r["index"]: r for r in manifest}
    assert len(statuses) == len({r["index"] for r in statuses}) == len(manifest)
    assert all(all(r[k] == v for k, v in manifest_map[r["index"]].items()) for r in statuses)
    assert len(hits) == len({(r["index"], r["variant_key"]) for r in hits})
    assert len(hits) == sum(int(r["n_hits"]) for r in statuses)
    out.mkdir()
    statuses.sort(key=lambda r: int(r["index"]))
    hits.sort(key=lambda r: (-float(r["finemap_pip"]), int(r["index"]), r["variant_key"]))
    state = {r["index"]: r for r in statuses}
    missing_or_failed = {"nonconverged_output", "active_no_output", "convergence_unknown_output",
                         "timeout_no_output", "parent_timeout_stage_unknown"}
    review = [r for r in hits if r["matches_frozen_210"] == "True"
              and (r["susie_state"] in missing_or_failed or "no_output" in r["susie_state"])]
    write(out / "region_status.tsv", statuses)
    write(out / "footprint_hits.tsv.gz", hits, HIT_COLS)
    write(out / "suSiE_longtail_exact_frozen_candidate_triage.tsv",
          [dict(r, decision="cross_trait_context_only_no_automatic_refit") for r in review],
          HIT_COLS + ["decision"])
    top = [r for r in hits if "K562" in r["footprint_cells"].split(";")][:20]
    write(out / "top20_K562_screen_hits.tsv", top, HIT_COLS)
    assert all(state[r["index"]]["finemap_screen_qc"] == "pass_screen" for r in hits)
    details = dict(panel="blood15_regenie", traits=len({r["trait"] for r in manifest}),
                   regions_manifest=len(statuses), regional_finemap_states=Counter(
                       r["finemap_screen_qc"] for r in statuses),
                   susie_states=Counter(r["susie_state"] for r in statuses),
                   hits=len(hits), unique_variants=len({r["variant_key"] for r in hits}),
                   hit_regions=len({r["index"] for r in hits}),
                   hit_cells=Counter(c for r in hits for c in r["footprint_cells"].split(";")),
                   hit_traits=Counter(r["trait"] for r in hits),
                   manuscript_case_exact_cross_trait_hits=[r for r in hits if r["matches_frozen_case"] == "True"],
                   k562_unique_variants=len({r["variant_key"] for r in hits if "K562" in r["footprint_cells"].split(";")}),
                   longtail_frozen_210_cross_trait_matches=len(review),
                   susie_pips_used=0, result_scope="screen; no full regional validation or functional claim")
    (out / "summary.json").write_text(json.dumps(details, indent=2) + "\n")


def repair_empty(root, stage, baseline):
    """Correct only empty PIP-gate sets; no LD preparation, fits or new hits."""
    assert sha(root / "loci.tsv") == (stage / "manifest.sha256").read_text().strip()
    original = read(baseline / "region_status.tsv")
    with gzip.open(baseline / "footprint_hits.tsv.gz", "rt") as f:
        hits = list(csv.DictReader(f, delimiter="\t"))
    statuses = [dict(r) for r in original]
    repairs = []
    for r in statuses:
        if (r["finemap_screen_qc"], r.get("finemap_error")) != (
            "invalid_or_unreadable", "cannot convert float NaN to integer",
        ):
            continue
        src = Path(r["finemap_source"]) / "output.snp"
        pips = pd.read_csv(src, sep=r"\s+", usecols=["rsid", "prob"])
        assert len(pips) == int(r["finemap_n_snps"]) and pips.rsid.is_unique
        assert np.isfinite(pips.prob).all() and pips.prob.between(0, 1).all()
        assert pips.prob.max() < 0.1, f"Nonempty PIP gate: {r['locus_id']}; full rescreen needed"
        assert r["finemap_search_converged"] == "True" and r["finemap_cap_flag"] == "False"
        assert r["reviewed_ld_gwas_warning"] == "False" and r["finemap_cs_status"] != "map_model_file_missing"
        repairs.append(dict(index=r["index"], locus_id=r["locus_id"], finemap_source=str(src),
                            original_screen_status=r["finemap_screen_qc"], original_screen_error=r["finemap_error"],
                            new_screen_status="pass_screen", max_pip=float(pips.prob.max()),
                            reason="empty_PIP_set_verified"))
        r.update(finemap_screen_qc="pass_screen", screening_correction="empty_PIP_set_verified",
                 original_screen_qc=r["finemap_screen_qc"], n_hits="0")
    assert repairs
    targets = {r["index"] for r in repairs}
    assert all(a == b for a, b in zip(original, statuses) if a["index"] not in targets)
    assert not any(r["index"] in targets for r in hits)
    write_collection(read(root / "loci.tsv"), stage / "collection", statuses, hits)
    write(stage / "collection/empty_gate_corrections.tsv", repairs)
    print(f"Corrected {len(repairs)} empty-PIP regions; preserved {len(hits)} hits", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("stage", type=Path)
    p.add_argument("--part", type=int, default=0)
    p.add_argument("--parts", type=int, required=True)
    p.add_argument("--only", nargs="*", default=[])
    p.add_argument("--merge", action="store_true")
    p.add_argument("--repair-empty", type=Path)
    args = p.parse_args()
    if args.repair_empty:
        repair_empty(args.root, args.stage, args.repair_empty)
    elif args.merge:
        merge(args.root, args.stage, args.parts)
    else:
        screen(args.root, args.stage, args.part, args.parts, set(args.only))


if __name__ == "__main__":
    main()
