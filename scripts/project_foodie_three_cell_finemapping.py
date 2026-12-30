#!/usr/bin/env python3
"""Project identical regional genetic evidence into three frozen networks.

v0.1.0: descriptive counts only; no combined posterior or enrichment test.
"""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
import math
from pathlib import Path

from build_foodie_regulon_scaffold import LinkIndex, sha256, table
from harmonize_foodie_tf_identity import CELLS, write_table


METHODS = {"FINEMAP": "finemap_pip", "GCTB": "gctb_PIP"}
ERYTHROID_TRAITS = (
    "HC", "HP", "RBC", "MCH", "MCHC", "MCV", "RBCDW", "MSCV", "MRV",
    "IRF", "RC", "RP", "HLDRC", "HLSRP",
)
VIEWS = ("all_valid", "qc_screened", "ordinary_qc", "expressed_both_reps_qc")


def flag(value):
    if str(value).lower() in ("true", "1"):
        return True
    if str(value).lower() in ("false", "0"):
        return False
    raise ValueError("Missing/invalid boolean: " + str(value))


def probability(value):
    if value in ("", None):
        return None
    number = float(value)
    return number if math.isfinite(number) and 0 <= number <= 1 else None


def variant_interval(key):
    chrom, pos, alleles = key.split(":")
    ref, alt = alleles.split(">")
    start = int(pos) - 1
    if start < 0 or not ref or not alt or set(ref + alt) - set("ACGT"):
        raise ValueError(key)
    return "chr" + chrom.removeprefix("chr"), start, start + len(ref)


def qc(row, saturated):
    common = not flag(row["low_ld_mac_lt20"])
    return {
        "FINEMAP": common and row["locus_id"] not in saturated,
        "GCTB": common and row["gctb_match_status"] == "exact_hg38_allele_pair"
        and not any(flag(row[x]) for x in (
            "gctb_rhat_flag", "gctb_rhat_missing_or_nonfinite",
            "gctb_pip_invalid", "gctb_skeptical",
            "cross_reference_af_difference_gt01",
        )),
    }


def add(stat, pip, locus):
    stat["variants"] += 1
    stat["pip_mass"] += pip
    stat["loci"].add(locus)
    for threshold, name in ((.1, "ge01"), (.5, "ge05"), (.9, "ge09")):
        if pip >= threshold:
            stat[name] += 1
            stat["loci_" + name].add(locus)


def new_stat():
    return {
        "variants": 0, "pip_mass": 0.0, "loci": set(),
        **{name: 0 for name in ("ge01", "ge05", "ge09")},
        **{"loci_" + name: set() for name in ("ge01", "ge05", "ge09")},
    }


def flatten(stat):
    return {k: len(v) if isinstance(v, set) else v for k, v in stat.items()}


def load_networks(identity, source):
    index_rows, network, metadata, background = [], {}, {}, {}
    for cell in CELLS:
        fp = {}
        for row in table(identity / f"{cell}.harmonized_edges.tsv.gz", []):
            fid = row["footprint_id"]
            item = fp.setdefault(fid, {
                "chrom": row["chrom"], "start": int(row["fp_start"]),
                "end": int(row["fp_end"]), "programs": {},
            })
            if row["identity_status"] != "resolved":
                continue
            pid = row["human_program_id"]
            p = item["programs"].setdefault(pid, {
                "genes": set(), "labels": set(), "motifs": set(),
                "expressed": all(row["human_tf_tpm_" + rep] != ""
                                 and float(row["human_tf_tpm_" + rep]) >= 1
                                 for rep in ("rep1", "rep2")),
            })
            p["genes"].add(row["target_gene_id"])
            p["labels"].add(row["tf_motif_label"])
            p["motifs"].update(row["supporting_motif_ids"].split(";"))
            identity_tuple = (row["human_tf_symbols"], row["human_ensembl_ids"])
            if pid in metadata:
                assert metadata[pid] == identity_tuple
            metadata[pid] = identity_tuple
        # Include every raw footprint to distinguish raw occupancy from a network.
        assignments = (
            source / "results/HepG2_motifs/HepG2.new_FOODIE_footprint_TF_motif_assignments.tsv.gz"
            if cell == "HepG2" else
            source / f"input/{cell}.new_FOODIE_footprint_TF_motif_assignments.tsv.gz"
        )
        sizes = defaultdict(lambda: {"footprints": set(), "genes": set()})
        for row in table(assignments, []):
            fid = row["footprint_id"]
            index_rows.append({
                "#chr": row["Chrom"], "start": row["Start"], "end": row["End"],
                "CellType": "ALL", "Score": "1", "TargetGeneEnsemblID": "ENSG_" + cell,
                "TargetGeneTSS": fid, "cell": cell, "fid": fid,
            })
        for fid, item in fp.items():
            for pid, p in item["programs"].items():
                sizes[pid]["footprints"].add(fid)
                sizes[pid]["genes"].update(p["genes"])
        background[cell] = {pid: {k: len(v) for k, v in d.items()} for pid, d in sizes.items()}
        network[cell] = fp
    return LinkIndex(index_rows, "ALL"), network, metadata, background


def programs_for_hits(hits, network):
    """One record per program, even for repeated footprints or multiple genes."""
    programs = {}
    for hit in hits:
        fid = hit["fid"]
        for pid, p in network.get(fid, {}).get("programs", {}).items():
            target = programs.setdefault(pid, {
                "footprints": set(), "genes": set(), "labels": set(),
                "motifs": set(), "expressed": p["expressed"],
            })
            assert target["expressed"] == p["expressed"]
            target["footprints"].add(fid)
            for key in ("genes", "labels", "motifs"):
                target[key].update(p[key])
    return programs


def main(args):
    import numpy as np
    import pandas as pd

    args.out.mkdir(parents=True, exist_ok=False)
    index, networks, metadata, background = load_networks(args.identity, args.source)
    source = args.panel / "traits" / args.trait
    expected = json.loads((source / "summary.json").read_text())
    locus_rows = list(table(source / "locus_qc.tsv", []))
    saturated = {r["locus_id"] for r in locus_rows if flag(r["kmax10_saturation_screen"])}
    input_file = source / "finemap_gctb_all.tsv.gz"
    counts, qc_flags = Counter(), Counter()
    denominators = defaultdict(new_stat)
    totals, program_stats = defaultdict(new_stat), defaultdict(new_stat)
    membership = Counter()
    pair_support = Counter()
    projection_fields = [
        "trait", "variant_key", "rsid", "locus_id", "oversized",
        "gwas_beta_alt", "ref", "alt", "finemap_pip", "gctb_PIP",
        "finemap_qc_screen", "gctb_qc_screen", "gctb_match_status",
        "gctb_GelmanRubin_R", "gctb_skeptical", "low_ld_mac_lt20",
        "cross_reference_af_difference_gt01", "kmax10_saturation_screen",
        "cell", "raw_footprint_ids", "human_program_ids", "network_variant",
    ]
    long_fields = projection_fields + [
        "human_program_id", "human_tf_symbols", "target_gene_ids",
        "program_footprint_ids", "motif_labels", "motif_ids",
        "tf_expressed_both_reps_tpm1",
    ]
    with gzip.open(args.out / "variant_network_projection.tsv.gz", "wt") as nh, gzip.open(
        args.out / "variant_program_projection.tsv.gz", "wt"
    ) as ph:
        nw = csv.DictWriter(nh, projection_fields, delimiter="\t")
        pw = csv.DictWriter(ph, long_fields, delimiter="\t")
        nw.writeheader()
        pw.writeheader()
        for chunk in pd.read_csv(input_file, sep="\t", dtype=str, keep_default_na=False,
                                 chunksize=100000):
            counts["input_rows"] += len(chunk)
            eligible = (
                chunk.reference_status.eq("reference_validated_normalized")
                & chunk.variant_key.ne("")
                & chunk.normalized_duplicate_key.eq("False")
                & chunk.finemap_duplicate_key.eq("False")
            )
            counts["excluded_reference_or_duplicates"] += int((~eligible).sum())
            d = chunk.loc[eligible].copy()
            counts["common_eligible_variants"] += len(d)
            for col in (
                "gctb_rhat_flag", "gctb_rhat_missing_or_nonfinite", "gctb_skeptical",
                "low_ld_mac_lt20", "cross_reference_af_difference_gt01",
            ):
                qc_flags[col] += int(d[col].eq("True").sum())
            # Vectorized broad interval filter, followed by exact overlap below.
            candidates = []
            for chrom, subframe in d.groupby("hg38_chrom", sort=False):
                chrom = "chr" + chrom.removeprefix("chr")
                if chrom not in index.rows:
                    continue
                start = subframe.hg38_pos.astype(int).to_numpy() - 1
                end = start + subframe.ref.str.len().to_numpy()
                left = np.searchsorted(index.max_ends[chrom], start, side="right")
                right = np.searchsorted(index.starts[chrom], end, side="left")
                candidates.extend(subframe.index[left < right])
            # Entire common universe provides method-specific denominators.
            lowmac = d.low_ld_mac_lt20.eq("True")
            screened = {
                "FINEMAP": ~lowmac & ~d.locus_id.isin(saturated),
                "GCTB": ~lowmac & d.gctb_match_status.eq("exact_hg38_allele_pair")
                & ~d.gctb_rhat_flag.eq("True")
                & ~d.gctb_rhat_missing_or_nonfinite.eq("True")
                & ~d.gctb_pip_invalid.eq("True") & ~d.gctb_skeptical.eq("True")
                & ~d.cross_reference_af_difference_gt01.eq("True"),
            }
            for method, col in METHODS.items():
                values = pd.to_numeric(d[col], errors="coerce")
                valid = values.between(0, 1) & np.isfinite(values)
                counts[method + "_missing_or_invalid"] += int((~valid).sum())
                for view in VIEWS[:3]:
                    mask = valid.copy()
                    if view != "all_valid":
                        mask &= screened[method]
                    if view == "ordinary_qc":
                        mask &= ~d.oversized.eq("True")
                    s = denominators[method, view]
                    s["variants"] += int(mask.sum())
                    s["pip_mass"] += float(values[mask].sum())
                    s["loci"].update(d.loc[mask, "locus_id"])
                    for threshold, name in ((.1, "ge01"), (.5, "ge05"), (.9, "ge09")):
                        selected = mask & values.ge(threshold)
                        s[name] += int(selected.sum())
                        s["loci_" + name].update(d.loc[selected, "locus_id"])
            for row in d.loc[candidates].to_dict("records"):
                chrom, start, end = variant_interval(row["variant_key"])
                by_cell = defaultdict(list)
                for hit, _ in index.overlap(chrom, start, end):
                    by_cell[hit["cell"]].append(hit)
                method_qc = qc(row, saturated)
                probabilities = {m: probability(row[c]) for m, c in METHODS.items()}
                cells_with_network = []
                for cell, hits in by_cell.items():
                    programs = programs_for_hits(hits, networks[cell])
                    counts[cell + "_raw_overlap_variants"] += 1
                    if programs:
                        cells_with_network.append(cell)
                        counts[cell + "_resolved_network_variants"] += 1
                    output = {k: row.get(k, "") for k in projection_fields}
                    output.update({
                        "cell": cell, "raw_footprint_ids": ";".join(sorted(h["fid"] for h in hits)),
                        "human_program_ids": ";".join(sorted(programs)),
                        "network_variant": bool(programs),
                        "finemap_qc_screen": method_qc["FINEMAP"],
                        "gctb_qc_screen": method_qc["GCTB"],
                        "kmax10_saturation_screen": row["locus_id"] in saturated,
                    })
                    nw.writerow(output)
                    for pid, p in programs.items():
                        pw.writerow({
                            **output, "human_program_id": pid,
                            "human_tf_symbols": metadata[pid][0],
                            "target_gene_ids": ";".join(sorted(p["genes"])),
                            "program_footprint_ids": ";".join(sorted(p["footprints"])),
                            "motif_labels": ";".join(sorted(p["labels"])),
                            "motif_ids": ";".join(sorted(p["motifs"])),
                            "tf_expressed_both_reps_tpm1": p["expressed"],
                        })
                    if not programs:
                        continue
                    if all(method_qc.values()) and all(
                        p is not None and p >= .1 for p in probabilities.values()
                    ):
                        pair_support[cell, "both_ge01_qc"] += 1
                        if all(p >= .9 for p in probabilities.values()):
                            pair_support[cell, "both_ge09_qc"] += 1
                    for method, pip in probabilities.items():
                        if pip is None:
                            continue
                        for view in VIEWS:
                            if view != "all_valid" and not method_qc[method]:
                                continue
                            if view == "ordinary_qc" and flag(row["oversized"]):
                                continue
                            selected_programs = {
                                pid: p for pid, p in programs.items()
                                if view != "expressed_both_reps_qc" or p["expressed"]
                            }
                            if not selected_programs:
                                continue
                            add(totals[cell, method, view], pip, row["locus_id"])
                            for pid in selected_programs:
                                add(program_stats[cell, method, view, pid], pip, row["locus_id"])
                pattern = ";".join(sorted(cells_with_network)) or "no_resolved_network"
                for method, pip in probabilities.items():
                    if pip is not None and pip >= .1 and method_qc[method]:
                        membership[method, pattern] += 1
            print(args.trait, "scanned", counts["input_rows"], flush=True)
    assert counts["input_rows"] == expected["rows"], (counts, expected)
    for method in METHODS:
        for cell in CELLS:
            for view in VIEWS:
                totals[cell, method, view]  # Retain zero-result cells explicitly.
    comparison = []
    for (cell, method, view), stat in sorted(totals.items()):
        den = denominators[method, "qc_screened" if view == VIEWS[-1] else view]
        comparison.append({
            "trait": args.trait, "cell": cell, "method": method, "view": view,
            **flatten(stat),
            **{"universe_" + k: v for k, v in flatten(den).items()},
            "ge01_capture_fraction": stat["ge01"] / den["ge01"] if den["ge01"] else "",
        })
    write_table(args.out / "cell_comparison.tsv", comparison)
    program_rows = []
    for (cell, method, view, pid), stat in sorted(program_stats.items()):
        program_rows.append({
            "trait": args.trait, "cell": cell, "method": method, "view": view,
            "human_program_id": pid, "human_tf_symbols": metadata[pid][0],
            **flatten(stat), **{"network_" + k: v for k, v in background[cell][pid].items()},
        })
    write_table(args.out / "program_comparison.tsv", program_rows)
    summary = {
        "trait": args.trait, "version": "0.1.0", "counts": counts, "qc_flags": qc_flags,
        "loci": len(locus_rows), "kmax_review_loci": len(saturated),
        "qc_pair_support": [{"cell": c, "category": k, "variants": v}
                            for (c, k), v in sorted(pair_support.items())],
        "qc_ge01_cell_membership_among_raw_overlaps": [
            {"method": m, "cell_membership": p, "variants": n}
            for (m, p), n in sorted(membership.items())
        ],
        "input": {"path": str(input_file), "sha256": sha256(input_file)},
        "identity_sha256": sha256(args.identity / "motif_identity.tsv"),
        "limitations": (
            "Regional FINEMAP universe, not all genome-wide GCTB variants. "
            "QC screens do not establish global convergence, LD compatibility or search robustness. "
            "Program PIP masses overlap and must not be summed. No enrichment inference."
        ),
    }
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "identity", "panel", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--trait", choices=ERYTHROID_TRAITS, required=True)
    main(p.parse_args())
