#!/usr/bin/env python3
"""Read-only, independent checks of a completed FOODIE scaffold; JSON to stdout."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path


def read_tsv(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result-dir", required=True, type=Path)
    args = parser.parse_args()
    root = args.result_dir
    summary = json.loads((root / "summary.json").read_text())
    fp = {row["footprint_id"]: row for row in
          read_tsv(summary["inputs"]["assignments"]["path"])}
    audit = {row["footprint_id"]: row for row in
             read_tsv(root / "footprint_audit.tsv")}
    assert set(fp) == set(audit), "Footprint denominator differs"
    status_counts = Counter(row["motif_assignment_status"] for row in fp.values())
    for status, count in status_counts.items():
        assert summary["counts"][status] == count
    by_chrom = defaultdict(list)
    link_identity = set()
    for row in read_tsv(summary["inputs"]["re2g"]["path"]):
        chrom, a, b = row["#chr"], int(row["start"]), int(row["end"])
        gene = row["TargetGeneEnsemblID"].split(".")[0]
        key = (chrom, a, b, gene, row["TargetGeneTSS"])
        if key not in link_identity:
            link_identity.add(key)
            by_chrom[chrom].append((a, b))
    # Independent brute-force overlap count at first and last footprint per contig.
    samples = {}
    for fid, row in fp.items():
        samples.setdefault(row["Chrom"], []).append(fid)
    sample_ids = {fid for ids in samples.values() for fid in (ids[0], ids[-1])}
    for fid in sample_ids:
        row = fp[fid]
        a, b = int(row["Start"]), int(row["End"])
        expected = sum(x < b and y > a for x, y in by_chrom[row["Chrom"]])
        assert expected == int(audit[fid]["re2g_links"]), fid
    unique_edges = set()
    genes, used_fp = set(), set()
    tf_status, target_status = Counter(), Counter()
    per_fp, programs = Counter(), defaultdict(lambda: [set(), set(), 0])
    expression_zero = Counter()
    for row in read_tsv(root / "candidate_edges.tsv.gz"):
        fid = row["footprint_id"]
        source = fp[fid]
        assert row["tf_motif_label"] in source["candidate_TFs"].split(";")
        assert (row["chrom"], row["fp_start"], row["fp_end"]) == (
            source["Chrom"], source["Start"], source["End"])
        a, b, x, y = (int(row[k]) for k in (
            "fp_start", "fp_end", "element_start", "element_end"))
        assert min(b, y) - max(a, x) == int(row["overlap_bp"]) > 0
        key = (row["chrom"], x, y, row["target_gene_id"], row["target_tss"])
        assert key in link_identity
        edge = (fid, row["tf_motif_label"], *key)
        assert edge not in unique_edges, "Duplicate edge"
        unique_edges.add(edge)
        genes.add(row["target_gene_id"])
        used_fp.add(fid)
        per_fp[fid] += 1
        tf_status[row["tf_expression_status"]] += 1
        target_status[row["target_expression_status"]] += 1
        for field in ("tf_expression_tpm", "target_expression_tpm"):
            if row[field] and float(row[field]) == 0:
                expression_zero[field] += 1
        program = programs[row["tf_motif_label"]]
        program[0].add(fid)
        program[1].add(row["target_gene_id"])
        program[2] += 1
    for fid, row in audit.items():
        assert per_fp[fid] == int(row["candidate_edges"]), fid
    sizes = list(read_tsv(root / "program_sizes.tsv"))
    assert len(sizes) == len(programs) == summary["candidate_programs"]
    for row in sizes:
        p = programs[row["tf_motif_label"]]
        assert (len(p[0]), len(p[1]), p[2]) == tuple(
            int(row[k]) for k in ("footprints", "target_genes", "candidate_edges"))
    assert len(unique_edges) == summary["counts"]["candidate_edges"]
    assert len(used_fp) == summary["counts"]["footprints_with_edges"]
    assert len(fp) == summary["counts"]["footprints"]
    print(json.dumps({
        "checks_passed": True,
        "footprints_audited": len(fp),
        "edges_audited": len(unique_edges),
        "unique_target_genes": len(genes),
        "motif_label_programs": len(programs),
        "independent_bruteforce_overlap_samples": len(sample_ids),
        "sample_rule": "first and last footprint in each input contig",
        "tf_expression_status_edge_counts": dict(tf_status),
        "target_expression_status_edge_counts": dict(target_status),
        "zero_expression_edge_counts": dict(expression_zero),
        "top10_by_target_gene_count": sorted(
            sizes, key=lambda r: (-int(r["target_genes"]), r["tf_motif_label"]))[:10],
        "limits": "Structural consistency only; no biological validity, TF identity, "
                  "genetic enrichment, or cell-specificity test.",
    }, indent=2))


if __name__ == "__main__":
    main()
