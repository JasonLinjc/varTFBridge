#!/usr/bin/env python3
"""Build a GWAS-independent FOODIE/motif/rE2G candidate network (v0.1.1).

This is a structural scaffold, not scMORE, causal inference, or a significance
test. BED inputs must use GRCh38 0-based half-open coordinates. Expression is
transcript TPM aggregated to stable Ensembl gene IDs. No implicit TF aliases,
species conversion, PIP combination, or expression-based edge removal.
"""

import argparse
from bisect import bisect_left, bisect_right
from collections import defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re


VERSION = "0.1.1"


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def table(path, required):
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(required) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}: malformed TSV row")
            yield row


def finite_number(value):
    result = float(value)
    if not math.isfinite(result) or result < 0:
        raise ValueError(f"Expected finite nonnegative number: {value}")
    return result


def stable_id(value):
    return value.split(".", 1)[0]


def load_expression(path, audit=None):
    """Do not silently count duplicate transcripts or sum ambiguous symbols."""
    totals = defaultdict(float)
    symbols = defaultdict(set)
    seen = {}
    excluded = {}
    for row in table(path, ["gene_id", "gene_name", "transcript_id", "tpm"]):
        gene = stable_id(row["gene_id"])
        transcript = row["transcript_id"]
        value = finite_number(row["tpm"])
        if not gene and (re.fullmatch(r"ERCC-\d{5}", transcript)
                         or transcript == "phiX174"):
            if transcript in excluded and excluded[transcript] != value:
                raise ValueError(f"Conflicting control transcript: {transcript}")
            excluded[transcript] = value
            continue
        if not gene.startswith("ENSG") or not transcript:
            raise ValueError("Expected human Ensembl gene and transcript IDs")
        identity = (gene, row["gene_name"], value)
        if transcript in seen:
            if seen[transcript] != identity:
                raise ValueError(f"Conflicting transcript: {transcript}")
            continue
        seen[transcript] = identity
        totals[gene] += value
        if row["gene_name"]:
            symbols[row["gene_name"]].add(gene)
    if audit is not None:
        audit.update({
            "excluded_control_transcripts": excluded,
            "human_transcripts": len(seen),
            "stable_human_genes": len(totals),
            "ambiguous_symbols": sum(len(ids) > 1 for ids in symbols.values()),
            "tpm_renormalized_after_control_exclusion": False,
        })
    return dict(totals), dict(symbols)


def tf_expression(label, totals, symbols):
    """Preserve motif labels; :: complexes require all components to match."""
    components = label.split("::")
    gene_ids = []
    for component in components:
        ids = symbols.get(component, set())
        if not ids:
            return "", "unmapped_symbol"
        if len(ids) != 1:
            return "", "ambiguous_symbol"
        gene_ids.append(next(iter(ids)))
    # Minimum component TPM is a descriptive availability measure, not a score.
    return min(totals[gene] for gene in gene_ids), (
        "complex_min_component_tpm" if len(components) > 1 else "exact_symbol"
    )


def interval(row, chrom, start, end):
    a, b = int(row[start]), int(row[end])
    if not row[chrom].startswith("chr") or a < 0 or b <= a:
        raise ValueError(f"Invalid BED interval: {row[chrom]}:{a}-{b}")
    return row[chrom], a, b


class LinkIndex:
    """Interval lookup supporting nested/overlapping elements without bedtools."""

    def __init__(self, rows, cell):
        self.rows = defaultdict(list)
        seen = {}
        for row in rows:
            chrom, start, end = interval(row, "#chr", "start", "end")
            if row["CellType"] != cell:
                raise ValueError(f"Unexpected rE2G CellType: {row['CellType']}")
            score = finite_number(row["Score"])
            if score > 1:
                raise ValueError("rE2G Score must be in [0,1]")
            gene = stable_id(row["TargetGeneEnsemblID"])
            if not gene.startswith("ENSG"):
                raise ValueError("Expected human Ensembl target gene ID")
            key = (chrom, start, end, gene, row["TargetGeneTSS"])
            if key in seen:
                if seen[key] != row:
                    raise ValueError(f"Conflicting duplicate rE2G link: {key}")
                continue
            seen[key] = row
            self.rows[chrom].append((start, end, row))
        self.starts = {}
        self.max_ends = {}
        for chrom, links in self.rows.items():
            links.sort(key=lambda item: (item[0], item[1]))
            self.starts[chrom] = [item[0] for item in links]
            maximum = -1
            self.max_ends[chrom] = []
            for _, end, _ in links:
                maximum = max(maximum, end)
                self.max_ends[chrom].append(maximum)

    def overlap(self, chrom, start, end):
        if chrom not in self.rows:
            return
        left = bisect_right(self.max_ends[chrom], start)
        right = bisect_left(self.starts[chrom], end)
        for a, b, row in self.rows[chrom][left:right]:
            if b > start:
                yield row, min(end, b) - max(start, a)


EDGE_FIELDS = [
    "cell_context", "assembly", "footprint_id", "chrom", "fp_start", "fp_end",
    "tf_motif_label", "candidate_tf_count", "motif_assignment_status",
    "tf_expression_tpm", "tf_expression_status", "element_start", "element_end",
    "element_class", "overlap_bp", "target_gene_id", "target_gene_symbol",
    "target_tss", "target_expression_tpm", "target_expression_status",
    "re2g_score", "evidence_type",
]


def build(assignments, links, expression, out_dir, cell):
    expression_audit = {}
    totals, symbols = load_expression(expression, expression_audit)
    required_links = [
        "#chr", "start", "end", "TargetGeneEnsemblID", "TargetGene",
        "TargetGeneTSS", "CellType", "Score", "class",
    ]
    index = LinkIndex(table(links, required_links), cell)
    out_dir = Path(out_dir)
    # Refuse overwriting historical outputs, even after a failed run.
    out_dir.mkdir(parents=True, exist_ok=False)
    counts = defaultdict(int)
    programs = defaultdict(lambda: {"genes": set(), "footprints": set(), "edges": 0})
    seen_ids, seen_coords = set(), set()
    with gzip.open(out_dir / "candidate_edges.tsv.gz", "wt") as handle:
        writer = csv.DictWriter(handle, fieldnames=EDGE_FIELDS, delimiter="\t")
        writer.writeheader()
        with open(out_dir / "footprint_audit.tsv", "w") as audit:
            audit_writer = csv.writer(audit, delimiter="\t")
            audit_writer.writerow(["footprint_id", "motif_status", "re2g_links",
                                   "candidate_edges", "raw_foodie_metrics_json"])
            required = ["footprint_id", "Chrom", "Start", "End", "candidate_TFs",
                        "n_candidate_TFs", "motif_assignment_status"]
            for fp in table(assignments, required):
                chrom, start, end = interval(fp, "Chrom", "Start", "End")
                fid = fp["footprint_id"]
                if not fid or fid in seen_ids or (chrom, start, end) in seen_coords:
                    raise ValueError(f"Empty/duplicate footprint identity: {fid}")
                seen_ids.add(fid)
                seen_coords.add((chrom, start, end))
                labels = list(dict.fromkeys(x for x in fp["candidate_TFs"].split(";") if x))
                status = fp["motif_assignment_status"]
                expected = ("no_significant_motif" if not labels else
                            "unique_best_TF" if len(labels) == 1 else
                            "ambiguous_TF_family")
                if len(labels) != int(fp["n_candidate_TFs"]) or status != expected:
                    raise ValueError(f"Inconsistent motif assignment: {fid}")
                overlaps = list(index.overlap(chrom, start, end))
                counts["footprints"] += 1
                counts[status] += 1
                counts["footprints_with_re2g"] += bool(overlaps)
                counts["footprints_with_edges"] += bool(overlaps and labels)
                emitted = 0
                for label in labels:
                    tf_tpm, tf_status = tf_expression(label, totals, symbols)
                    for link, overlap in overlaps:
                        gene = stable_id(link["TargetGeneEnsemblID"])
                        edge = dict(zip(EDGE_FIELDS, [
                            cell, "GRCh38", fid, chrom, start, end, label,
                            len(labels), status, tf_tpm, tf_status,
                            link["start"], link["end"], link["class"], overlap,
                            gene, link["TargetGene"], link["TargetGeneTSS"],
                            totals.get(gene, ""),
                            "matched" if gene in totals else "missing_gene",
                            link["Score"], "motif_foodie_predicted_re2g",
                        ]))
                        writer.writerow(edge)
                        program = programs[label]
                        program["genes"].add(gene)
                        program["footprints"].add(fid)
                        program["edges"] += 1
                        emitted += 1
                        counts["edges_tf_expression_unresolved"] += (
                            tf_status in {"unmapped_symbol", "ambiguous_symbol"}
                        )
                counts["candidate_edges"] += emitted
                metrics = {key: fp[key] for key in (
                    "Avg_Depth", "Din", "TDC_Ratio", "FP_Conv", "Env_Conv",
                    "Delta_Conv", "Num_CG",
                ) if key in fp}
                audit_writer.writerow([fid, status, len(overlaps), emitted,
                                       json.dumps(metrics, sort_keys=True)])
    with open(out_dir / "program_sizes.tsv", "w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["tf_motif_label", "footprints", "target_genes",
                         "candidate_edges"])
        for label, program in sorted(programs.items()):
            writer.writerow([label, len(program["footprints"]),
                             len(program["genes"]), program["edges"]])
    manifest = {
        "version": VERSION, "cell_context": cell, "assembly": "GRCh38",
        "coordinate_system": "0-based-half-open",
        "counts": dict(counts), "candidate_programs": len(programs),
        "expression_gene_count": len(totals),
        "expression_audit": expression_audit,
        "inputs": {role: {"path": str(Path(path).resolve()),
                         "sha256": sha256(path)}
                   for role, path in [("assignments", assignments),
                                      ("re2g", links), ("expression", expression)]},
        "implementation_sha256": sha256(__file__),
        "claims": "Structural candidate network only; no PIP, CTS, P value, "
                  "causal probability, or activation/repression direction.",
        "limitations": [
            "Genome and assay provenance require external verification.",
            "Motif symbols are not converted across species or aliases.",
            "Expression is one context, not differential or cell-specific evidence.",
            "rE2G links are predictions; TF identity remains motif-supported.",
            "No-significant-motif and no-link footprints remain in audit output.",
            "Raw FOODIE metrics are not occupancy probabilities.",
        ],
    }
    (out_dir / "summary.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assignments", type=Path, required=True)
    parser.add_argument("--re2g", type=Path, required=True)
    parser.add_argument("--expression", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--cell", default="K562")
    parser.add_argument("--assembly", choices=["GRCh38"], required=True)
    args = parser.parse_args()
    summary = build(args.assignments, args.re2g, args.expression, args.out_dir,
                    args.cell)
    print(json.dumps(summary["counts"], indent=2))


if __name__ == "__main__":
    main()
