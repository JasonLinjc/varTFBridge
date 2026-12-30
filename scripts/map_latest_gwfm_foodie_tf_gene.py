#!/usr/bin/env python3
"""Map current GWFM variants through K562 FOODIE footprints to TFs and genes.

This script intentionally uses only the Python standard library so it can run on
the HPC login node. Coordinates in the GWFM input are GRCh38 1-based variant
positions; BED and motif intervals are treated as 0-based half-open intervals.
"""

import argparse
import bisect
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path


def opener(path, mode="rt"):
    return gzip.open(path, mode, newline="") if str(path).endswith(".gz") else open(path, mode, newline="")


def chromosome(value):
    value = str(value)
    return value if value.startswith("chr") else f"chr{value}"


class IntervalIndex:
    def __init__(self, records, chrom_field, start_field, end_field):
        self.records = defaultdict(list)
        self.starts = {}
        for row in records:
            chrom = chromosome(row[chrom_field])
            self.records[chrom].append((int(float(row[start_field])), int(float(row[end_field])), row))
        for chrom, items in self.records.items():
            items.sort(key=lambda item: (item[0], item[1]))
            self.starts[chrom] = [item[0] for item in items]

    def point(self, chrom, position0):
        chrom = chromosome(chrom)
        items = self.records.get(chrom, [])
        if not items:
            return []
        stop = bisect.bisect_right(self.starts[chrom], position0)
        return [row for start, end, row in items[:stop] if position0 < end]

    def interval(self, chrom, start0, end0):
        chrom = chromosome(chrom)
        items = self.records.get(chrom, [])
        if not items:
            return []
        stop = bisect.bisect_left(self.starts[chrom], end0)
        return [row for start, end, row in items[:stop] if start < end0 and end > start0]


def read_tsv(path):
    with opener(path) as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def read_footprints(path):
    rows = []
    with open(path, newline="") as handle:
        for fields in csv.reader(handle, delimiter="\t"):
            if len(fields) < 4:
                continue
            rows.append({"chrom": fields[0], "start": fields[1], "end": fields[2], "foodie_id": fields[3]})
    return rows


def read_motif_assignments(path):
    result = {}
    for row in read_tsv(path):
        key = (chromosome(row["Chrom"]), int(row["Start"]), int(row["End"]))
        result[key] = row
    return result


def read_exact_changes(path):
    result = defaultdict(list)
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            if row.get("TF_change") in ("", "Unchange", None):
                continue
            result[(row.get("rsID", ""), row.get("foodie_id", ""))].append(
                f'{row.get("TF", "")}:{row.get("TF_change", "")}'
            )
    return {key: ";".join(sorted(set(values))) for key, values in result.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variants", required=True)
    parser.add_argument("--footprints", required=True)
    parser.add_argument("--motif-assignments", required=True)
    parser.add_argument("--exact-var2tfbs", required=True)
    parser.add_argument("--re2g", required=True)
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    footprints = read_footprints(args.footprints)
    fp_index = IntervalIndex(footprints, "chrom", "start", "end")
    motif_map = read_motif_assignments(args.motif_assignments)
    exact_changes = read_exact_changes(args.exact_var2tfbs)
    re2g = list(read_tsv(args.re2g))
    re2g_index = IntervalIndex(re2g, "#chr", "start", "end")

    overlap_fields = [
        "variant_key", "chrom", "pos", "ref", "alt", "allele_resolution",
        "has_local_alphagenome", "coverage_status", "in_prior_common_snv_union",
        "gwfm_ids", "traits", "n_traits",
        "max_pip", "min_gwfm_maf", "max_rhat", "foodie_id", "foodie_start", "foodie_end",
        "primary_tf", "candidate_tfs", "motif_assignment_status", "variant_in_primary_motif",
        "exact_allele_specific_tf_changes", "tf_evidence_level", "target_link_scope", "target_gene",
        "target_gene_ensembl", "re2g_score", "re2g_class", "re2g_element", "distance_to_tss",
    ]
    overlap_path = out_dir / "latest_gwfm_pip01_foodie_tf_gene_links.tsv.gz"
    priority_rows = []
    stats = defaultdict(int)
    unique_overlap = set()
    unique_primary_motif = set()
    unique_exact = set()
    unique_gene = set()

    with gzip.open(overlap_path, "wt", newline="") as out_handle:
        writer = csv.DictWriter(out_handle, fieldnames=overlap_fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for variant in read_tsv(args.variants):
            stats["input_variants"] += 1
            chrom = chromosome(variant["chrom"])
            position0 = int(variant["pos"]) - 1
            rsids = [value for value in variant.get("gwfm_ids", "").split(";") if value]
            fp_hits = fp_index.point(chrom, position0)
            if not fp_hits:
                continue
            unique_overlap.add(variant["variant_key"])
            for fp in fp_hits:
                key = (chrom, int(fp["start"]), int(fp["end"]))
                motif = motif_map.get(key, {})
                motif_start = motif.get("motif_genomic_start", "")
                motif_end = motif.get("motif_genomic_end", "")
                in_primary = False
                if motif_start not in ("", None) and motif_end not in ("", None):
                    in_primary = int(float(motif_start)) <= position0 < int(float(motif_end))
                exact = []
                for rsid in rsids:
                    value = exact_changes.get((rsid, fp["foodie_id"]))
                    if value:
                        exact.append(value)
                exact_text = ";".join(sorted(set(exact)))
                if exact_text:
                    tf_level = "exact_allele_specific_change"
                    unique_exact.add(variant["variant_key"])
                elif in_primary and motif.get("primary_TF"):
                    tf_level = "variant_overlaps_primary_tf_motif"
                    unique_primary_motif.add(variant["variant_key"])
                elif motif.get("primary_TF"):
                    tf_level = "footprint_tf_assignment"
                else:
                    tf_level = "foodie_footprint_only"

                direct_links = re2g_index.point(chrom, position0)
                if direct_links:
                    links = direct_links
                    scope = "direct_variant_overlap"
                else:
                    links = re2g_index.interval(chrom, int(fp["start"]), int(fp["end"]))
                    scope = "footprint_overlap" if links else ""
                if not links:
                    links = [None]
                links = sorted(
                    links,
                    key=lambda row: float(row.get("Score", 0) or 0) if row else -1,
                    reverse=True,
                )
                for rank, link in enumerate(links, 1):
                    row = {
                        **{field: variant.get(field, "") for field in overlap_fields},
                        "chrom": chrom,
                        "foodie_id": fp["foodie_id"],
                        "foodie_start": fp["start"],
                        "foodie_end": fp["end"],
                        "primary_tf": motif.get("primary_TF", ""),
                        "candidate_tfs": motif.get("candidate_TFs", ""),
                        "motif_assignment_status": motif.get("motif_assignment_status", ""),
                        "variant_in_primary_motif": str(in_primary).lower(),
                        "exact_allele_specific_tf_changes": exact_text,
                        "tf_evidence_level": tf_level,
                        "target_link_scope": scope,
                    }
                    if link:
                        row.update(
                            {
                                "target_gene": link.get("TargetGene", ""),
                                "target_gene_ensembl": link.get("TargetGeneEnsemblID", ""),
                                "re2g_score": link.get("Score", ""),
                                "re2g_class": link.get("class", ""),
                                "re2g_element": link.get("name", ""),
                                "distance_to_tss": link.get("distanceToTSS.Feature", ""),
                            }
                        )
                        unique_gene.add(variant["variant_key"])
                    writer.writerow(row)
                    stats["link_rows"] += 1
                    if rank == 1:
                        priority_rows.append(row)

    tf_rank = {
        "exact_allele_specific_change": 3,
        "variant_overlaps_primary_tf_motif": 2,
        "footprint_tf_assignment": 1,
        "foodie_footprint_only": 0,
    }
    priority_rows.sort(
        key=lambda row: (
            tf_rank.get(row["tf_evidence_level"], 0),
            float(row.get("max_pip", 0) or 0),
            float(row.get("re2g_score", 0) or 0),
        ),
        reverse=True,
    )
    priority_path = out_dir / "latest_gwfm_pip01_foodie_tf_gene_priority.tsv"
    with open(priority_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=overlap_fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(priority_rows)

    summary = {
        "input_variants": stats["input_variants"],
        "variants_overlapping_foodie_footprints": len(unique_overlap),
        "variants_with_exact_allele_specific_tf_change": len(unique_exact),
        "variants_overlapping_primary_tf_motif_without_existing_exact_change": len(unique_primary_motif - unique_exact),
        "variants_with_re2g_target": len(unique_gene),
        "variant_footprint_top_target_rows": len(priority_rows),
        "all_variant_footprint_gene_link_rows": stats["link_rows"],
        "coordinate_convention": "GWFM pos is GRCh38 1-based; interval matching uses pos-1 against BED half-open intervals",
        "large_links_file": str(overlap_path),
        "priority_file": str(priority_path),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
