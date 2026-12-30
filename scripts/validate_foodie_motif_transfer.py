#!/usr/bin/env python3
"""Fail closed on smoke discordance or loss/invalidity of HepG2 assignments."""

import argparse
import csv
import gzip
import json
from pathlib import Path


def rows(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def validate(root, mode):
    if mode == "smoke":
        observed = list(rows(root / "results/k562_smoke/K562.new_FOODIE_footprint_TF_motif_assignments.tsv.gz"))
        wanted = {r["footprint_id"]: r for r in observed}
        assert len(observed) == len(wanted) == 500
        baseline = {r["footprint_id"]: r for r in rows(root / "input/K562.new_FOODIE_footprint_TF_motif_assignments.tsv.gz") if r["footprint_id"] in wanted}
        assert baseline.keys() == wanted.keys()
        fields = ["Chrom", "Start", "End", "primary_TF", "primary_motif_id",
                  "motif_assignment_status", "n_centered_motif_hits"]
        differences = []
        for key, row in wanted.items():
            for field in fields:
                if row[field] != baseline[key][field]:
                    differences.append([key, field, baseline[key][field], row[field]])
            if set(row["candidate_TFs"].split(";")) != set(baseline[key]["candidate_TFs"].split(";")):
                differences.append([key, "candidate_TFs"])
        result = {"footprints": 500, "differences": len(differences),
                  "difference_examples": differences[:20], "passed": not differences}
    else:
        source = {(r["Chrom"], r["Start"], r["End"]) for r in rows(root / "input/HepG2_NDR_Called_Footprints.bed")}
        assert len(source) == 146321
        observed, ids, counts = set(), set(), {}
        for row in rows(root / "results/HepG2_motifs/HepG2.new_FOODIE_footprint_TF_motif_assignments.tsv.gz"):
            key = (row["Chrom"], row["Start"], row["End"])
            assert key not in observed and row["footprint_id"] not in ids
            observed.add(key)
            ids.add(row["footprint_id"])
            status = row["motif_assignment_status"]
            assert status in {"unique_best_TF", "ambiguous_TF_family", "no_significant_motif"}
            counts[status] = counts.get(status, 0) + 1
            if status != "no_significant_motif":
                assert float(row["primary_motif_p_value"]) <= 1e-5
                center = (float(row["motif_genomic_start"]) + float(row["motif_genomic_end"])) / 2
                assert int(row["Start"]) <= center < int(row["End"])
                assert row["primary_TF"] in row["candidate_TFs"].split(";")
        assert observed == source
        result = {"passed": True, "footprints": len(observed), "status_counts": counts,
                  "scope": "assignment structure, primary p-value and center; not TF binding validation"}
    path = root / "results" / f"motif_{mode}_validation.json"
    with path.open("x") as handle:
        json.dump(result, handle, indent=2)
    assert result["passed"], result
    print(json.dumps(result))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--mode", choices=["smoke", "full"], required=True)
    args = parser.parse_args()
    validate(args.root, args.mode)


if __name__ == "__main__":
    main()
