"""Reanalyse frozen K562 matches and extract the blood-panel S-LDSC estimates."""
import argparse
import bisect
import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, rows):
    with path.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def block_p(differences):
    counts = Counter({0: 1})
    for delta in differences:
        updated = Counter()
        for total, n in counts.items():
            updated[total + delta] += n
            updated[total - delta] += n
        counts = updated
    observed = abs(sum(differences))
    return sum(n for score, n in counts.items() if abs(score) >= observed) / sum(counts.values())


def motif_test(strict):
    output = []
    for row in read(strict / "summary/chip_matched_summary.tsv"):
        if (row["scope"], row["endpoint"]) != ("union", "primary_peak"):
            continue
        differences = Counter()
        hits, controls = 0, 0
        pairs = read(strict / "results" / row["tf"] / "pairs_union.tsv.gz")
        for pair in pairs:
            assert pair["fp_chrom"] == pair["control_chrom"]
            assert {pair["fp_primary_peak"], pair["control_primary_peak"]} <= {"True", "False"}
            case = int(pair["fp_primary_peak"] == "True")
            control = int(pair["control_primary_peak"] == "True")
            hits += case
            controls += control
            differences[pair["fp_chrom"]] += case - control
        assert (len(pairs), hits, controls, len(differences)) == tuple(
            int(row[k]) for k in ("pairs", "footprint_bound", "control_bound", "chromosomes"))
        row.update(hit_ratio=hits / controls, block_p=block_p(list(differences.values())))
        output.append(row)
    assert len({r["tf"] for r in output}) == len(output) == 7
    ranked = sorted(output, key=lambda r: r["block_p"])
    q = 1.0
    for i in reversed(range(len(ranked))):
        q = min(q, ranked[i]["block_p"] * len(ranked) / (i + 1))
        ranked[i]["block_q_bh7"] = q
    return output


def snp_hits(strict, spec, sites):
    path = strict / "peaks" / (spec["file_accession"] + ".bed.gz")
    assert hashlib.md5(path.read_bytes()).hexdigest() == spec["md5sum"]
    points = defaultdict(list)
    for key in sites:
        chrom, pos, _ = key.split(":")
        points["chr" + chrom].append((int(pos) - 1, key))
    for values in points.values():
        values.sort()
    hits = set()
    with gzip.open(path, "rt") as handle:
        for line in handle:
            chrom, left, right = line.split()[:3]
            values = points.get(chrom, [])
            i = bisect.bisect_left(values, (int(left), ""))
            j = bisect.bisect_left(values, (int(right), ""))
            hits.update(key for _, key in values[i:j])
    return hits


def variant_summary(base, strict):
    path = base / "expanded_region_background_20261110/strict_ld/evidence/exploratory_matched_pairs.tsv.gz"
    matches = [r for r in read(path) if r["domain"] == "expanded"]
    sets = defaultdict(set)
    for row in matches:
        sets[row["target"]].add(row["control"])
        assert abs(float(row["weight"]) - 1 / 3) < 1e-12
    targets = set(sets)
    controls = {r["control"] for r in matches}
    assert not targets & controls
    assert (len(matches), len(targets), len(controls)) == (243, 81, 229)
    assert all(len(group) == 3 for group in sets.values())
    panel = json.loads((strict / "panel.json").read_text())
    results = {tf: snp_hits(strict, entry["primary"], targets | controls) for tf, entry in panel.items()}
    assert len(results) == 7
    results["any_of_seven"] = set.union(*results.values())
    rows = []
    for tf, hits in results.items():
        a = len(hits & targets)
        b = sum(r["control"] in hits for r in matches)
        rows.append(dict(tf=tf, case_hits=a, cases=len(targets), control_hit_appearances=b,
                         control_appearances=len(matches), distinct_controls=len(controls),
                         distinct_control_hits=len(controls & hits), case_rate=a / len(targets),
                         control_rate=b / len(matches), ratio=3 * a / b if b else "NA",
                         qc="descriptive_only_coverage_and_balance"))
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("base", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    strict = args.base / "k562_cognate_chip_matching_20261111/strict"
    motif = motif_test(strict)
    snps = variant_summary(args.base, strict)
    source = args.base / "foodie82_fp10_sldsc_20261118/collection/three_annotation_results.tsv"
    rows = read(source)
    assert len(rows) == 5166
    fields = ("panel", "trait", "cell", "annotation", "Enrichment", "Enrichment_std_error",
              "Enrichment_p", "q_three_annotations_5166", "qc_flags")
    subset = [{k: r[k] for k in fields} for r in rows if r["panel"] == "blood29"
              and r["cell"] in ("K562", "GM12878", "HepG2")]
    assert len({(r["trait"], r["cell"], r["annotation"]) for r in subset}) == len(subset) == 261
    write(args.output / "motif_chip.tsv", motif)
    write(args.output / "variant_chip.tsv", snps)
    write(args.output / "blood29_sldsc.tsv", subset)


if __name__ == "__main__":
    main()
