#!/usr/bin/env python3
"""Prepare matched benchmark loci from the audited hg38 EUR_CELL_2020 inputs."""

import argparse
import csv
import gzip
import math
from collections import Counter
from itertools import groupby
from pathlib import Path

from prepare_trait_loci import Candidate, LocusIndex, select_nonoverlapping_loci


MANIFEST_FIELDS = (
    "trait", "locus_id", "chrom", "start", "end", "lead_variant",
    "lead_position", "lead_p", "lead_log10p", "n_variants_raw",
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trait", required=True)
    parser.add_argument("--harmonized", required=True, type=Path)
    parser.add_argument("--root", required=True, type=Path)
    args = parser.parse_args()

    candidates = []
    with gzip.open(args.harmonized, "rt") as handle:
        reader = csv.reader(handle, delimiter="\t")
        fields = next(reader)
        rsid, chrom, pos, pvalue, n = (
            fields.index(name) for name in ("rsid", "chromosome", "position", "p", "n")
        )
        for row in reader:
            p = float(row[pvalue])
            if 0 <= p < 5e-8:
                if row[n] != "408112":
                    raise ValueError(f"Unexpected analysis N for {row[rsid]}: {row[n]}")
                candidates.append(
                    Candidate(row[rsid], int(row[chrom]), int(row[pos]),
                              -math.log10(max(p, 1e-300)), p)
                )

    loci = select_nonoverlapping_loci(args.trait, candidates, 1_500_000, 0)
    lookup = {locus.locus_id: locus for locus in loci}
    index = LocusIndex(loci)
    counts = Counter()

    def region_id(row):
        locus = index.find(int(row[chrom]), int(row[pos]))
        return locus.locus_id if locus else None

    with gzip.open(args.harmonized, "rt") as handle:
        reader = csv.reader(handle, delimiter="\t")
        if next(reader) != fields:
            raise ValueError("Harmonized input header changed during preparation")
        for locus_id, rows in groupby(reader, key=region_id):
            if locus_id is None:
                continue
            if locus_id in counts:
                raise ValueError(f"Harmonized input is out of regional order: {locus_id}")
            locus_dir = args.root / "loci" / locus_id
            locus_dir.mkdir(parents=True, exist_ok=True)
            with (locus_dir / "summary.raw.tsv").open("w", newline="") as summary, (
                locus_dir / "variants.extract"
            ).open("w") as extract:
                writer = csv.writer(summary, delimiter="\t", lineterminator="\n")
                writer.writerow(fields)
                for row in rows:
                    writer.writerow(row)
                    extract.write(f"{row[rsid]}\n")
                    counts[locus_id] += 1

    if counts.keys() != lookup.keys():
        raise ValueError("At least one significant region has no harmonized input rows")
    manifests = args.root / "trait_manifests"
    manifests.mkdir(exist_ok=True)
    with (manifests / f"{args.trait}.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(MANIFEST_FIELDS)
        for locus in loci:
            lead = locus.lead
            writer.writerow(
                [args.trait, locus.locus_id, locus.chrom, locus.start, locus.end,
                 lead.variant_id, lead.position, lead.p_value, lead.log10p,
                 counts[locus.locus_id]]
            )
    print(f"{args.trait}: {len(candidates)} significant SNPs, {len(loci)} regions", flush=True)


if __name__ == "__main__":
    main()
