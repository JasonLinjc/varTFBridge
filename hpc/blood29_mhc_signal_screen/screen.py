#!/usr/bin/env python3
"""Screen the MHC in unmasked EUR_CELL_2020 marginal GWAS summary statistics."""

import argparse
import csv
import gzip
import math
import mmap
from bisect import bisect_right
from pathlib import Path

from prepare import orientation


P_THRESHOLD = 5e-8
WINDOWS = {"core": (28510120, 33480577), "benchmark_mask": (25000000, 34000000)}
REQUIRED = "SNP CHR BP ALLELE1 ALLELE0 A1FREQ BETA SE P_BOLT_LMM INFO".split()


def chain_blocks(path):
    """Read ungapped blocks of the primary chr6 hg19-to-hg38 chain."""
    selected = False
    with gzip.open(path, "rt") as handle:
        for line in handle:
            fields = line.split()
            if not fields:
                continue
            if fields[0] == "chain":
                if selected:
                    return
                selected = fields[2:5] == ["chr6", "171115067", "+"] and (
                    fields[7:10] == ["chr6", "170805979", "+"]
                ) and fields[12] == "6"
                if selected:
                    old, new = int(fields[5]), int(fields[10])
            elif selected:
                size = int(fields[0])
                yield old, old + size, new
                if len(fields) == 3:
                    old += size + int(fields[1])
                    new += size + int(fields[2])


def position(value):
    try:
        return int(value)
    except ValueError:
        parsed = float(value)
        if not parsed.is_integer():
            raise ValueError(f"Nonintegral source position: {value}")
        return int(parsed)


def key(line):
    fields = line.split(b"\t", 3)
    return int(fields[1]), position(fields[2])


def line_bound(data, start, goal):
    low, high = start, len(data)
    while low < high:
        middle = (low + high) // 2
        previous = data.rfind(b"\n", low, middle)
        offset = previous + 1 if previous >= 0 else low
        end = data.find(b"\n", offset)
        if end < 0:
            end = len(data)
        if key(data[offset:end]) < goal:
            low = min(end + 1, len(data))
        else:
            high = offset
    return low


def region_rows(path, low, high):
    with path.open("rb") as handle, mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ) as data:
        header = data.readline().decode().split()
        if not set(REQUIRED) <= set(header) or header[1:3] != ["CHR", "BP"]:
            raise ValueError(f"Unexpected source header in {path}")
        start = line_bound(data, data.tell(), (6, low))
        data.seek(start)
        last = (6, low)
        for line in iter(data.readline, b""):
            coordinate = key(line)
            if coordinate < last:
                raise ValueError(f"Unsorted regional input {path}: {coordinate} after {last}")
            if coordinate > (6, high):
                return
            last = coordinate
            yield dict(zip(header, line.decode().split()))
        raise ValueError(f"No downstream flank after the region in {path}")


def number(value):
    try:
        return float(value)
    except ValueError:
        return math.nan


def screen_trait(path, windows, blocks, reference):
    starts = [old for old, _, _ in blocks]
    low = min(old + max(0, WINDOWS["benchmark_mask"][0] - 1 - new) + 1
              for old, end, new in blocks if new <= WINDOWS["benchmark_mask"][1] - 1
              and new + end - old > WINDOWS["benchmark_mask"][0] - 1)
    high = max(old + min(end - old, WINDOWS["benchmark_mask"][1] - new)
               for old, end, new in blocks if new <= WINDOWS["benchmark_mask"][1] - 1
               and new + end - old > WINDOWS["benchmark_mask"][0] - 1)
    summary = {name: dict(raw_rows=0, raw_significant=0, common_qc_significant=0,
                          reference_ready=0, reference_ready_significant=0,
                          lead_rsid="", lead_hg38="", lead_p="", lead_ref_ready="",
                          ready_lead_rsid="", ready_lead_hg38="", ready_lead_p="")
               for name in windows}
    hits = []
    unmapped = 0
    for row in region_rows(path, low, high):
        pos19 = position(row["BP"])
        offset = bisect_right(starts, pos19 - 1) - 1
        old, end, new = blocks[offset]
        if not old <= pos19 - 1 < end:
            unmapped += 1
            continue
        pos38 = new + pos19 - old
        labels = [name for name, (start, stop) in windows.items() if start <= pos38 <= stop]
        if not labels:
            continue
        p = number(row["P_BOLT_LMM"])
        af, info, se, beta = (number(row[k]) for k in ("A1FREQ", "INFO", "SE", "BETA"))
        alleles = row["ALLELE1"], row["ALLELE0"]
        common = (all(math.isfinite(x) for x in (af, info, se, beta))
                  and 0.01 < af < 0.99 and info > 0.9 and se > 0
                  and alleles[0] != alleles[1] and all(a in {"A", "C", "G", "T"} for a in alleles))
        rsid = row["SNP"]
        ref = reference.get(rsid)
        ready = bool(common and ref and ref[:2] == (pos19, pos38)
                     and orientation(*alleles, *ref[2:4], af, ref[4]) is not None)
        significant = 0 <= p < P_THRESHOLD
        for name in labels:
            result = summary[name]
            result["raw_rows"] += 1
            result["raw_significant"] += significant
            result["common_qc_significant"] += common and significant
            result["reference_ready"] += ready
            result["reference_ready_significant"] += ready and significant
            if 0 <= p <= 1 and (result["lead_p"] == "" or p < result["lead_p"]):
                result.update(lead_rsid=rsid, lead_hg38=pos38, lead_p=p, lead_ref_ready=int(ready))
            if ready and 0 <= p <= 1 and (result["ready_lead_p"] == "" or p < result["ready_lead_p"]):
                result.update(ready_lead_rsid=rsid, ready_lead_hg38=pos38, ready_lead_p=p)
        if significant:
            hits.append([rsid, pos19, pos38, p, beta, se, *alleles, af, info,
                         int(common), int(ready), ",".join(labels)])
    if not summary["core"]["raw_rows"]:
        raise ValueError(f"No core MHC observations in {path}")
    return summary, hits, unmapped


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "source-dir", "reference", "chain", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    with args.manifest.open() as handle:
        traits = list(csv.DictReader(handle, delimiter="\t"))
    if len(traits) != 29 or len({row["trait"] for row in traits}) != 29:
        raise ValueError("Expected the complete 29-trait panel")
    blocks = list(chain_blocks(args.chain))
    if not blocks:
        raise ValueError("Primary chr6 chain was not found")
    reference = {}
    with gzip.open(args.reference, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            pos38 = int(row["pos38"])
            if WINDOWS["benchmark_mask"][0] <= pos38 <= WINDOWS["benchmark_mask"][1]:
                reference[row["rsid"]] = (
                    int(row["pos19"]), pos38, row["a1"], row["a2"], float(row["frequency"])
                )
    args.output.mkdir(parents=True, exist_ok=False)
    summaries = []
    with (args.output / "significant_variants.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow("trait rsid hg19 hg38 p beta se effect_allele other_allele eaf info common_qc reference_ready windows".split())
        for row in traits:
            trait = row["trait"]
            tag, suffix = Path(row["source_file"]).name.split("_EUR_CELL_2020", 1)
            if not suffix.startswith("_deMHC."):
                raise ValueError(f"Unexpected source manifest entry for {trait}")
            path = args.source_dir / f"{tag}_EUR_CELL_2020.hg19.BOLT.txt"
            summary, hits, unmapped = screen_trait(path, WINDOWS, blocks, reference)
            writer.writerows([trait, *hit] for hit in hits)
            for window, result in summary.items():
                summaries.append(dict(trait=trait, window=window, source=str(path),
                                      chain_gap_rows=unmapped, **result))
            print(trait, summary["core"]["raw_significant"], summary["core"]["reference_ready_significant"], flush=True)
    with (args.output / "trait_summary.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", lineterminator="\n", fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)


if __name__ == "__main__":
    main()
