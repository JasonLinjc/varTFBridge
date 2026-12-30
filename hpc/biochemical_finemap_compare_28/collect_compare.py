#!/usr/bin/env python3
"""Collect matched GCTB, SuSiE, and FINEMAP variant PIPs."""

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple


METHODS = ("gctb", "susie", "finemap")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--output-root", required=True, type=Path)
    parser.add_argument("--gctb-root", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    return parser.parse_args()


def as_float(value: Optional[str]) -> Optional[float]:
    try:
        number = float(value) if value not in (None, "") else None
    except ValueError:
        return None
    return number if number is not None and math.isfinite(number) else None


def read_tsv(path: Path) -> List[Dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_gctb_pips(
    gctb_root: Path, wanted_by_trait: Dict[str, set]
) -> Dict[Tuple[str, str], float]:
    result: Dict[Tuple[str, str], float] = {}
    for trait, wanted in wanted_by_trait.items():
        path = gctb_root / "results" / f"{trait}.snpRes"
        if not path.is_file():
            continue
        with path.open() as handle:
            header = handle.readline().split()
            required = {"Name", "PIP"}
            missing = required.difference(header)
            if missing:
                raise SystemExit(f"Missing {sorted(missing)} in {path}")
            name_index = header.index("Name")
            pip_index = header.index("PIP")
            for line_number, line in enumerate(handle, start=2):
                fields = line.split()
                if len(fields) != len(header):
                    raise SystemExit(
                        f"Malformed GCTB row {line_number} in {path}: "
                        f"expected {len(header)} fields, observed {len(fields)}"
                    )
                variant_id = fields[name_index]
                if variant_id in wanted:
                    pip = as_float(fields[pip_index])
                    if pip is not None:
                        result[(trait, variant_id)] = pip
    return result


def average_ranks(values: List[float]) -> List[float]:
    order = sorted(range(len(values)), key=values.__getitem__)
    ranks = [0.0] * len(values)
    index = 0
    while index < len(order):
        end = index + 1
        while end < len(order) and values[order[end]] == values[order[index]]:
            end += 1
        rank = (index + 1 + end) / 2
        for ordered_index in order[index:end]:
            ranks[ordered_index] = rank
        index = end
    return ranks


def pearson(left: List[float], right: List[float]) -> Optional[float]:
    if len(left) < 3:
        return None
    left_mean = sum(left) / len(left)
    right_mean = sum(right) / len(right)
    numerator = sum(
        (left_value - left_mean) * (right_value - right_mean)
        for left_value, right_value in zip(left, right)
    )
    left_ss = sum((value - left_mean) ** 2 for value in left)
    right_ss = sum((value - right_mean) ** 2 for value in right)
    denominator = math.sqrt(left_ss * right_ss)
    return numerator / denominator if denominator else None


def spearman(pairs: Iterable[Tuple[Optional[float], Optional[float]]]) -> Optional[float]:
    complete = [(left, right) for left, right in pairs if left is not None and right is not None]
    if len(complete) < 3:
        return None
    left, right = zip(*complete)
    return pearson(average_ranks(list(left)), average_ranks(list(right)))


def top_variant(rows: List[Dict[str, object]], key: str) -> Tuple[str, Optional[float]]:
    observed = [(row["rsid"], row[key]) for row in rows if row[key] is not None]
    return max(observed, key=lambda item: item[1]) if observed else ("", None)


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    manifest = read_tsv(args.manifest)
    wanted_by_trait: Dict[str, set] = defaultdict(set)
    locus_rows: Dict[str, List[Dict[str, object]]] = {}
    statuses = []

    for locus in manifest:
        trait = locus["trait"]
        locus_id = locus["locus_id"]
        locus_dir = args.output_root / "loci" / locus_id
        summary_path = locus_dir / "summary.tsv"
        susie_path = locus_dir / "susie" / "pip.tsv"
        finemap_path = locus_dir / "finemap" / "output.snp"
        complete = all(path.is_file() for path in (summary_path, susie_path, finemap_path))
        statuses.append(
            {
                "task_id": locus["task_id"],
                "trait": trait,
                "locus_id": locus_id,
                "complete": int(complete),
                "summary": int(summary_path.is_file()),
                "susie": int(susie_path.is_file()),
                "finemap": int(finemap_path.is_file()),
            }
        )
        if not complete:
            continue
        summary = read_tsv(summary_path)
        susie = {row["rsid"]: as_float(row["pip"]) for row in read_tsv(susie_path)}
        with finemap_path.open() as handle:
            finemap = {
                row["rsid"]: as_float(row["prob"])
                for row in csv.DictReader(handle, delimiter=" ", skipinitialspace=True)
            }
        rows: List[Dict[str, object]] = []
        for row in summary:
            variant_id = row["rsid"]
            wanted_by_trait[trait].add(variant_id)
            rows.append(
                {
                    "trait": trait,
                    "locus_id": locus_id,
                    "rsid": variant_id,
                    "chromosome": row["chromosome"],
                    "position": row["position"],
                    "allele1": row["allele1"],
                    "allele2": row["allele2"],
                    "beta": as_float(row["beta"]),
                    "se": as_float(row["se"]),
                    "p": as_float(row["p"]),
                    "gctb_pip": None,
                    "susie_pip": susie.get(variant_id),
                    "finemap_pip": finemap.get(variant_id),
                }
            )
        locus_rows[locus_id] = rows

    gctb_pips = load_gctb_pips(args.gctb_root, wanted_by_trait)
    variant_rows = []
    locus_summaries = []
    for locus_id, rows in locus_rows.items():
        for row in rows:
            row["gctb_pip"] = gctb_pips.get((row["trait"], row["rsid"]))
            available = [row[f"{method}_pip"] for method in METHODS if row[f"{method}_pip"] is not None]
            row["methods_available"] = len(available)
            row["min_pip"] = min(available) if available else None
            row["mean_pip"] = sum(available) / len(available) if available else None
            row["methods_pip_ge_0.1"] = sum(value >= 0.1 for value in available)
            row["methods_pip_ge_0.5"] = sum(value >= 0.5 for value in available)
            variant_rows.append(row)

        tops = {method: top_variant(rows, f"{method}_pip") for method in METHODS}
        available_top_ids = [value[0] for value in tops.values() if value[0]]
        summary = {
            "trait": rows[0]["trait"],
            "locus_id": locus_id,
            "variants": len(rows),
            "all_available_methods_same_top": int(
                len(available_top_ids) >= 2 and len(set(available_top_ids)) == 1
            ),
        }
        for method in METHODS:
            summary[f"{method}_top_variant"] = tops[method][0]
            summary[f"{method}_top_pip"] = tops[method][1]
            for threshold in (0.1, 0.5, 0.9):
                summary[f"{method}_pip_ge_{threshold}"] = sum(
                    row[f"{method}_pip"] is not None
                    and row[f"{method}_pip"] >= threshold
                    for row in rows
                )
        for left, right in (("gctb", "susie"), ("gctb", "finemap"), ("susie", "finemap")):
            summary[f"spearman_{left}_{right}"] = spearman(
                (row[f"{left}_pip"], row[f"{right}_pip"]) for row in rows
            )
        locus_summaries.append(summary)

    def write_rows(path: Path, rows: List[Dict[str, object]]) -> None:
        if not rows:
            path.write_text("")
            return
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=list(rows[0]),
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(rows)

    write_rows(args.output_dir / "variant_pip_comparison.tsv", variant_rows)
    write_rows(args.output_dir / "locus_method_comparison.tsv", locus_summaries)
    write_rows(args.output_dir / "status.tsv", statuses)
    print(
        f"Collected {len(locus_rows)}/{len(manifest)} complete loci and "
        f"{len(variant_rows)} matched variants"
    )


if __name__ == "__main__":
    main()
