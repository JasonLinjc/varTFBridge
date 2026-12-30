#!/usr/bin/env python3
"""Join the existing 15-trait blood GCTB GWFM PIPs to the 29-trait benchmark.

The historical GCTB analysis used the official 13M GCTB LD resources in hg19;
the repository's ``snpRes_hg38`` files append lifted hg38 coordinates.  PIPs
are joined by trait and rsID, so coordinate liftover does not alter the value.
"""

from __future__ import annotations

import argparse
import math
import shutil
from pathlib import Path

import numpy as np
import pandas as pd


BENCHMARK_TO_GCTB = {
    "hematocrit": "HP",
    "hemoglobin": "HC",
    "high_light_scatter_reticulocyte_count": "HLDRC",
    "high_light_scatter_reticulocyte_percentage": "HLSRP",
    "immature_reticulocyte_fraction": "IRF",
    "lymphocyte_count": "Lymphocyte",
    "lymphocyte_percentage": "LP",
    "mean_corpuscular_hemoglobin": "MCH",
    "mean_corpuscular_hemoglobin_concentration": "MCHC",
    "mean_corpuscular_volume": "MCV",
    "mean_sphered_cell_volume": "MSCV",
    "red_blood_cell_count": "RBC",
    "red_cell_distribution_width": "RBCDW",
    "reticulocyte_count": "RC",
    "reticulocyte_percentage": "RP",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--comparison-dir",
        type=Path,
        default=Path("results/fine_mapping_consensus/inputs"),
    )
    parser.add_argument(
        "--gctb-dir",
        type=Path,
        default=Path("data/GWFM_erythroids/snpRes_hg38"),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path(
            "results/fine_mapping_consensus/inputs/blood_three_method_download"
        ),
    )
    parser.add_argument("--chunksize", type=int, default=750_000)
    return parser.parse_args()


def finite(value: object) -> float | None:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def rank_correlation(frame: pd.DataFrame, left: str, right: str) -> float:
    observed = frame[[left, right]].dropna()
    if len(observed) < 3:
        return np.nan
    return float(observed.corr(method="spearman").iloc[0, 1])


def top_variant(frame: pd.DataFrame, column: str) -> tuple[str, float]:
    observed = frame.dropna(subset=[column])
    if observed.empty:
        return "", np.nan
    row = observed.loc[observed[column].idxmax()]
    return str(row["rsid"]), float(row[column])


def main() -> None:
    args = parse_args()
    variant_path = args.comparison_dir / "blood_variant_pip_comparison.tsv"
    status_path = args.comparison_dir / "blood_status.tsv"
    args.output_dir.mkdir(parents=True, exist_ok=True)

    wanted: dict[str, set[str]] = {trait: set() for trait in BENCHMARK_TO_GCTB}
    for chunk in pd.read_csv(
        variant_path, sep="\t", usecols=["trait", "rsid"], chunksize=args.chunksize
    ):
        covered = chunk[chunk["trait"].isin(wanted)]
        for trait, frame in covered.groupby("trait"):
            wanted[trait].update(frame["rsid"].dropna().astype(str))

    gctb_pips: dict[tuple[str, str], float] = {}
    coverage_rows = []
    for trait, gctb_trait in BENCHMARK_TO_GCTB.items():
        path = args.gctb_dir / f"{gctb_trait}.snpRes"
        if not path.is_file():
            raise SystemExit(f"Missing historical blood GCTB result: {path}")
        found = 0
        for chunk in pd.read_csv(
            path,
            sep="\t",
            usecols=["Name", "PIP"],
            dtype={"Name": str},
            chunksize=args.chunksize,
        ):
            matched = chunk[chunk["Name"].isin(wanted[trait])]
            for row in matched.itertuples(index=False):
                pip = finite(row.PIP)
                if pip is not None:
                    gctb_pips[(trait, str(row.Name))] = pip
                    found += 1
        coverage_rows.append(
            {
                "benchmark_trait": trait,
                "gctb_trait": gctb_trait,
                "wanted_rsids": len(wanted[trait]),
                "matched_gctb_pips": found,
                "source_file": str(path),
                "provenance": "historical GCTB hg19 LD; output coordinates lifted to hg38",
            }
        )
        print(f"{trait}: matched {found:,}/{len(wanted[trait]):,} rsIDs", flush=True)

    compact = []
    output_variant = args.output_dir / "variant_pip_comparison.tsv"
    first = True
    for chunk in pd.read_csv(variant_path, sep="\t", chunksize=args.chunksize):
        keys = zip(chunk["trait"].astype(str), chunk["rsid"].astype(str))
        chunk["gctb_pip"] = [gctb_pips.get(key, np.nan) for key in keys]
        methods = chunk[["gctb_pip", "susie_pip", "finemap_pip"]]
        chunk["methods_available"] = methods.notna().sum(axis=1)
        chunk["min_pip"] = methods.min(axis=1, skipna=True)
        chunk["mean_pip"] = methods.mean(axis=1, skipna=True)
        chunk["methods_pip_ge_0.1"] = methods.ge(0.1).sum(axis=1)
        chunk["methods_pip_ge_0.5"] = methods.ge(0.5).sum(axis=1)
        chunk.to_csv(
            output_variant,
            sep="\t",
            index=False,
            mode="w" if first else "a",
            header=first,
        )
        first = False
        compact.append(
            chunk[
                [
                    "trait",
                    "locus_id",
                    "rsid",
                    "gctb_pip",
                    "susie_pip",
                    "finemap_pip",
                ]
            ].copy()
        )

    variants = pd.concat(compact, ignore_index=True)
    locus_rows = []
    for (trait, locus_id), frame in variants.groupby(
        ["trait", "locus_id"], sort=False
    ):
        tops = {
            method: top_variant(frame, f"{method}_pip")
            for method in ("gctb", "susie", "finemap")
        }
        available_top_ids = [value[0] for value in tops.values() if value[0]]
        row: dict[str, object] = {
            "trait": trait,
            "locus_id": locus_id,
            "variants": len(frame),
            "all_available_methods_same_top": int(
                len(available_top_ids) >= 2 and len(set(available_top_ids)) == 1
            ),
        }
        for method in ("gctb", "susie", "finemap"):
            row[f"{method}_top_variant"] = tops[method][0]
            row[f"{method}_top_pip"] = tops[method][1]
            for threshold in (0.1, 0.5, 0.9):
                row[f"{method}_pip_ge_{threshold}"] = int(
                    frame[f"{method}_pip"].ge(threshold).sum()
                )
        for left, right in (
            ("gctb", "susie"),
            ("gctb", "finemap"),
            ("susie", "finemap"),
        ):
            row[f"spearman_{left}_{right}"] = rank_correlation(
                frame, f"{left}_pip", f"{right}_pip"
            )
        locus_rows.append(row)

    locus_columns = [
        "trait",
        "locus_id",
        "variants",
        "all_available_methods_same_top",
        "gctb_top_variant",
        "gctb_top_pip",
        "gctb_pip_ge_0.1",
        "gctb_pip_ge_0.5",
        "gctb_pip_ge_0.9",
        "susie_top_variant",
        "susie_top_pip",
        "susie_pip_ge_0.1",
        "susie_pip_ge_0.5",
        "susie_pip_ge_0.9",
        "finemap_top_variant",
        "finemap_top_pip",
        "finemap_pip_ge_0.1",
        "finemap_pip_ge_0.5",
        "finemap_pip_ge_0.9",
        "spearman_gctb_susie",
        "spearman_gctb_finemap",
        "spearman_susie_finemap",
    ]
    pd.DataFrame(locus_rows)[locus_columns].to_csv(
        args.output_dir / "locus_method_comparison.tsv", sep="\t", index=False
    )
    shutil.copyfile(status_path, args.output_dir / "status.tsv")
    pd.DataFrame(coverage_rows).to_csv(
        args.output_dir / "gctb_trait_coverage.tsv", sep="\t", index=False
    )
    print(
        f"Wrote {len(variants):,} variant rows and {len(locus_rows)} locus rows to "
        f"{args.output_dir}"
    )


if __name__ == "__main__":
    main()
