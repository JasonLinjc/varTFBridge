#!/usr/bin/env python3
"""Reuse the genetic panel's reference validation/left normalization for AI edits."""

import argparse
from pathlib import Path
import sys

import pandas as pd


def main(args):
    sys.path.insert(0, str(args.base / "regenie_gtex_genomewide_20260921/workflow"))
    from common import normalize_variants

    frame = pd.read_csv(args.input, sep="\t", dtype={"chrom": str})
    valid, rejected = normalize_variants(frame, args.out / "bcftools")
    valid[["input_index", "key"]].to_csv(args.out / "normalized.tsv", sep="\t", index=False)
    rejected.to_csv(args.out / "reference_rejected.tsv", sep="\t", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--base", type=Path, required=True)
    main(parser.parse_args())
