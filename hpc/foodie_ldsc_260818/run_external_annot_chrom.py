#!/usr/bin/env python3
"""Build one chromosome of an hg38 LDSC annotation and LD score."""

from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pipeline-root", type=Path, required=True)
    parser.add_argument("--global-config", type=Path, required=True)
    parser.add_argument("--stem", required=True)
    parser.add_argument("--chrom", required=True)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    if args.chrom not in {str(chrom) for chrom in range(1, 23)}:
        raise ValueError(f"Expected chromosome 1-22, got {args.chrom}")

    sys.path.insert(0, str(args.pipeline_root))
    from pipelines.gwas_ldsc.paths import default_runs_root, load_ldsc_tool_cfg
    from runners._toml_util import resolve_sif
    from runners.run_gwas_ldsc import _load_global
    from utils.gwas_ldsc import (
        make_custom_annot_chr,
        merge_annot_chr,
        run_ldsc_l2_chr,
    )

    config = _load_global(args.global_config)
    runs_root = default_runs_root(config)
    replicate = args.stem.split(".", 1)[0]
    source_bed = runs_root / "beds" / replicate / f"{args.stem}.bed3"
    if not source_bed.is_file():
        raise FileNotFoundError(source_bed)

    annot_dir = runs_root / "split_annot" / args.stem
    annot_dir.mkdir(parents=True, exist_ok=True)
    staged_bed = annot_dir / f"{args.stem}.hg38.bed"
    if not staged_bed.exists():
        shutil.copy2(source_bed, staged_bed)

    tool_config = load_ldsc_tool_cfg(config)
    reference = tool_config["ref"]
    biotools = resolve_sif(config, "biotools")
    custom = make_custom_annot_chr(
        bed_path=staged_bed,
        chrom=args.chrom,
        annot_dir=annot_dir,
        ref=reference,
        biotools_sif=biotools,
        threads=args.threads,
    )
    merge_annot_chr(
        stem=args.stem,
        chrom=args.chrom,
        custom_gz=custom,
        annot_dir=annot_dir,
        ref=reference,
        biotools_sif=biotools,
        threads=args.threads,
    )
    result = run_ldsc_l2_chr(
        stem=args.stem,
        chrom=args.chrom,
        annot_dir=annot_dir,
        ref=reference,
        biotools_sif=biotools,
        threads=args.threads,
        runs_root=runs_root,
    )
    print(result)


if __name__ == "__main__":
    main()
