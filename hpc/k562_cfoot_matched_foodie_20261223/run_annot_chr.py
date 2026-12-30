#!/usr/bin/env python3
"""Build one chromosome of cFOOT_matched_FOODIE_FP10 LDSC annot + l2 inside our own run dir."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pipeline-root", type=Path, required=True)
    parser.add_argument("--global-config", type=Path, required=True)
    parser.add_argument("--bed", type=Path, required=True)
    parser.add_argument("--stem", required=True)
    parser.add_argument("--annot-dir", type=Path, required=True)
    parser.add_argument("--chrom", required=True)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    sys.path.insert(0, str(args.pipeline_root))
    from pipelines.gwas_ldsc.paths import default_runs_root, load_ldsc_tool_cfg
    from runners._toml_util import resolve_sif
    from runners.run_gwas_ldsc import _load_global
    from utils.gwas_ldsc import make_custom_annot_chr, merge_annot_chr, run_ldsc_l2_chr

    config = _load_global(args.global_config)
    runs_root = default_runs_root(config)
    tool_config = load_ldsc_tool_cfg(config)
    reference = tool_config["ref"]
    biotools = resolve_sif(config, "biotools")

    args.annot_dir.mkdir(parents=True, exist_ok=True)
    custom = make_custom_annot_chr(
        bed_path=args.bed,
        chrom=args.chrom,
        annot_dir=args.annot_dir,
        ref=reference,
        biotools_sif=biotools,
        threads=args.threads,
    )
    merge_annot_chr(
        stem=args.stem,
        chrom=args.chrom,
        custom_gz=custom,
        annot_dir=args.annot_dir,
        ref=reference,
        biotools_sif=biotools,
        threads=args.threads,
    )
    res = run_ldsc_l2_chr(
        stem=args.stem,
        chrom=args.chrom,
        annot_dir=args.annot_dir,
        ref=reference,
        biotools_sif=biotools,
        threads=args.threads,
        runs_root=runs_root,
    )
    print(res, flush=True)


if __name__ == "__main__":
    main()
