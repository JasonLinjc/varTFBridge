#!/usr/bin/env python3
"""Run one combined single-prefix S-LDSC regression via the shared biotools SIF."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pipeline-root", type=Path, required=True)
    parser.add_argument("--global-config", type=Path, required=True)
    parser.add_argument("--trait", required=True)
    parser.add_argument("--sumstats", type=Path, required=True)
    parser.add_argument("--stem", required=True)
    parser.add_argument("--annot-dir", type=Path, required=True)
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()

    sys.path.insert(0, str(args.pipeline_root))
    from pipelines.gwas_ldsc.paths import default_runs_root, load_ldsc_tool_cfg
    from runners._toml_util import resolve_sif
    from runners.run_gwas_ldsc import _load_global
    from utils.gwas_ldsc import run_ldsc_h2

    config = _load_global(args.global_config)
    runs_root = default_runs_root(config)
    tool_config = load_ldsc_tool_cfg(config)
    result = run_ldsc_h2(
        trait_id=args.trait,
        munged_gz=args.sumstats,
        stem=args.stem,
        annot_dir=args.annot_dir,
        ref=tool_config["ref"],
        results_dir=args.results_dir,
        biotools_sif=resolve_sif(config, "biotools"),
        threads=args.threads,
        runs_root=runs_root,
        invert_anyway=bool(tool_config.get("invert_anyway")),
    )
    print(result, flush=True)


if __name__ == "__main__":
    main()
