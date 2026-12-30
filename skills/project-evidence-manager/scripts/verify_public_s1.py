#!/usr/bin/env python3
"""Check the December 2026 public S1 against its private source without edits."""

import argparse
import json
import re
import subprocess
from pathlib import Path

from verify_overlay import read_table


KEYS = ("variant_key", "trait", "locus_id")
ABSOLUTE_PATH = re.compile(r"(?:^|[\s=:,;|])/[\w.-]+/")


def resolve_prefix(prefix):
    if prefix is None:
        try:
            prefix = subprocess.check_output(
                ["git", "config", "--local", "--get", "vartfbridge.hpcRoot"],
                cwd=Path(__file__).resolve().parent,
                stderr=subprocess.DEVNULL,
                text=True,
            ).rstrip("\n")
        except (OSError, subprocess.CalledProcessError) as exc:
            raise ValueError(
                "Set --source-prefix or repository-local vartfbridge.hpcRoot"
            ) from exc
    root = prefix.rstrip("/")
    if not root.startswith("/") or any(
        part in {"", ".", ".."} for part in root[1:].split("/")
    ):
        raise ValueError("Expected an absolute, non-root project directory")
    return root + "/"


def verify_public_s1(source, public, source_prefix=None):
    prefix = resolve_prefix(source_prefix)
    columns, original = read_table(source, KEYS)
    header, published = read_table(public, KEYS)
    if columns != header or "audit_source" not in columns:
        raise ValueError("Expected identical ordered headers including audit_source")
    if original.keys() != published.keys():
        raise ValueError("Public S1 key set differs from the frozen source")
    for key, row in original.items():
        path = row["audit_source"]
        if not path.startswith(prefix):
            raise ValueError(f"Unexpected audit_source prefix for {key}")
        relative = path[len(prefix) :]
        if any(part in {"", ".", ".."} for part in relative.split("/")):
            raise ValueError(f"Invalid archive path for {key}")
        expected = dict(row, audit_source="hpc_archive:" + relative)
        for column, value in published[key].items():
            if (
                value != expected[column]
                or prefix in value
                or ABSOLUTE_PATH.search(value)
            ):
                raise ValueError(f"Invalid public value for {key}, column {column}")
    return {
        "status": "pass",
        "rows": len(original),
        "unchanged_columns": len(columns) - 1,
        "mapped_column": "audit_source",
        "scope": "Public S1 field comparison only",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--public", type=Path, required=True)
    parser.add_argument("--source-prefix", help="Verified private HPC project root")
    args = parser.parse_args()
    try:
        result = verify_public_s1(args.source, args.public, args.source_prefix)
    except (ValueError, OSError) as error:
        parser.exit(1, json.dumps({"status": "fail", "error": str(error)}) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
