#!/usr/bin/env python3
"""Verify that an additive TSV overlay preserves every source row and value."""

import argparse
import csv
import gzip
import json
from pathlib import Path


def read_table(path, keys):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        if not columns or len(columns) != len(set(columns)):
            raise ValueError(f"Missing or duplicate columns: {path}")
        if not set(keys).issubset(columns):
            raise ValueError(f"Missing key columns: {path}")
        rows = {}
        for line, row in enumerate(reader, start=2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"Malformed row: {path}:{line}")
            key = tuple(row[column] for column in keys)
            if any(not value.strip() for value in key):
                raise ValueError(f"Empty key: {path}:{line}")
            if key in rows:
                raise ValueError(f"Duplicate key: {path}:{line}: {key}")
            rows[key] = row
    if not rows:
        raise ValueError(f"Empty table: {path}")
    return columns, rows


def verify(source, overlay, keys, allow_new_rows=False):
    source_columns, old = read_table(source, keys)
    new_columns, new = read_table(overlay, keys)
    missing_columns = set(source_columns) - set(new_columns)
    if missing_columns:
        raise ValueError(f"Dropped source columns: {sorted(missing_columns)}")
    missing_keys = old.keys() - new.keys()
    extra_keys = new.keys() - old.keys()
    if missing_keys or (extra_keys and not allow_new_rows):
        raise ValueError(
            f"Row-set mismatch: {len(missing_keys)} missing, {len(extra_keys)} new"
        )
    for key, row in old.items():
        for column, value in row.items():
            if new[key][column] != value:
                raise ValueError(f"Source value changed: key={key}, column={column}")
    return {
        "status": "pass",
        "source_rows": len(old),
        "overlay_rows": len(new),
        "original_columns_verified": len(source_columns),
        "added_columns": [c for c in new_columns if c not in source_columns],
        "added_rows": len(extra_keys),
        "scope": "Exact source-value preservation, not scientific validation",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--overlay", type=Path, required=True)
    parser.add_argument("--key", action="append", required=True)
    parser.add_argument("--allow-new-rows", action="store_true")
    args = parser.parse_args()
    try:
        result = verify(args.source, args.overlay, args.key, args.allow_new_rows)
    except (ValueError, OSError) as error:
        parser.exit(1, json.dumps({"status": "fail", "error": str(error)}) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
