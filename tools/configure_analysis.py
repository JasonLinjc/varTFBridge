#!/usr/bin/env python3
"""Render selected public analysis templates into a new private run directory."""

import argparse
import json
import re
import stat
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MARKER = re.compile(r"/__vartfbridge__/([a-z_]+)|cluster[.]invalid")
SOURCES = ("scripts", "hpc", "reports", "skills", "requirements*.txt")
SUFFIXES = {".py", ".R", ".sh", ".slurm", ".sbatch", ".js", ".mjs", ".c", ".json", ".tsv"}


def inventory():
    names = subprocess.check_output(
        ["git", "ls-files", "-z", "--", *SOURCES], cwd=ROOT
    ).decode().split("\0")
    for name in filter(None, names):
        path = ROOT / name
        if path.is_symlink() or not path.is_file():
            raise ValueError(f"Missing or symlinked source: {name}")
        if path.suffix in SUFFIXES or name.startswith("requirements"):
            yield Path(name)


def key(match):
    return match.group(1) or "host"


def validate(settings, required):
    if not isinstance(settings, dict):
        raise ValueError("Expected a JSON object of site paths")
    missing = required.difference(settings)
    if missing:
        raise ValueError("Missing settings: " + ", ".join(sorted(missing)))
    for name in required:
        value = settings[name]
        if name == "host":
            valid = isinstance(value, str) and re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", value)
        else:
            valid = (
                isinstance(value, str)
                and re.fullmatch(r"(?:/[a-zA-Z0-9_.+-]+)+", value)
                and not {".", ".."}.intersection(value.split("/"))
            )
        if not valid or MARKER.search(value):
            raise ValueError(f"Invalid or unresolved setting: {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--select", action="append", type=Path, help="File or directory relative to the checkout. Repeat for dependencies.")
    parser.add_argument("--config", type=Path, help="Private JSON settings outside the checkout")
    parser.add_argument("--out", type=Path, help="New directory outside the checkout")
    args = parser.parse_args()
    paths = set(inventory())
    selected = set()
    for requested in args.select or [Path(".")]:
        subset = {p for p in paths if requested == p or requested in p.parents}
        if not subset:
            parser.error(f"No tracked sources for {requested}")
        selected.update(subset)
    files = {p: (ROOT / p).read_text(encoding="utf-8") for p in sorted(selected)}
    required = {key(m) for text in files.values() for m in MARKER.finditer(text)}
    if not args.out and not args.config:
        print(json.dumps({k: "" for k in sorted(required)}, indent=2))
        return
    if not args.out or not args.config:
        parser.error("Supply --config and --out together")
    out = args.out.resolve()
    config = args.config.resolve()
    for path in (out, config):
        if path == ROOT or ROOT in path.parents:
            parser.error("Keep private settings and output outside this checkout")
    try:
        settings = json.loads(config.read_text(encoding="utf-8"))
        validate(settings, required)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    if out.exists():
        parser.error("Output already exists")
    out.mkdir(mode=0o700, parents=True, exist_ok=False)
    for rel, text in files.items():
        target = out / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(MARKER.sub(lambda m: settings[key(m)], text), encoding="utf-8")
        target.chmod(stat.S_IMODE((ROOT / rel).stat().st_mode) & 0o755)
    print(f"Rendered {len(files)} files. No jobs launched.")


if __name__ == "__main__":
    main()
