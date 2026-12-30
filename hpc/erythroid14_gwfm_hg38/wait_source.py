#!/usr/bin/env python3
"""Bounded input-staging gate; never process partial rsync files."""
import argparse
import time
from pathlib import Path

from prepare import sha256


def wait_source(path, expected_bytes, expected_sha, timeout=7200):
    deadline = time.monotonic() + timeout
    while True:
        if path.is_file() and path.stat().st_size == expected_bytes:
            if sha256(path) != expected_sha:
                raise ValueError(f'Full-size source checksum mismatch: {path}')
            print(f'Source ready and SHA256 verified: {path.name}', flush=True)
            return
        if time.monotonic() >= deadline:
            raise TimeoutError(f'Source staging did not finish within {timeout}s: {path}')
        print(f'Waiting for complete source upload: {path.name}', flush=True)
        time.sleep(min(55, max(0, deadline - time.monotonic())))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--bytes', type=int, required=True)
    parser.add_argument('--sha256', required=True)
    args = parser.parse_args()
    wait_source(args.source, args.bytes, args.sha256)
