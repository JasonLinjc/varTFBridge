#!/usr/bin/env python3
"""Fetch the two complete public GTEx files onto HPC, with resumable downloads."""
import argparse
import fcntl
import hashlib
import json
import subprocess
from pathlib import Path

FILES = {
    'Whole_Blood': 3190551490,
    'Spleen': 3851686913,
}
BASE = 'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/imported/GTEx_V8/ge/'


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(8*1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def main(root):
    (root/'downloads').mkdir(parents=True, exist_ok=True)
    lock = (root/'downloads/download.lock').open('w')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    for tissue, expected in FILES.items():
        target = root/'downloads'/f'{tissue}.tsv.gz'
        for suffix, size in [('', expected), ('.tbi', None)]:
            path = Path(str(target)+suffix)
            marker = Path(str(path)+'.complete.json')
            if marker.exists():
                saved = json.loads(marker.read_text())
                if path.stat().st_size != saved['bytes']:
                    raise ValueError(f'Completed file size changed: {path}')
                continue
            partial = Path(str(path)+'.partial')
            url = BASE+path.name
            print('Downloading', url, flush=True)
            subprocess.run(['curl', '-fL', '--retry', '8', '--retry-all-errors',
                '--connect-timeout', '30', '--speed-limit', '1024', '--speed-time', '180',
                '--continue-at', '-', '--output', str(partial), url], check=True)
            if size is not None and partial.stat().st_size != size:
                raise ValueError(f'Expected {size} bytes: {partial}')
            checksum = digest(partial)
            partial.replace(path)
            marker.write_text(json.dumps(dict(url=url, bytes=path.stat().st_size,
                sha256=checksum, expected_bytes=size), indent=2)+'\n')
            print('Completed', tissue, suffix, path.stat().st_size, checksum, flush=True)
    (root/'downloads/success').write_text('Both tissues and indexes downloaded.\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    main(parser.parse_args().root)
