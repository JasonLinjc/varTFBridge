#!/usr/bin/env python3
"""Resumable, bounded-concurrency retrieval; whole-file ENCODE MD5 is mandatory."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.parse import urlsplit

import pyBigWig
import requests


def digest(path, algorithm):
    value = hashlib.new(algorithm)
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(2**20), b''):
            value.update(chunk)
    return value.hexdigest()


def main(root):
    experiment = json.loads((root/'ENCSR000EOT.json').read_text())
    assert experiment['biosample_ontology']['term_name'] == 'K562'
    assert experiment['assay_term_name'] == 'DNase-seq'
    metadata = {f['accession']: f for f in experiment['files']}
    records = []

    def file_download(pair):
        accession, peak, rep = pair
        meta = metadata[accession]
        assert meta['assembly'] == 'GRCh38' and meta['status'] == 'released'
        assert meta['output_type'] == 'read-depth normalized signal'
        assert set(meta['derived_from']) & set(metadata[peak]['derived_from'])
        assert meta['biological_replicates'] == [rep]
        official = 'https://www.encodeproject.org'+meta['href']
        with requests.get(official, headers={'Range': 'bytes=0-1023'}, stream=True,
                          timeout=(15, 30)) as response:
            response.raise_for_status()
            # Resolve official redirect, retaining any temporary query only in memory.
            url = response.url
            assert urlsplit(url).hostname == 'encode-public.s3.amazonaws.com'
        chunks = root / (accession+'.chunks')
        chunks.mkdir(exist_ok=True)
        size, block = meta['file_size'], 2**20

        def fetch(start):
            end = min(start+block, size)-1
            final = chunks / f'{start:012d}.bin'
            if final.exists() and final.stat().st_size == end-start+1:
                return final
            temp = final.with_suffix('.partial')
            for attempt in range(3):
                result = subprocess.run(['curl', '--fail', '--silent', '--show-error',
                    '--location', '--connect-timeout', '15', '--max-time', '180',
                    '--range', f'{start}-{end}', '--output', str(temp), url],
                    capture_output=True, text=True)
                if result.returncode == 0 and temp.stat().st_size == end-start+1:
                    temp.replace(final)
                    return final
            raise RuntimeError(f'{accession} range {start}-{end} failed after 3 attempts')

        starts = list(range(0, size, block))
        with ThreadPoolExecutor(max_workers=8) as executor:
            futures = [executor.submit(fetch, start) for start in starts]
            for n, future in enumerate(as_completed(futures), 1):
                future.result()
                if n % 16 == 0 or n == len(starts):
                    print('CHUNKS', accession, n, '/', len(starts), flush=True)
        partial = root / (accession+'.assembled.partial')
        with partial.open('wb') as handle:
            for start in starts:
                with (chunks/f'{start:012d}.bin').open('rb') as source:
                    handle.write(source.read())
        assert partial.stat().st_size == size
        assert digest(partial, 'md5') == meta['md5sum'], accession
        dest = root / (accession+'.bigWig')
        if dest.exists():
            assert dest.stat().st_size == size and digest(dest, 'md5') == meta['md5sum']
        else:
            partial.rename(dest)
        bw = pyBigWig.open(str(dest))
        assert bw.isBigWig() and bw.chroms('chr1') == 248956422
        header = bw.header()
        bw.close()
        return dict(accession=accession, path=str(dest), md5=meta['md5sum'],
            sha256=digest(dest, 'sha256'), assembly='GRCh38', biosample='K562',
            replicate=[rep], output_type=meta['output_type'], matched_peak=peak,
            derived_from=meta['derived_from'], url=official, header=header,
            canonical_url=f'https://www.encodeproject.org/files/{accession}/')

    with ThreadPoolExecutor(max_workers=2) as executor:
        records = list(executor.map(file_download, [('ENCFF413AHU', 'ENCFF821KDJ', 1),
                                                   ('ENCFF936BDN', 'ENCFF433TIR', 2)]))
    with (root/'signal_receipt.json').open('x') as handle:
        json.dump(dict(files=records, experiment_audit=experiment.get('audit'),
            selection='Same alignment parents as frozen DNase peaks; not newest processing.',
            transfer='1 MiB resumable ranges, 8 connections per file, official whole-file MD5 verified.'), handle, indent=2)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--resources', type=Path, required=True)
    main(parser.parse_args().resources)
