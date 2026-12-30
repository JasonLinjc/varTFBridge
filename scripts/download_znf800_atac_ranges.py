"""Retrieve one public Zenodo file with verified ranges and publisher MD5."""
import argparse
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests


def main(root):
    meta = json.loads((root/'raw/zenodo.txt').read_text())
    item = next(x for x in meta['files'] if x['key'] == 'ATACseq_ZNF800.tsv')
    size, block = item['size'], 1024*1024
    out = root/'raw'/item['key']
    folder = root/'raw/atac_ranges'
    folder.mkdir(exist_ok=True)
    def retrieve(start):
        end = min(start+block, size)-1
        path = folder/f'{start}_{end}.bin'
        if path.exists() and path.stat().st_size == end-start+1:
            return path
        r = requests.get(item['links']['self'],headers={'Range':f'bytes={start}-{end}'},timeout=(10,30))
        r.raise_for_status()
        assert r.status_code == 206 and r.headers['Content-Range'] == f'bytes {start}-{end}/{size}'
        assert len(r.content) == end-start+1
        path.write_bytes(r.content)
        print('verified_range',start,end,flush=True)
        return path
    with ThreadPoolExecutor(max_workers=6) as pool:
        parts = list(pool.map(retrieve,range(0,size,block)))
    temp = out.with_suffix('.verified_pending')
    h = hashlib.md5()
    with temp.open('wb') as f:
        for p in parts:
            content=p.read_bytes();f.write(content);h.update(content)
    assert temp.stat().st_size == size and 'md5:'+h.hexdigest() == item['checksum']
    temp.rename(out)
    (root/'reports/ZNF800_ATAC_download.json').write_text(json.dumps(dict(url=item['links']['self'],bytes=size,md5=h.hexdigest(),publisher_checksum=item['checksum'],status='verified'),indent=2)+'\n')
    print('COMPLETE',out,flush=True)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(__doc__)
    parser.add_argument('--root',type=Path,required=True)
    main(parser.parse_args().root)
