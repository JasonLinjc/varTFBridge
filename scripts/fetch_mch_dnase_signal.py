#!/usr/bin/env python3
"""Download matching ENCODE signal replicates with size, MD5 and bigWig checks."""
import argparse
import hashlib
import json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests
import pyBigWig


def main(root):
    experiment=json.loads((root/'ENCSR000EOT.json').read_text())
    assert experiment['biosample_ontology']['term_name']=='K562'
    assert experiment['assay_term_name']=='DNase-seq'
    files={f['accession']:f for f in experiment['files']}
    def download(pair):
        acc,peak=pair
        meta=files[acc]
        assert meta['assembly']=='GRCh38' and meta['status']=='released'
        assert meta['output_type']=='read-depth normalized signal'
        assert set(meta['derived_from']) & set(files[peak]['derived_from'])
        dest=root/(acc+'.bigWig')
        url='https://www.encodeproject.org'+meta['href']
        if not dest.exists():
            partial=dest.with_suffix('.partial')
            with requests.get(url,stream=True,timeout=(30,90)) as response:
                response.raise_for_status()
                with partial.open('wb') as handle:
                    for chunk in response.iter_content(2**20):
                        if chunk:handle.write(chunk)
            assert partial.stat().st_size==meta['file_size'],acc
            md5=hashlib.md5()
            with partial.open('rb') as handle:
                for chunk in iter(lambda:handle.read(2**20),b''):md5.update(chunk)
            assert md5.hexdigest()==meta['md5sum'],acc
            partial.rename(dest)
        md5=hashlib.md5();sha=hashlib.sha256()
        with dest.open('rb') as handle:
            for chunk in iter(lambda:handle.read(2**20),b''):
                md5.update(chunk);sha.update(chunk)
        assert dest.stat().st_size==meta['file_size'] and md5.hexdigest()==meta['md5sum']
        bw=pyBigWig.open(str(dest));assert bw.isBigWig() and bw.chroms('chr1')==248956422
        header=bw.header();bw.close()
        print('VERIFIED',acc,dest.stat().st_size,flush=True)
        return dict(accession=acc,path=str(dest),md5=md5.hexdigest(),sha256=sha.hexdigest(),
            assembly='GRCh38',biosample='K562',replicate=meta['biological_replicates'],
            output_type=meta['output_type'],matched_peak=peak,derived_from=meta['derived_from'],
            url=url,canonical_url='https://www.encodeproject.org/files/'+acc+'/',header=header)
    with ThreadPoolExecutor(max_workers=2) as executor:
        result=list(executor.map(download,[('ENCFF413AHU','ENCFF821KDJ'),('ENCFF936BDN','ENCFF433TIR')]))
    receipt=dict(files=result,experiment_audit=experiment.get('audit'),
        selection='Same alignment parents as frozen DNase peak replicates; not a claim these are newest processing.')
    with (root/'signal_receipt.json').open('x') as handle:json.dump(receipt,handle,indent=2)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--resources',type=Path,required=True)
    main(p.parse_args().resources)
