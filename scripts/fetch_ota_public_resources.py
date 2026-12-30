#!/usr/bin/env python3
"""Inventory/extract selected public Ota v3 ZIP members over verified HTTP ranges.

Never execute downloaded code. Large external inputs stay on the HPC.
"""

import argparse
import binascii
import hashlib
import io
import json
import time
import urllib.request
import zipfile
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path, PurePosixPath
from threading import Lock


RECORD_URL = "https://zenodo.org/api/records/17174974"


def fetch(url, start=None, end=None):
    headers = {"User-Agent": "FOODIE-external-evidence-audit/1.0"}
    if start is not None:
        headers["Range"] = f"bytes={start}-{end}"
    for attempt in range(5):
        try:
            with urllib.request.urlopen(
                urllib.request.Request(url, headers=headers), timeout=45
            ) as response:
                if start is not None:
                    expected = f"bytes {start}-{end}/"
                    if response.status != 206 or not response.headers.get(
                        "Content-Range", ""
                    ).startswith(expected):
                        raise ValueError("Server did not honor exact byte range")
                    data = response.read(end - start + 2)
                    if len(data) != end - start + 1:
                        raise ValueError("Incomplete HTTP byte range")
                    return data
                return response.read()
        except Exception:
            if attempt == 4:
                raise
            time.sleep(2 ** attempt)


class HTTPRangeFile(io.RawIOBase):
    def __init__(self, url, size, block_size=1024 * 1024, workers=1):
        self.url = url
        self.size = size
        self.block_size = block_size
        self.position = 0
        self.blocks = OrderedDict()
        self.downloaded_bytes = 0
        self.workers = workers
        self.executor = ThreadPoolExecutor(max_workers=workers) if workers > 1 else None
        self.futures = {}
        self.prefetch_bounds = None
        self.lock = Lock()

    def download_block(self, index):
        start = index * self.block_size
        stop = min(self.size, start + self.block_size) - 1
        data = fetch(self.url, start, stop)
        with self.lock:
            self.downloaded_bytes += len(data)
        return data

    def prefetch(self, start, end):
        self.prefetch_bounds = (start // self.block_size, min(self.size - 1, end) // self.block_size)

    def schedule(self, index):
        if self.executor is None or self.prefetch_bounds is None:
            return
        lower, upper = self.prefetch_bounds
        if not lower <= index <= upper:
            return
        for block in range(index, min(upper + 1, index + self.workers)):
            if block not in self.blocks and block not in self.futures:
                self.futures[block] = self.executor.submit(self.download_block, block)

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        self.position = offset + (0 if whence == 0 else self.position if whence == 1 else self.size)
        if self.position < 0:
            raise ValueError("Negative seek")
        return self.position

    def read(self, size=-1):
        end = self.size if size < 0 else min(self.size, self.position + size)
        chunks = []
        while self.position < end:
            index = self.position // self.block_size
            self.schedule(index)
            if index not in self.blocks:
                data = self.futures.pop(index).result() if index in self.futures else self.download_block(index)
                self.blocks[index] = data
                if len(self.blocks) > 16:
                    self.blocks.popitem(last=False)
            self.blocks.move_to_end(index)
            block = self.blocks[index]
            offset = self.position % self.block_size
            length = min(len(block) - offset, end - self.position)
            chunks.append(block[offset:offset + length])
            self.position += length
        return b"".join(chunks)


def main(args):
    args.run.mkdir(parents=True, exist_ok=True)
    print("Fetching pinned Zenodo v3 metadata", flush=True)
    record = json.loads(fetch(RECORD_URL))
    if record["id"] != 17174974 or record["metadata"]["version"] != "v3":
        raise ValueError("Unexpected source version")
    (args.run / "zenodo_record.json").write_text(json.dumps(record, indent=2))
    archive = record["files"][0]
    handle = HTTPRangeFile(archive["links"]["self"], archive["size"], int(args.block_mb * 1024 ** 2), args.workers)
    print("Reading remote ZIP directory", flush=True)
    with zipfile.ZipFile(handle) as source:
        inventory = [dict(path=x.filename, size=x.file_size, compressed_size=x.compress_size,
                          crc32=f"{x.CRC:08x}") for x in source.infolist() if not x.is_dir()]
        (args.run / "archive_inventory.json").write_text(json.dumps(inventory, indent=2))
        if args.members or args.bootstrap or args.gene_level:
            if args.bootstrap:
                selected = [x["path"] for x in inventory if (
                    x["path"] in {"README.md", "data/GWAS/genes.protein_coding.v39.gtf", "data/shet_10bins.txt",
                                  "data/gencode_v41_gname_gid_ALL_sorted_onlyID"}
                    or x["path"].startswith("data/Perturbseq/cNMF_regulation/K562GW/")
                    or x["path"] == "data/Perturbseq/cNMF/K562GW/cNMF_all.gene_spectra_score.k_60.dt_0_5.txt"
                    or x["path"].startswith("code/data_preparation/Perturbseq/geneLevel_regulatory_effects/")
                    or x["path"] in {"code/data_preparation/Perturbseq/cNMF_genomeWide/6_regulatory_effectSize.R",
                                         "code/Figure4/1_burden_program_regulators_test.R"}
                )]
                (args.run / "bootstrap_members.json").write_text(json.dumps(selected, indent=2))
            elif args.gene_level:
                selected = [x["path"] for x in inventory if x["path"].startswith("data/Perturbseq/geneLevel/K562GW/")]
                (args.run / "gene_level_members.json").write_text(json.dumps(selected, indent=2))
            else:
                selected = json.loads(args.members.read_text())
            receipts = []
            for member in selected:
                print("EXTRACT " + member, flush=True)
                info = source.getinfo(member)
                path = PurePosixPath(member)
                if path.is_absolute() or ".." in path.parts or info.file_size > args.max_member_mb * 1024 ** 2:
                    raise ValueError(f"Unsafe or oversized selected member: {member}")
                target = args.run / "raw" / path
                digest, crc, length = hashlib.sha256(), 0, 0
                existed = target.exists()
                if not existed:
                    handle.prefetch(info.header_offset, info.header_offset + info.compress_size + 65536)
                    target.parent.mkdir(parents=True, exist_ok=True)
                    partial = target.with_name(target.name + f".part-{time.time_ns()}")
                with (target.open("rb") if existed else source.open(member)) as incoming:
                    outgoing = None if existed else partial.open("xb")
                    try:
                        while True:
                            chunk = incoming.read(1024 * 1024)
                            if not chunk:
                                break
                            length += len(chunk)
                            crc = binascii.crc32(chunk, crc)
                            digest.update(chunk)
                            if outgoing is not None:
                                outgoing.write(chunk)
                    finally:
                        if outgoing is not None:
                            outgoing.close()
                if length != info.file_size or crc != info.CRC:
                    raise ValueError(f"ZIP member size/CRC mismatch: {member}")
                if not existed:
                    partial.rename(target)
                receipts.append(dict(member=member, size=length, crc32=f"{info.CRC:08x}",
                                     sha256=digest.hexdigest(), path=str(target)))
                print(json.dumps(receipts[-1]), flush=True)
            stem = "bootstrap_members" if args.bootstrap else "gene_level_members" if args.gene_level else args.members.stem
            receipt_path = args.run / (stem + "_extraction.json")
            receipt_path.write_text(json.dumps(receipts, indent=2))
        print(json.dumps(dict(record_id=record["id"], version="v3", archive_size=archive["size"],
                              members=len(inventory), http_bytes=handle.downloaded_bytes)), flush=True)
        if args.list_members:
            for row in inventory:
                print(json.dumps(row), flush=True)
    if handle.executor is not None:
        handle.executor.shutdown(wait=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", required=True, type=Path)
    parser.add_argument("--members", type=Path, help="JSON list of exact archive member paths")
    parser.add_argument("--bootstrap", action="store_true")
    parser.add_argument("--gene-level", action="store_true")
    parser.add_argument("--block-mb", type=float, default=1)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--max-member-mb", type=float, default=200)
    parser.add_argument("--list-members", action="store_true")
    main(parser.parse_args())
