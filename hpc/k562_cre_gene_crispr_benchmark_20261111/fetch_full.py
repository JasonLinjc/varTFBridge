"""Fetch the frozen ENCODE release by checked, resumable byte ranges."""
import hashlib
import json
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

root = Path(sys.argv[1])
metadata = json.loads((root / "ENCFF970QAX.json").read_text())
size = metadata["file_size"]
url = metadata["cloud_metadata"]["url"]
block = 4 * 1024 * 1024
dest = root / "ENCFF970QAX.bed.gz"
parts = root / "ENCFF970QAX.parts"
parts.mkdir(exist_ok=True)
assert url.startswith("https://encode-public.s3.amazonaws.com/")
assert metadata["dataset"] == "/annotations/ENCSR627ANP/"
assert "DNaseOnly_full_predictions" in metadata["aliases"][0]


def fetch(start):
    end = min(start + block, size) - 1
    path = parts / f"{start:012d}.bin"
    if path.exists() and path.stat().st_size == end - start + 1:
        return path
    temporary = path.with_suffix(".part")
    headers = path.with_suffix(".headers")
    incoming = path.with_suffix(".incoming")
    incoming_headers = path.with_suffix(".incoming.headers")
    original_header = f"content-range: bytes {start}-{end}/{size}"
    if temporary.exists() and (
        not headers.exists() or original_header not in headers.read_text().lower()
        or temporary.stat().st_size > end - start + 1
    ):
        temporary.replace(path.with_suffix(".unverified"))
    headers.write_text(original_header + "\n")
    for attempt in range(5):
        offset = start + (temporary.stat().st_size if temporary.exists() else 0)
        if offset == end + 1:
            temporary.replace(path)
            return path
        result = subprocess.run(
            ["curl", "-fLsS", "--connect-timeout", "15", "--max-time", "90",
             "--range", f"{offset}-{end}", "-D", str(incoming_headers), "-o", str(incoming), url],
            capture_output=True, text=True,
        )
        if result.returncode not in (0, 18, 28, 56) or not incoming.exists() or not incoming_headers.exists():
            continue
        if f"content-range: bytes {offset}-{end}/{size}" not in incoming_headers.read_text().lower():
            continue
        if incoming.stat().st_size <= end - offset + 1:
            with temporary.open("ab") as destination, incoming.open("rb") as source:
                shutil.copyfileobj(source, destination)
            incoming.unlink()
    if temporary.exists() and temporary.stat().st_size == end - start + 1:
        temporary.replace(path)
        return path
    raise RuntimeError(f"ENCFF970QAX range {start}-{end} unavailable")


if not dest.exists():
    digest = hashlib.md5()
    temporary = root / "ENCFF970QAX.assembled.part"
    with ThreadPoolExecutor(max_workers=12) as pool, temporary.open("wb") as handle:
        for i, part in enumerate(pool.map(fetch, range(0, size, block)), 1):
            data = part.read_bytes()
            digest.update(data)
            handle.write(data)
            if i % 10 == 0:
                print("verified ranges:", i, flush=True)
    assert digest.hexdigest() == metadata["md5sum"] and temporary.stat().st_size == size
    temporary.replace(dest)
print("Complete:", dest, flush=True)
