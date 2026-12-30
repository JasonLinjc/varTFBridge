import csv
from pathlib import Path

BASE = Path("/__vartfbridge__/shared")
FA = BASE / "databases/golden_path_hg38/hg38.fa"
QTL_ROOT = Path("/__vartfbridge__/references/public_data/xQTL/eQTL/GTEx_v10")


def chr_sequence(chrom, start, end):
    with Path(str(FA)+".fai").open() as f:
        _, length, offset, bases, width = next(line.split()[:5] for line in f if line.startswith(chrom+"\t"))
    length, offset, bases, width = map(int, (length, offset, bases, width))
    assert 0 <= start < end <= length
    first = offset + (start//bases)*width + start%bases
    last = offset + ((end-1)//bases)*width + (end-1)%bases
    with FA.open("rb") as f:
        f.seek(first)
        seq = b"".join(f.read(last-first+1).split()).decode().upper()
    assert len(seq) == end-start
    return seq


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows, fields=None):
    with path.open("x") as f:
        writer = csv.DictWriter(f, fields or list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
