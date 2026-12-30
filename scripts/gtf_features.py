"""Parse GTF records for reference annotation checks."""

import re


def attributes(text):
    pairs = re.findall(r'(\w+) "([^"]*)"', text)
    out = dict(pairs)
    out["tags"] = [v for k, v in pairs if k == "tag"]
    return out


def gtf_record(fields):
    attrs = attributes(fields[8])
    start, end = int(fields[3]) - 1, int(fields[4])
    return dict(
        chrom=fields[0], start0=start, end0=end, strand=fields[6],
        feature=fields[2], tss0=start if fields[6] == "+" else end - 1,
        gene_id=attrs.get("gene_id"), gene_name=attrs.get("gene_name"),
        gene_type=attrs.get("gene_type"), transcript_id=attrs.get("transcript_id"),
        transcript_name=attrs.get("transcript_name"),
        transcript_type=attrs.get("transcript_type"), tags=attrs["tags"],
    )
