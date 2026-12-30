#!/usr/bin/env python3
"""Freeze accession-aware TF identities without consulting GWAS (v0.1.1).

Exact human HGNC symbols/unique historical aliases, checked against JASPAR
human UniProt accessions when available. Mouse/rat exact source symbols require
a unique HCOP human ortholog supported by >=2 sources. No case conversion.
Complexes remain complexes; unresolved or conflicting identities remain explicit.
"""

import argparse
import base64
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sqlite3
import urllib.parse
import urllib.request

from build_foodie_regulon_scaffold import load_expression, sha256, table


CELLS = ("K562", "GM12878", "HepG2")
OBJECTS = {
    "hgnc_complete_set.txt": "hgnc/tsv/tsv/hgnc_complete_set.txt",
    "human_mouse.tsv.gz": "hcop/human_mouse_hcop_fifteen_column.txt.gz",
    "human_rat.tsv.gz": "hcop/human_rat_hcop_fifteen_column.txt.gz",
}


def download(out):
    out.mkdir(parents=True, exist_ok=False)
    receipt = {}
    for name, obj in OBJECTS.items():
        metadata_url = (
            "https://storage.googleapis.com/storage/v1/b/public-download-files/o/"
            + urllib.parse.quote(obj, safe="")
        )
        with urllib.request.urlopen(metadata_url, timeout=30) as stream:
            meta = json.load(stream)
        url = meta["mediaLink"]
        with urllib.request.urlopen(url, timeout=60) as stream:
            data = stream.read()
        assert len(data) == int(meta["size"])
        assert base64.b64encode(hashlib.md5(data).digest()).decode() == meta["md5Hash"]
        (out / name).write_bytes(data)
        receipt[name] = {
            "metadata": meta, "sha256": hashlib.sha256(data).hexdigest(),
            "bytes": len(data), "path": str(out / name),
        }
    (out / "download_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({k: v["sha256"] for k, v in receipt.items()}), flush=True)


def hgnc_index(rows):
    genes, symbols, aliases, proteins = {}, {}, defaultdict(set), defaultdict(set)
    for row in rows:
        if row["status"] != "Approved":
            continue
        hid = row["hgnc_id"]
        genes[hid] = row
        if row["symbol"] in symbols:
            raise ValueError("Nonunique approved symbol")
        symbols[row["symbol"]] = hid
        for field in ("alias_symbol", "prev_symbol"):
            for name in filter(None, row[field].split("|")):
                aliases[name].add(hid)
        for acc in filter(None, row["uniprot_ids"].split("|")):
            proteins[acc].add(hid)
    return genes, symbols, aliases, proteins


def human_symbol(name, symbols, aliases):
    if name in symbols:
        return symbols[name], "approved_symbol"
    hits = aliases.get(name, set())
    if len(hits) == 1:
        return next(iter(hits)), "unique_historical_alias"
    return "", "ambiguous_alias" if hits else "unmapped_symbol"


def ortholog_index(rows, species):
    result = defaultdict(lambda: defaultdict(set))
    for row in rows:
        name, hid = row[species + "_symbol"], row["hgnc_id"]
        if name not in ("", "-") and hid.startswith("HGNC:"):
            result[name][hid].update(row["support"].split(","))
    return result


def ortholog(name, index):
    candidates = index.get(name, {})
    if len(candidates) != 1:
        return "", "ambiguous_orthology" if candidates else "unmapped_orthology"
    hid, sources = next(iter(candidates.items()))
    if len(sources) < 2:
        return "", "single_source_orthology"
    return hid, "HCOP_unique_multisource:" + ",".join(sorted(sources))


def resolve_motif(label, taxa, uniprot, indices, orthology):
    genes, symbols, aliases, proteins = indices
    components, reasons = [], []
    for name in label.split("::"):
        if "9606" in taxa:
            hid, reason = human_symbol(name, symbols, aliases)
        elif len(taxa) == 1 and taxa[0] in orthology:
            hid, reason = ortholog(name, orthology[taxa[0]])
        else:
            hid, reason = "", "unsupported_or_unknown_species"
        if hid and (hid not in genes or not genes[hid]["ensembl_gene_id"]):
            hid, reason = "", "missing_current_human_gene_id"
        components.append(hid)
        reasons.append(reason)
    valid = all(components)
    # Human protein annotations are an independent disambiguation check.
    protein_hits = set().union(*(proteins.get(p, set()) for p in uniprot))
    if "9606" in taxa and protein_hits and valid and not protein_hits <= set(components):
        valid = False
        reasons.append("human_protein_symbol_conflict")
    elif "9606" in taxa and protein_hits and valid and protein_hits != set(components):
        reasons.append("partial_human_protein_crosscheck")
    ids = sorted(set(components)) if valid else []
    return {
        "human_program_id": "::".join(ids),
        "human_tf_symbols": "::".join(genes[i]["symbol"] for i in ids),
        "human_ensembl_ids": ";".join(genes[i]["ensembl_gene_id"] for i in ids),
        "identity_status": "resolved" if valid else "unresolved",
        "identity_basis": ";".join(reasons),
        "protein_crosscheck_hgnc_ids": ";".join(sorted(protein_hits)),
    }


def write_table(path, rows, fields=None):
    rows = list(rows)
    fields = fields or list(rows[0])
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def harmonize(args):
    out = args.out
    out.mkdir(parents=True, exist_ok=False)
    indices = hgnc_index(table(args.references / "hgnc_complete_set.txt", []))
    orthology = {
        tax: ortholog_index(table(args.references / name, []), species)
        for tax, name, species in (
            ("10090", "human_mouse.tsv.gz", "mouse"),
            ("10116", "human_rat.tsv.gz", "rat"),
        )
    }
    selected = {}
    for line in args.meme.open():
        if line.startswith("MOTIF "):
            _, acc, label = line.split()
            selected[acc] = label
    conn = sqlite3.connect("file:" + str(args.jaspar_db) + "?mode=ro", uri=True)
    matrices = {
        acc: (ident, name)
        for acc, ident, name in conn.execute(
            "SELECT BASE_ID||'.'||VERSION,ID,NAME FROM MATRIX WHERE COLLECTION='CORE'"
        )
    }
    mapping = {}
    for acc, label in sorted(selected.items()):
        ident, db_label = matrices[acc]
        assert label == db_label, (acc, label, db_label)
        taxa = sorted({str(t[0]) for t in conn.execute(
            "SELECT TAX_ID FROM MATRIX_SPECIES WHERE ID=?", (ident,)
        )})
        proteins = sorted({p[0] for p in conn.execute(
            "SELECT ACC FROM MATRIX_PROTEIN WHERE ID=?", (ident,)
        ) if p[0]})
        annotations = defaultdict(list)
        for tag, val in conn.execute(
            "SELECT TAG,VAL FROM MATRIX_ANNOTATION WHERE ID=?", (ident,)
        ):
            annotations[tag].append(val)
        mapping[acc] = {
            "motif_id": acc, "tf_motif_label": label,
            "tax_ids": ";".join(taxa), "uniprot_ids": ";".join(proteins),
            "motif_family": ";".join(annotations["family"]),
            **resolve_motif(label, taxa, proteins, indices, orthology),
        }
    conn.close()
    write_table(out / "motif_identity.tsv", mapping.values())
    summary = {"version": "0.1.1", "motifs": dict(Counter(
        r["identity_status"] for r in mapping.values())), "cells": {}}
    for cell in CELLS:
        assignments = (
            args.source / "results/HepG2_motifs/HepG2.new_FOODIE_footprint_TF_motif_assignments.tsv.gz"
            if cell == "HepG2" else
            args.source / f"input/{cell}.new_FOODIE_footprint_TF_motif_assignments.tsv.gz"
        )
        fpmaps = {}
        for fp in table(assignments, ["candidate_motif_ids", "candidate_TFs"]):
            by_label = defaultdict(list)
            for acc in filter(None, fp["candidate_motif_ids"].split(";")):
                by_label[mapping[acc]["tf_motif_label"]].append(mapping[acc])
            assert set(by_label) == set(filter(None, fp["candidate_TFs"].split(";")))
            fpmaps[fp["footprint_id"]] = by_label
        expression = {}
        for replicate in ("rep1", "rep2", "mean"):
            expression[replicate] = load_expression(
                args.source / f"resources_v2/prepared/{cell}.{replicate}.transcripts.tsv"
            )[0]
        counts = Counter()
        fp_programs, programs = defaultdict(set), defaultdict(set)
        fields = None
        with gzip.open(out / f"{cell}.harmonized_edges.tsv.gz", "wt") as handle:
            writer = None
            for row in table(
                args.source / f"results/dnase_only/{cell}/candidate_edges.tsv.gz", []
            ):
                maps = fpmaps[row["footprint_id"]][row["tf_motif_label"]]
                ids = {m["human_program_id"] for m in maps}
                resolved = len(ids) == 1 and "" not in ids
                representative = maps[0]
                extension = {
                    "supporting_motif_ids": ";".join(sorted(m["motif_id"] for m in maps)),
                    "human_program_id": representative["human_program_id"] if resolved else "",
                    "human_tf_symbols": representative["human_tf_symbols"] if resolved else "",
                    "human_ensembl_ids": representative["human_ensembl_ids"] if resolved else "",
                    "identity_status": "resolved" if resolved else "unresolved_or_conflicting_accessions",
                    "identity_basis": "|".join(sorted({m["identity_basis"] for m in maps})),
                }
                for replicate, totals in expression.items():
                    genes = extension["human_ensembl_ids"].split(";") if resolved else []
                    extension["human_tf_tpm_" + replicate] = (
                        min(totals[g] for g in genes) if genes and all(g in totals for g in genes) else ""
                    )
                counts[extension["identity_status"] + "_edges"] += 1
                if resolved:
                    pid = extension["human_program_id"]
                    fp_programs[row["footprint_id"]].add(pid)
                    programs[pid].add(row["footprint_id"])
                row.update(extension)
                if writer is None:
                    fields = list(row)
                    writer = csv.DictWriter(handle, fields, delimiter="\t")
                    writer.writeheader()
                writer.writerow(row)
        summary["cells"][cell] = {
            **counts, "resolved_human_programs": len(programs),
            "footprints_with_resolved_program": len(fp_programs),
            "footprints_multiple_resolved_programs": sum(len(v) > 1 for v in fp_programs.values()),
        }
        print(cell, summary["cells"][cell], flush=True)
    sources = [args.meme, args.jaspar_db] + [
        args.references / name for name in OBJECTS
    ]
    summary["input_sha256"] = {str(p): sha256(p) for p in sources}
    summary["policy"] = __doc__
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    d = sub.add_parser("download")
    d.add_argument("--out", type=Path, required=True)
    h = sub.add_parser("harmonize")
    for name in ("source", "references", "meme", "jaspar-db", "out"):
        h.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    download(args.out) if args.action == "download" else harmonize(args)
