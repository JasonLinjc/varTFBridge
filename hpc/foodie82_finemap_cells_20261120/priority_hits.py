"""Compact examples within each trait and biologically relevant cell context."""
import csv
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

from collect_atlas import MODELS, roles
from screen import rows, write


def summarize(d):
    edges=defaultdict(set)
    with gzip.open(d / "three_cell_network_edges.tsv.gz","rt") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            if r["expressed_TF_and_target"]=="True":
                edges[r["cell_context"],r["variant_key"]].add((r["human_tf_symbols"],r["target_gene_symbol"]))
    groups=defaultdict(list)
    for r in rows(d/"finemap_footprint_hits.tsv.gz"):
        t=r["trait"]
        for cell in set(roles(t)).intersection(r["footprint_cells"].split(";")):
            pairs=edges.get((cell,r["variant_key"]),set())
            groups[t,cell].append(dict(trait=t,cell=cell,cell_role=roles(t)[cell],rsid=r["rsid"],
                variant_key=r["variant_key"],source_panels=r["panels"],fit=r["fit"],locus_id=r["locus_id"],
                finemap_pip=r["finemap_pip"],finemap_map_cs=r["finemap_map_cs"],
                effect_allele=r["effect_allele"],beta=r["beta"],se=r["se"],ld_mac=r["ld_mac"],
                af_difference=r["af_difference"],prior_qc=r.get("prior_qc",""),
                frozen_candidate_qc=r.get("frozen_candidate_qc",""),
                cell_TF_gene_pairs=";".join(f"{tf}>{g}" for tf,g in sorted(pairs)),
                network_assessed=cell in MODELS))
    ranked=[]; allrows=[]
    for k,v in sorted(groups.items()):
        v.sort(key=lambda r:(-float(r["finemap_pip"]),r["variant_key"],r["source_panels"],r["locus_id"]))
        allrows.extend(v)
        chosen=set()
        for r in v:
            if r["variant_key"] not in chosen:
                ranked.append(r)
                chosen.add(r["variant_key"])
                if len(chosen)==3:
                    break
    write(d/"priority_cell_hits.tsv.gz",allrows)
    write(d/"examples_top3_per_priority_pair.tsv",ranked)
    print(len(ranked),len(allrows))


if __name__=="__main__":
    summarize(Path(sys.argv[1]))
