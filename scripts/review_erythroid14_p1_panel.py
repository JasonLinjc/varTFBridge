#!/usr/bin/env python3
"""Export a bounded P1 review; preserve every original network and prediction."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def read(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False, low_memory=False)


def number(value):
    value = pd.to_numeric(value, errors="coerce")
    return float(value) if np.isfinite(value) else None


def clean(value):
    if isinstance(value, dict):
        return {k: clean(v) for k, v in value.items()}
    if isinstance(value, list):
        return [clean(x) for x in value]
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def main(args):
    args.out.mkdir(parents=True, exist_ok=False)
    root = args.run / "results"
    chains_path = root / "chains/all_candidate_chains.tsv.gz"
    chains = read(chains_path)
    p1 = chains.loc[chains.primary_ordinary_priority.str.startswith("P1")]
    keys = set(p1.variant_key)
    assert len(keys) == 21
    eligible = read(root / "evidence/all_projection_eligibility.tsv.gz")
    eligible = eligible.loc[eligible.variant_key.isin(keys) & ~eligible.oversized]
    ai = read(root / "evidence/existing_ai_rows.tsv.gz")
    coverage = read(root / "ai_coverage/candidate_cell_coverage.tsv.gz")
    all_scaffolds = {cell: read(root / "scaffold" / f"{cell}.reference_network.tsv.gz")
                     for cell in ("K562", "GM12878", "HepG2")}
    output = []
    for key in sorted(keys, key=lambda k: tuple(map(int, k.split(":")[:2]))):
        top = p1.loc[p1.variant_key.eq(key)]
        allchains = chains.loc[chains.variant_key.eq(key)]
        genetics = eligible.loc[eligible.variant_key.eq(key)].drop_duplicates("trait")
        trait_rows = []
        for row in genetics.to_dict("records"):
            f, g = (number(row["ordinary_" + m + "_eligible_pip"]) for m in ("finemap", "gctb"))
            dual = f is not None and g is not None and f >= .5 and g >= .5
            discordant = f is not None and g is not None and ((f >= .1 and g < .01) or (g >= .1 and f < .01))
            trait_rows.append(dict(
                trait=row["trait"], locus_id=row["locus_id"], finemap_raw=number(row["finemap_pip"]),
                gctb_raw=number(row["gctb_PIP"]), finemap_qc=row["finemap_qc_screen"],
                gctb_qc=row["gctb_qc_screen"], finemap_qc_pip=f, gctb_qc_pip=g,
                beta_alt=number(row["gwas_beta_alt"]), effect_allele=row["alt"],
                same_trait_dual_ge05=dual, method_discrepancy=discordant,
                kmax_flag=row["kmax10_saturation_screen"], gctb_rhat=number(row["gctb_GelmanRubin_R"]),
            ))
        cells = []
        for cell, group in top.groupby("cell"):
            structures = []
            for element, g in group.groupby("element_id"):
                source = all_scaffolds[cell]
                source = source.loc[source.chrom.eq(g.chrom.iloc[0]) & source.element_start.eq(g.element_start.iloc[0])
                                    & source.element_end.eq(g.element_end.iloc[0])]
                tss = pd.to_numeric(source.target_tss, errors="coerce")
                inside = source.loc[tss.ge(int(g.element_start.iloc[0])) & tss.lt(int(g.element_end.iloc[0]))]
                # This is a coordinate relation in the frozen source, not a complete promoter annotation.
                structures.append(dict(element=element, length=int(g.element_end.iloc[0]-g.element_start.iloc[0]),
                                       p1_genes=sorted(set(g.target_gene_symbol)),
                                       any_reference_tss_inside=not inside.empty,
                                       reference_tss_genes_inside=sorted(set(inside.target_gene_symbol)),
                                       p1_tss_rows=g[["target_gene_symbol", "target_tss", "re2g_score"]].drop_duplicates().to_dict("records")))
            motifs = group[["human_tf_symbols", "selected_motif_id", "selected_motif_reference_supported",
                            "origin", "modulation", "binding_fraction", "center_offset", "footprint_id",
                            "fp_start", "fp_end", "ref_score", "alt_score"]].drop_duplicates()
            cov = coverage.loc[coverage.cell.eq(cell) & coverage.variant_key.eq(key)]
            cells.append(dict(cell=cell, p1_chain_count=len(group),
                              p1_tfs=sorted(set(group.human_tf_symbols)),
                              p1_genes=sorted(set(group.target_gene_symbol)),
                              all_chain_genes=sorted(set(allchains.loc[allchains.cell.eq(cell), "target_gene_symbol"])),
                              ai_status=group.ai_status.iloc[0], ai_family_directions=group.ai_family_directions.iloc[0],
                              coverage=cov.to_dict("records"), structures=structures, motifs=motifs.to_dict("records")))
        a = ai.loc[ai.match_key.eq(key)]
        ai_cols = ["model", "assay", "cell", "edit_id", "interpretation", "effect", "reverse_effect",
                   "direction", "status", "orientation_sign_agrees", "position_sign_stable", "effect_units"]
        output.append(dict(variant_key=key, rsid=top.rsid.iloc[0], p1_cells=cells,
                           genetics=trait_rows, ai_rows=a[ai_cols].to_dict("records")))
    path = args.out / "p1_evidence.json"
    path.write_text(json.dumps(clean(output), indent=2, allow_nan=False) + "\n")
    receipt = dict(status="bounded_export_complete", variants=len(output), source=str(chains_path),
                   source_sha256=hashlib.sha256(chains_path.read_bytes()).hexdigest(),
                   output_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                   scope="21 ordinary-region P1 variants; P1 is heuristic, not integrated causal confidence")
    (args.out / "export_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    for row in output:
        print(row["rsid"],row["variant_key"],[(c["cell"], [(x["length"],x["reference_tss_genes_inside"]) for x in c["structures"]]) for c in row["p1_cells"]],flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    main(p.parse_args())
