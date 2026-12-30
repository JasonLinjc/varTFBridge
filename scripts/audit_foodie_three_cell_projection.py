#!/usr/bin/env python3
"""Independent full-output structural/count audit using pandas group operations."""
import argparse
import json
import math
from pathlib import Path

import pandas as pd


def read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def main(args):
    output = {}
    for trait in args.traits:
        root = args.results / trait
        n = read(root / "variant_network_projection.tsv.gz")
        p = read(root / "variant_program_projection.tsv.gz")
        comparison = read(root / "cell_comparison.tsv")
        programs = read(root / "program_comparison.tsv")
        summary = json.loads((root / "summary.json").read_text())
        assert not n.duplicated(["cell", "variant_key"]).any()
        assert not p.duplicated(["cell", "variant_key", "human_program_id"]).any()
        assert n.trait.eq(trait).all() and p.trait.eq(trait).all()
        # A genetic record must have identical evidence in every cell.
        for col in ("finemap_pip", "gctb_PIP", "gwas_beta_alt", "locus_id",
                    "finemap_qc_screen", "gctb_qc_screen"):
            assert n.groupby("variant_key")[col].nunique().le(1).all(), col
        expected_membership = p.groupby(["cell", "variant_key"]).human_program_id.agg(
            lambda x: ";".join(sorted(x))
        ).to_dict()
        for row in n.itertuples():
            assert row.human_program_ids == expected_membership.get((row.cell, row.variant_key), "")
        # All program/footprint/gene annotations must be supported by source edges.
        for cell in ("K562", "GM12878", "HepG2"):
            source = read(args.identity / f"{cell}.harmonized_edges.tsv.gz")
            source = source[source.identity_status.eq("resolved")]
            edges = {}
            for row in source.itertuples():
                key = (row.footprint_id, row.human_program_id)
                item = edges.setdefault(key, {
                    "genes": set(), "motifs": set(), "labels": set(),
                    "chrom": row.chrom, "start": int(row.fp_start), "end": int(row.fp_end),
                })
                item["genes"].add(row.target_gene_id)
                item["motifs"].update(row.supporting_motif_ids.split(";"))
                item["labels"].add(row.tf_motif_label)
            for row in p[p.cell.eq(cell)].itertuples():
                chrom, pos, alleles = row.variant_key.split(":")
                start = int(pos) - 1
                end = start + len(alleles.split(">")[0])
                genes, motifs, labels = set(), set(), set()
                for fp in row.program_footprint_ids.split(";"):
                    edge = edges[fp, row.human_program_id]
                    assert edge["chrom"] == "chr" + chrom
                    assert start < edge["end"] and end > edge["start"]
                    genes.update(edge["genes"])
                    motifs.update(edge["motifs"])
                    labels.update(edge["labels"])
                assert genes == set(row.target_gene_ids.split(";"))
                assert motifs == set(row.motif_ids.split(";"))
                assert labels == set(row.motif_labels.split(";"))
        # Recompute all methods, views, counts and masses from deduplicated long output.
        for method, col, qc_col in (
            ("FINEMAP", "finemap_pip", "finemap_qc_screen"),
            ("GCTB", "gctb_PIP", "gctb_qc_screen"),
        ):
            values = pd.to_numeric(p[col], errors="coerce")
            for view in ("all_valid", "qc_screened", "ordinary_qc", "expressed_both_reps_qc"):
                mask = values.between(0, 1)
                if view != "all_valid":
                    mask &= p[qc_col].eq("True")
                if view == "ordinary_qc":
                    mask &= p.oversized.eq("False")
                if view == "expressed_both_reps_qc":
                    mask &= p.tf_expressed_both_reps_tpm1.eq("True")
                selected = p.loc[mask].copy()
                selected["pip"] = values[mask]
                for cell in ("K562", "GM12878", "HepG2"):
                    s = selected[selected.cell.eq(cell)]
                    unique = s.drop_duplicates("variant_key")
                    reported = comparison[(comparison.cell == cell) & (comparison.method == method)
                                          & (comparison.view == view)].iloc[0]
                    verify(unique, reported)
                    reported_programs = programs[(programs.cell == cell) & (programs.method == method)
                                                 & (programs.view == view)].set_index("human_program_id")
                    assert set(s.human_program_id) == set(reported_programs.index)
                    for pid, group in s.groupby("human_program_id"):
                        verify(group, reported_programs.loc[pid])
        for cell in ("K562", "GM12878", "HepG2"):
            assert len(n[n.cell.eq(cell)]) == summary["counts"][cell + "_raw_overlap_variants"]
            count = p[p.cell.eq(cell)].variant_key.nunique()
            assert count == summary["counts"][cell + "_resolved_network_variants"]
        output[trait] = {
            "status": "passed", "variant_cell_rows": len(n), "variant_program_rows": len(p),
            "common_input_rows": summary["counts"]["input_rows"],
            "checks": [
                "unique_variant_cell_and_variant_program", "cross_cell_genetic_identity",
                "full_source_network_edge_gene_motif_and_halfopen_overlap",
                "all_method_view_cell_and_program_counts_pip_masses_and_locus_counts",
            ],
        }
    args.out.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps(output), flush=True)


def verify(frame, row):
    assert len(frame) == int(row["variants"])
    assert frame.locus_id.nunique() == int(row["loci"])
    assert math.isclose(frame["pip"].sum(), float(row["pip_mass"]), rel_tol=1e-9, abs_tol=1e-9)
    for threshold, name in ((.1, "ge01"), (.5, "ge05"), (.9, "ge09")):
        selected = frame[frame["pip"] >= threshold]
        assert len(selected) == int(row[name])
        assert selected.locus_id.nunique() == int(row["loci_" + name])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("results", "identity", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--traits", nargs="+", default=["MCH", "MCV", "RBCDW"])
    main(p.parse_args())
