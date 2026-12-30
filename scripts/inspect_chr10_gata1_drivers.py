#!/usr/bin/env python3
"""Audit existing chr10 motif contributions and candidate gene evidence, without refitting."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from run_motif_perturbation_pilot import Intervals


DRIVER = "10:24569461:A>G"
TRAITS = ("MCH", "MCV", "RBCDW")
CELLS = ("K562", "GM12878", "HepG2")
ACCESSIONS = ("ENCFF976OKL", "ENCFF978BWG", "ENCFF775WBY")


def main(args):
    args.out.mkdir(parents=True, exist_ok=False)
    base = args.base
    current = base / "foodie_motif_ld_calibration_20261021"
    old = base / "foodie_motif_perturbation_pilot_20261021"
    network = base / "foodie_three_cell_20261020"
    projection = base / "foodie_three_cell_projection_20261021/results_v2"
    inputs = set()

    def read(path, **kwargs):
        inputs.add(str(path))
        return pd.read_csv(path, sep="\t", **kwargs)

    def save(rows, name):
        frame = pd.concat(rows, ignore_index=True) if isinstance(rows, list) else rows
        frame.to_csv(args.out / (name + ".tsv"), sep="\t", index=False)

    fp_path = network / "input/K562_NDR_Called_Footprints.bed"
    inputs.add(str(fp_path))
    fp = Intervals([fp_path])
    contributions, checks, motifs, ai, genetics, ld = [], [], [], [], [], []
    for trait in TRAITS:
        targets = read(current / "results" / trait / "targets.tsv.gz")
        scores = read(old / "results" / trait / "allele_scores.tsv.gz")
        motifs.append(scores.loc[scores.variant_key.eq(DRIVER)].assign(trait=trait))
        selected = scores.loc[scores.motif_id.eq("MA0035.5")]
        joined = targets.merge(selected, on="variant_key", validate="many_to_one")
        assert len(joined) == len(targets), "Missing target motif scores"
        hit = np.zeros(len(joined), dtype=bool)
        for chrom, indices in joined.groupby("hg38_chrom").groups.items():
            pos = joined.loc[indices, "hg38_pos"].to_numpy() - 1
            center = pos + joined.loc[indices, "center_offset"].to_numpy()
            hit[indices] = fp.contains("chr" + str(chrom), pos) & fp.contains("chr" + str(chrom), center)
        joined["foodie_snp_and_center_hit"] = hit
        joined["observed_all"] = joined.pip * joined.modulation.abs() * hit
        joined["observed_matched"] = joined.observed_all * joined.controls.ge(3)
        locus = (f"{trait}clump_chr10_23909717_25769714" if trait == "RBCDW"
                 else f"{trait}clump_chr10_24037469_25290442")
        region = joined.loc[joined.locus_id.eq(locus)].copy()
        region["trait"] = trait
        locus_table = read(current / "results" / trait / "locus_contributions.tsv.gz")
        for method in ("FINEMAP", "GCTB"):
            expected = locus_table.loc[(locus_table.cell == "K562") &
                                      (locus_table.layer == "FOODIE_raw") &
                                      (locus_table.motif_id == "MA0035.5") &
                                      (locus_table.method == method)]
            local = region.loc[region.method.eq(method)]
            total = joined.loc[joined.method.eq(method), "observed_matched"].sum()
            subtotal = local.observed_matched.sum()
            np.testing.assert_allclose(total, expected.observed_matched.sum(), atol=1e-12, rtol=0)
            np.testing.assert_allclose(subtotal, expected.loc[expected.locus_id.eq(locus), "observed_matched"].sum(), atol=1e-12, rtol=0)
            region.loc[region.method.eq(method), "share_of_global_matched_score"] = local.observed_matched / total
            region.loc[region.method.eq(method), "share_of_locus_matched_score"] = local.observed_matched / subtotal if subtotal else np.nan
            checks.append(dict(trait=trait, method=method, regional_targets=len(local),
                               nonzero_drivers=int(local.observed_matched.gt(0).sum()),
                               locus_observed=subtotal, global_observed=total,
                               reproduced_previous_totals=True))
        contributions.append(region)
        path = current / "ld" / trait / "chr10.aggregate_ld.npz"
        inputs.add(str(path))
        matrix = np.load(path)
        keys = list(matrix["variant_key"])
        driver_index = keys.index(DRIVER)
        for key in region.variant_key.unique():
            ld.append(dict(trait=trait, driver=DRIVER, other_variant=key,
                           r_squared=float(matrix["r"][driver_index, keys.index(key)] ** 2)))
        model = read(args.panel / trait / "foodie_ai_models.tsv.gz")
        model = model.loc[model.variant_key.eq(DRIVER)]
        assert len(model) == 6
        ai.append(model)
        cols = ["trait", "variant_key", "rsid", "ref", "alt", "gwas_beta_alt", "se", "p", "n",
                "finemap_pip", "gctb_PIP", "gctb_GelmanRubin_R", "gctb_rhat_flag", "reference_status",
                "low_ld_mac_lt20", "cross_reference_af_difference_gt01"]
        genetics.append(model[cols].drop_duplicates())
    save(contributions, "regional_variant_contributions")
    save(pd.DataFrame(checks), "contribution_audit")
    save(motifs, "driver_motif_scores")
    save(pd.DataFrame(ld), "regional_ld_to_driver")
    save(genetics, "driver_genetics")
    save(ai, "driver_ai_predictions_with_source_fields")

    links, expression, footprints, annotations, cell_audit = [], [], [], [], []
    for cell, acc in zip(CELLS, ACCESSIONS):
        raw = read(network / "input" / f"{cell}_NDR_Called_Footprints.bed")
        raw = raw.loc[raw.Chrom.eq("chr10") & raw.Start.le(24569460) & raw.End.gt(24569460)]
        footprints.append(raw.assign(cell=cell))
        path = network / "input" / f"{cell}.new_FOODIE_footprint_TF_motif_assignments.tsv.gz"
        if cell == "HepG2":
            path = network / "results/HepG2_motifs" / path.name
        annotation = read(path)
        annotation = annotation.loc[annotation.Chrom.eq("chr10") & annotation.Start.le(24569460) & annotation.End.gt(24569460)]
        annotations.append(annotation.assign(cell=cell))
        edges = read(projection / "identity" / f"{cell}.harmonized_edges.tsv.gz")
        edges = edges.loc[edges.chrom.eq("chr10") & edges.fp_start.le(24569460) & edges.fp_end.gt(24569460)]
        direct = read(network / "resources_v2/input" / f"{acc}.bed.gz")
        direct = direct.loc[direct["#chr"].eq("chr10") & direct.start.le(24569460) & direct.end.gt(24569460)]
        links.append(direct.assign(variant_key=DRIVER, accession=acc))
        genes = ["GATA1", "GATA2", "ARHGAP21", "GPR158", "LINC01516", "PRTFDC1"]
        for rep in ("rep1", "rep2", "mean"):
            exp = read(network / "resources_v2/prepared" / f"{cell}.{rep}.transcripts.tsv")
            exp = exp.loc[exp.gene_name.isin(genes)].groupby(["gene_id", "gene_name"], as_index=False).tpm.sum()
            expression.append(exp.assign(cell=cell, replicate=rep))
        cell_audit.append(dict(cell=cell, footprints=len(raw), reference_motif_annotations=len(annotation),
                               existing_network_edges=len(edges), direct_dnase_re2g_links=len(direct)))
    save(links, "driver_dnase_only_re2g")
    save(expression, "candidate_gene_expression")
    save(footprints, "driver_foodie_footprints")
    save(annotations, "driver_reference_motif_annotations")
    save(pd.DataFrame(cell_audit), "cell_evidence_audit")
    manifest = {p: dict(size_bytes=Path(p).stat().st_size, mtime_ns=Path(p).stat().st_mtime_ns) for p in sorted(inputs)}
    (args.out / "input_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    summary = dict(status="complete", driver=DRIVER, total_reproduction_checks=6,
                   cell_audit=cell_audit, contribution_checks=checks,
                   target_claim="unresolved competing genes; predictions are not causal validation")
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    main(parser.parse_args())
