"""Audit pre-existing variant-spanning motif hypotheses independently of the scaffold."""
from pathlib import Path
import re
import sys

import pandas as pd

ROOT = Path("/__vartfbridge__/work/varTFBridge")
OLD = ROOT / "foodie_dnase_comparison_20261026/chains/symmetric_candidate_chains.tsv.gz"
FOODIE = ROOT / "foodie_three_cell_20261020/input/K562_NDR_Called_Footprints.bed"
PROG = ROOT / "foodie_ota_perturbseq_20261025/program_mapping"
BENCH = ROOT / "k562_cre_gene_crispr_benchmark_20261111/full/results"
MEASURED = ROOT / "k562_eregulon_perturbseq_20261111/results/measured_TF_gene.tsv.gz"
KEY = ["variant_key", "chrom", "element_start", "element_end", "target_gene_id"]


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def main(work):
    heme = read(work / "results/heme_FOODIE_variant_CRE_gene.tsv.gz")
    fields = KEY + ["annotation", "annotation_start", "annotation_end", "selected_motif_id", "human_tf_symbols",
                    "human_ensembl_ids", "motif_origin", "ref_score", "alt_score", "delta_alt_ref", "modulation",
                    "ai_status", "ai_direction"]
    old = read(OLD, usecols=fields).query("annotation == 'FOODIE_core'").drop(columns="annotation")
    fp = read(FOODIE, usecols=["Chrom", "Start", "End"]).set_axis(
        ["chrom", "annotation_start", "annotation_end"], axis=1)
    old = old.merge(fp.drop_duplicates(), on=list(fp.columns), validate="many_to_one")
    rows = heme.merge(old, on=KEY, validate="one_to_many")
    assert (rows.annotation_start.le(rows.pos0) & rows.annotation_end.gt(rows.pos0)).all()
    component = []
    for row in rows.to_dict("records"):
        names = re.split(r"::|;", row["human_tf_symbols"])
        ids = row["human_ensembl_ids"].split(";")
        assert len(names) == len(ids)
        component += [{**row, "tf_component": tf, "tf_gene_id": gene} for tf, gene in zip(names, ids)]
    result = pd.DataFrame(component).drop_duplicates()
    for rep in (1, 2):
        exp = read(ROOT / f"foodie_three_cell_20261020/resources_v2/prepared/K562.rep{rep}.genes.tsv").set_index("gene_id").tpm
        result[f"tf_tpm_rep{rep}"] = result.tf_gene_id.map(exp)
    result["tf_expressed_both"] = result.tf_tpm_rep1.ge(1) & result.tf_tpm_rep2.ge(1)
    program = read(PROG / "all_gene_program_perturbations.tsv.gz").query("program == 'P40'").dropna(subset=["gene_id"])
    prog = program[["gene_id", "knockdown_beta", "q_all_gene_program_tests"]].rename(columns={
        "gene_id": "tf_gene_id", "knockdown_beta": "TF_program_KD_beta", "q_all_gene_program_tests": "TF_program_q",
    })
    result = result.merge(prog, how="left", on="tf_gene_id", validate="many_to_one")
    measured = read(MEASURED).rename(columns={"tf": "tf_component", "target": "target_gene_id",
                                               "log2FC": "TF_gene_KD_log2FC", "q_tf": "TF_gene_q_within_TF"})
    result = result.merge(measured[["tf_component", "target_gene_id", "TF_gene_KD_log2FC", "TF_gene_q_within_TF"]],
                          how="left", on=["tf_component", "target_gene_id"], validate="many_to_one")
    tests = read(BENCH / "tested_pairs_any_overlap.tsv.gz", usecols=["test_id", "cohort", "Dataset", "Regulated",
                                                                    "EffectSize", "pValueAdjusted"])
    positions = read(BENCH / "released_prediction_overlaps.tsv.gz", usecols=[
        "test_id", "chrom", "start", "end", "gene", "prediction_center", "reciprocal50",
    ])
    edges = ["chrom", "element_start", "element_end", "target_gene_id"]
    positions = positions.rename(columns={"start": "element_start", "end": "element_end", "gene": "target_gene_id"})
    support = positions.merge(tests, on="test_id", validate="many_to_one")
    support = support.merge(result[edges].drop_duplicates(), on=edges, validate="many_to_one")
    support = support.drop_duplicates()
    support.to_csv(work / "summary/heme_cached_motif_CRE_CRISPR.tsv", sep="\t", index=False)
    count = support[support.Regulated].groupby(edges).test_id.nunique().rename("positive_CRE_tests").reset_index()
    result = result.merge(count, on=edges, how="left", validate="many_to_one")
    result["positive_CRE_tests"] = result.positive_CRE_tests.fillna(0).astype(int)
    result.to_csv(work / "summary/heme_cached_SNP_motif_chains.tsv", sep="\t", index=False)
    print("Variant-spanning motif evidence rows:", len(result), flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
