"""Attach locus-specific and external evidence to the MCH heme-program links."""
import hashlib
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd

ROOT = Path("/__vartfbridge__/work/varTFBridge")
BASELINE = ROOT / "k562_top1_tf_crispr_all_20261111"
sys.path.insert(0, str(BASELINE))
from run import index_bed, overlap  # noqa: E402

LD = ROOT / "foodie_mch_allqc_ld_calibration_20261025/prepared/accessible_variants.tsv.gz"
NET = ROOT / "foodie_bulk_network_v1_20261021/results/scaffold/K562.reference_network.tsv.gz"
SYM = ROOT / "foodie_dnase_comparison_20261026/chains/symmetric_candidate_chains.tsv.gz"
PROGRAM = ROOT / "foodie_ota_perturbseq_20261025/program_mapping"
MEASURED = ROOT / "k562_eregulon_perturbseq_20261111/results/measured_TF_gene.tsv.gz"
FOODIE = ROOT / "foodie_three_cell_20261020/input/K562_NDR_Called_Footprints.bed"


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def main(work):
    members = read(PROGRAM / "program_members_top300.tsv.gz").query("program == 'P40' and rank <= 200")
    linked = read(work / "results/variant_CRE_gene.tsv.gz").query("annotation == 'FOODIE'")
    linked = linked[linked.target.isin(members.gene_id)].rename(
        columns={"start": "element_start", "end": "element_end", "target": "target_gene_id"})
    variants = read(LD)
    fields = ["variant_key", "rsid", "locus_id", "locus_unit_r2_0.1", "locus_unit_r2_0.2",
              "FINEMAP_eligible_pip", "GCTB_eligible_pip", "FINEMAP_qc_eligible", "GCTB_qc_eligible"]
    linked = linked.merge(variants[fields], on="variant_key", validate="many_to_one")
    for rep in (1, 2):
        exp = read(ROOT / f"foodie_three_cell_20261020/resources_v2/prepared/K562.rep{rep}.genes.tsv").set_index("gene_id").tpm
        linked[f"target_tpm_rep{rep}"] = linked.target_gene_id.map(exp)
    linked = linked[linked.target_tpm_rep1.ge(1) & linked.target_tpm_rep2.ge(1)].copy()
    link_fields = ["variant_key", "chrom", "pos0", "element_start", "element_end", "target_gene_id"]
    linked = linked.sort_values("Score", ascending=False).drop_duplicates(link_fields)
    linked = linked.merge(members[["gene_id", "rank", "spectrum_score", "program_label"]].rename(columns={"gene_id":"target_gene_id","rank":"heme_rank"}),
                          on="target_gene_id", validate="many_to_one")
    linked.to_csv(work / "results/heme_FOODIE_variant_CRE_gene.tsv.gz", sep="\t", index=False)
    edge_key = ["chrom", "element_start", "element_end", "target_gene_id"]
    scaffold_cols = edge_key + ["fp_start", "fp_end", "footprint_id", "human_tf_symbols",
                                "human_ensembl_ids", "identity_status", "supporting_motif_ids",
                                "human_tf_tpm_rep1", "human_tf_tpm_rep2"]
    scaffold = read(NET, usecols=scaffold_cols).drop_duplicates()
    attached = linked.merge(scaffold[scaffold.identity_status.eq("resolved")], on=edge_key, validate="many_to_many")
    attached = attached[attached.fp_start.le(attached.pos0) & attached.fp_end.gt(attached.pos0)].copy()
    attached = attached[attached.human_tf_tpm_rep1.ge(1) & attached.human_tf_tpm_rep2.ge(1)]
    # Retain complex membership and evaluate each TF component independently.
    parts = []
    for row in attached.to_dict("records"):
        syms = re.split(r"::|;", row["human_tf_symbols"])
        ids = row["human_ensembl_ids"].split(";")
        if len(syms) == len(ids):
            for symbol, gene in zip(syms, ids):
                parts.append({**row, "tf_component": symbol, "tf_gene_id": gene})
    chain = pd.DataFrame(parts).drop_duplicates()
    assert not chain.empty
    exact = read(SYM, usecols=["variant_key", *edge_key, "annotation", "human_tf_symbols",
                              "selected_motif_id", "delta_alt_ref", "ai_status", "ai_direction"])
    exact = exact[exact.annotation.eq("FOODIE_core")].drop(columns="annotation").drop_duplicates()
    exact_key = ["variant_key", *edge_key, "human_tf_symbols"]
    exact = exact.sort_values("selected_motif_id").drop_duplicates(exact_key)
    chain = chain.merge(exact, how="left", on=exact_key, validate="many_to_one")
    chain["cached_SNP_spanning_motif"] = chain.selected_motif_id.notna()
    assay = read(BASELINE / "input/panel.tsv").set_index("tf")
    chips = {}
    for tf in set(chain.tf_component) & set(assay.index):
        row = assay.loc[tf]
        file = BASELINE / "input/peaks" / f"{row.file_accession}.bed.gz"
        assert hashlib.md5(file.read_bytes()).hexdigest() == row.md5sum
        chips[tf] = index_bed(file)
    chain["chip_accession"] = chain.tf_component.map(assay.file_accession)
    chain["chip_at_SNV"] = pd.array([
        overlap(chips[r.tf_component], r.chrom, r.pos0, r.pos0+1) if r.tf_component in chips else pd.NA
        for r in chain.itertuples()], dtype="boolean")
    program = read(PROGRAM / "all_gene_program_perturbations.tsv.gz").query("program == 'P40'")
    program = program[program.gene_id.notna()][["gene_id", "knockdown_beta", "q_all_gene_program_tests"]]
    assert program.gene_id.is_unique
    chain = chain.merge(program.rename(columns={"gene_id":"tf_gene_id", "knockdown_beta":"TF_program_KD_beta",
                                                "q_all_gene_program_tests":"TF_program_q"}),
                        how="left", on="tf_gene_id", validate="many_to_one")
    chain = chain.merge(program.rename(columns={"gene_id":"target_gene_id", "knockdown_beta":"Gene_program_KD_beta",
                                                "q_all_gene_program_tests":"Gene_program_q"}),
                        how="left", on="target_gene_id", validate="many_to_one")
    measured = read(MEASURED).rename(columns={"tf":"tf_component", "target":"target_gene_id", "log2FC":"TF_gene_KD_log2FC",
                                            "q_tf":"TF_gene_q_within_TF", "p":"TF_gene_p", "q_global":"TF_gene_q_all"})
    chain = chain.merge(measured, on=["tf_component", "target_gene_id"], how="left", validate="many_to_one")
    chain.to_csv(work / "results/heme_FOODIE_chain_evidence.tsv.gz", sep="\t", index=False)
    selected = chain[chain.FINEMAP_eligible_pip.ge(.01) | chain.GCTB_eligible_pip.ge(.01)].copy()
    selected = selected.sort_values(["FINEMAP_eligible_pip", "GCTB_eligible_pip", "heme_rank"], ascending=[False, False, True])
    selected.to_csv(work / "summary/heme_FOODIE_chain_review.tsv", sep="\t", index=False)
    print(f"Heme raw FOODIE links: {len(linked)}; resolved expressed chain rows: {len(chain)}; bounded review: {len(selected)}", flush=True)
    print(selected[["rsid", "tf_component", "TargetGene", "FINEMAP_eligible_pip", "GCTB_eligible_pip",
                    "heme_rank", "chip_at_SNV", "TF_program_q", "TF_gene_q_within_TF"]].head(30).to_string(index=False), flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
