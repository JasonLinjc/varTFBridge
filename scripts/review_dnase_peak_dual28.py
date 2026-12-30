#!/usr/bin/env python3
"""Audit the fixed 28 DNase-peak candidates; preserve original priorities."""
import argparse
from bisect import bisect_left, bisect_right
from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

from compare_foodie_dnase import ERYTHROID_TRAITS, dump, qc_pips, sha
from run_motif_perturbation_pilot import COLS


def read(path, **kw):
    return pd.read_csv(path, sep="\t", keep_default_na=False, **kw)


def parse_bool(value):
    token = str(value).lower()
    if token in ("true", "1"):
        return True
    if token in ("false", "0"):
        return False
    raise ValueError(f"Missing/invalid Boolean: {value!r}")


def freeze(args):
    args.run.mkdir(parents=True, exist_ok=False)
    for name in ("code", "logs", "traits", "results"):
        (args.run / name).mkdir()
    s = read(args.source / "selected_14trait_variants.tsv.gz")
    c = read(args.source / "chains/symmetric_candidate_chains.tsv.gz")
    for col in ("FINEMAP_qc_pip", "GCTB_qc_pip"):
        s[col] = pd.to_numeric(s[col], errors="coerce")
    dual = s.loc[~s.oversized & s.is_snv & s.FINEMAP_qc_pip.ge(.9) & s.GCTB_qc_pip.ge(.9)]
    c = c.loc[c.annotation.eq("DNase_DHS") & c.ordinary_selected]
    keys = set(dual.variant_key) & set(c.variant_key)
    assert len(keys) == 28
    c = c.loc[c.variant_key.isin(keys)]
    c.to_csv(args.run / "fixed28_chains.tsv.gz", sep="\t", index=False)
    rows = []
    for key, g in c.groupby("variant_key"):
        rows.append(dict(variant_key=key, rsid=g.rsid.iloc[0],
                         candidate_TFs=";".join(sorted(set(g.human_tf_symbols))),
                         candidate_genes=";".join(sorted(set(g.target_gene_symbol))),
                         qualifying_traits=";".join(sorted(set(dual.loc[dual.variant_key.eq(key), "trait"]))),
                         original_K562_P1=bool(g.original_K562_P1.iloc[0]), ai_status=g.ai_status.iloc[0]))
    pd.DataFrame(rows).to_csv(args.run / "fixed28.tsv", sep="\t", index=False)
    dump(args.run / "selection.json", dict(n=28, keys=sorted(keys),
         rule="ordinary K562 DNase-peak symmetric chain, at least one same trait with both QC PIPs>=0.9",
         inputs_sha256={str(args.source / p): sha(args.source / p) for p in
                        ("selected_14trait_variants.tsv.gz", "chains/symmetric_candidate_chains.tsv.gz")},
         original_priorities_modified=False, threshold_changed=False))


def extract(args):
    keys = set(json.loads((args.run / "selection.json").read_text())["keys"])
    root = args.panel / "traits" / args.trait
    q = read(root / "locus_qc.tsv", dtype=str)
    saturated = set(q.loc[q.kmax10_saturation_screen.eq("True"), "locus_id"])
    rows = []
    cols = list(dict.fromkeys(COLS + ["ld_minor_allele_count", "ld_a1_frequency", "info", "se", "p", "n", "scientific_qc"]))
    for g in pd.read_csv(root / "finemap_gctb_all.tsv.gz", sep="\t", dtype=str,
                         keep_default_na=False, usecols=cols, chunksize=250000):
        g = g.loc[g.variant_key.isin(keys)].copy()
        if g.empty:
            continue
        common, pips = qc_pips(g, saturated)
        g["common_qc"] = common
        for method in pips:
            g[method + "_qc_pip"] = pips[method]
        g["kmax10_saturation_screen"] = g.locus_id.isin(saturated)
        g["trait"] = args.trait
        rows.append(g)
    d = pd.concat(rows, ignore_index=True)
    assert not d.variant_key.duplicated().any()
    out = args.run / "traits" / args.trait
    out.mkdir(exist_ok=False)
    d.to_csv(out / "all_candidate_QC.tsv", sep="\t", index=False)
    dump(out / "COMPLETE.json", dict(status="passed", trait=args.trait, found=len(d),
         absent_from_regional_panel=sorted(keys - set(d.variant_key)),
         source_sha256=sha(root / "finemap_gctb_all.tsv.gz"), output_sha256=sha(out / "all_candidate_QC.tsv")))
    print(args.trait, len(d), flush=True)


def context(gtf, positions):
    """Collect exact feature overlaps; transcript-aware context, not consequence inference."""
    by_chr = defaultdict(list)
    for key in positions:
        c, p, _ = key.split(":")
        by_chr["chr" + c].append((int(p) - 1, key))
    for c in by_chr:
        by_chr[c].sort()
    point_arrays = {c: [p for p, k in vals] for c, vals in by_chr.items()}
    output = []
    with gtf.open() as h:
        for line in h:
            if line.startswith("#"):
                continue
            f = line.rstrip().split("\t")
            c, feature = f[0], f[2]
            if c not in by_chr or feature not in ("gene", "transcript", "exon", "CDS", "UTR", "start_codon", "stop_codon"):
                continue
            s, e = int(f[3]) - 1, int(f[4])
            lo, hi = bisect_left(point_arrays[c], s), bisect_left(point_arrays[c], e)
            if lo == hi:
                continue
            attrs = dict(re.findall(r'(\w+) "([^"]*)"', f[8]))
            for p, key in by_chr[c][lo:hi]:
                output.append(dict(variant_key=key, feature=feature, start0=s, end0=e, strand=f[6],
                                   gene_id=attrs.get("gene_id", ""), gene_name=attrs.get("gene_name", ""),
                                   transcript_id=attrs.get("transcript_id", ""), transcript_type=attrs.get("transcript_type", "")))
    return pd.DataFrame(output)


def chip_audit(args, fixed):
    meta_path = args.chip / "K562_ChIP_narrowPeak_metadata.tsv"
    meta = read(meta_path, dtype=str)
    queries = defaultdict(list)
    for r in fixed.itertuples():
        proteins = {p for label in r.candidate_TFs.split(";") for p in label.split("::")}
        extra = {"rs1175550": {"TAL1", "GATA1", "ZBTB7A"},
                 "rs144204502": {"E2F1", "E2F3", "E2F4", "E2F7"}, "rs57565032": {"CTCF"}}.get(r.rsid, set())
        c, p, _ = r.variant_key.split(":")
        for tf in proteins | extra:
            queries[tf].append((r.variant_key, "chr" + c, int(p) - 1, tf in extra))
    hits, availability, receipts = [], [], {}
    for tf, sites in sorted(queries.items()):
        files = meta.loc[meta.tf_name.eq(tf)]
        for key, c, p, extra in sites:
            availability.append(dict(variant_key=key, tf=tf, selected_files=len(files), literature_or_family_competitor=extra))
        for r in files.itertuples():
            path = args.chip / r.award_rfa / f"{tf}_{r.experiment_accession}_{r.file_accession}.bed.gz"
            if not path.exists():
                receipts[str(path)] = {"status": "missing_file_not_negative"}
                continue
            digest = hashlib.md5(path.read_bytes()).hexdigest()
            assert digest == r.md5sum, str(path)
            receipts[str(path)] = {"md5_verified": digest, "assembly": "GRCh38_by_frozen_collection_selection",
                                   "live_metadata_or_antibody_audit": "not_refreshed"}
            with gzip.open(path, "rt") as h:
                for line in h:
                    f = line.rstrip().split("\t")
                    s, e = int(f[1]), int(f[2])
                    for key, c, p, extra in sites:
                        if f[0] == c and s <= p < e:
                            summit = s + int(f[9]) if len(f) > 9 and int(f[9]) >= 0 else None
                            hits.append(dict(variant_key=key, tf=tf, file=r.file_accession, experiment=r.experiment_accession,
                                             start0=s, end0=e, summit_distance=abs(summit - p) if summit is not None else np.nan,
                                             output_type=r.output_type, md5_verified=True, literature_or_family_competitor=extra))
    return pd.DataFrame(hits), pd.DataFrame(availability), receipts


def review(args):
    from pyfaidx import Fasta
    out = args.run / args.results_dir
    out.mkdir(exist_ok=False)
    fixed = read(args.run / "fixed28.tsv")
    chains = read(args.run / "fixed28_chains.tsv.gz")
    keys = set(fixed.variant_key)
    genetics = []
    for t in ERYTHROID_TRAITS:
        receipt = json.loads((args.run / "traits" / t / "COMPLETE.json").read_text())
        path = args.run / "traits" / t / "all_candidate_QC.tsv"
        assert receipt["status"] == "passed" and sha(path) == receipt["output_sha256"]
        genetics.append(read(path))
    genetics = pd.concat(genetics, ignore_index=True)
    for col in ("FINEMAP_qc_pip", "GCTB_qc_pip"):
        genetics[col] = pd.to_numeric(genetics[col], errors="coerce")
    global_qc = read(args.source / "summary/inherited_trait_method_qc.tsv", dtype=str)
    genetics = genetics.merge(global_qc[["trait", "gctb_global_rhat_flags", "gctb_nonfinite_parameter_sd", "scientific_status"]],
                              on="trait", how="left", validate="many_to_one")
    genetics["same_trait_dual09"] = (~genetics.oversized & genetics.FINEMAP_qc_pip.ge(.9) & genetics.GCTB_qc_pip.ge(.9))
    genetics["method_discrepancy"] = ((genetics.FINEMAP_qc_pip.ge(.1) & genetics.GCTB_qc_pip.lt(.01))
                                      | (genetics.GCTB_qc_pip.ge(.1) & genetics.FINEMAP_qc_pip.lt(.01)))
    assert set(genetics.loc[genetics.same_trait_dual09, "variant_key"]) == keys
    genetics.to_csv(out / "all14trait_genetic_QC.tsv", sep="\t", index=False)
    presence = pd.MultiIndex.from_product([sorted(keys), ERYTHROID_TRAITS], names=["variant_key", "trait"]).to_frame(index=False)
    presence["regional_record_present"] = [(k, t) in set(zip(genetics.variant_key, genetics.trait)) for k, t in zip(presence.variant_key, presence.trait)]
    presence.to_csv(out / "trait_presence.tsv", sep="\t", index=False)
    fa = Fasta(str(args.fasta), as_raw=True, sequence_always_upper=True)
    ref_checks = []
    for k in sorted(keys):
        c, p, allele = k.split(":")
        ref, alt = allele.split(">")
        pos = int(p) - 1
        seq = fa["chr" + c][pos - 50:pos + 51]
        assert len(seq) == 101 and seq[50] == ref and ref != alt and not set(ref + alt) - set("ACGT")
        ref_checks.append(dict(variant_key=k, reference_pass=True, context_sha256=hashlib.sha256(seq.encode()).hexdigest()))
    fa.close()
    pd.DataFrame(ref_checks).to_csv(out / "reference_checks.tsv", sep="\t", index=False)
    overlaps = context(args.gtf, keys)
    overlaps.to_csv(out / "gencode_v49_feature_overlaps.tsv.gz", sep="\t", index=False)
    hits, availability, chip_receipts = chip_audit(args, fixed)
    hits.to_csv(out / "selected_chip_peak_hits.tsv", sep="\t", index=False)
    availability.to_csv(out / "selected_chip_availability.tsv", sep="\t", index=False)
    dump(out / "chip_file_receipts.json", chip_receipts)
    print(f"ChIP: {len(hits)} peak hits; GTF: {len(overlaps)} feature overlaps", flush=True)
    # All measured genes remain, including alternatives absent from the predicted chain.
    cp = args.base / "crispr_coloc_chain_review_20260921/input/EPCrisprBenchmark_ensemble_data_GRCh38.tsv.gz"
    tests = read(cp)
    tests = tests.loc[tests.CellType.eq("K562")]
    tests.PowerAtEffectSize20 = pd.to_numeric(tests.PowerAtEffectSize20, errors="coerce")
    crispr_rows = []
    for key, group in chains.groupby("variant_key"):
        c, pos, _ = key.split(":")
        c, p = "chr" + c, int(pos) - 1
        same = tests.loc[tests.chrom.eq(c)]
        for element in group[["element_start", "element_end"]].drop_duplicates().itertuples(index=False):
            g = same.loc[same.chromStart.lt(element.element_end) & same.chromEnd.gt(element.element_start)]
            for r in g.to_dict("records"):
                direct = r["chromStart"] <= p < r["chromEnd"]
                state = ("invalid" if not parse_bool(r["ValidConnection"]) else "positive" if parse_bool(r["Regulated"]) else
                         "powered_negative_at_20pct" if np.isfinite(r["PowerAtEffectSize20"]) and r["PowerAtEffectSize20"] >= .8
                         else "not_significant_low_or_unknown_power")
                crispr_rows.append(dict(variant_key=key, element_start=element.element_start, element_end=element.element_end,
                                        SNP_inside_perturbed_interval=direct, measured_gene_in_chain=r["measuredGeneSymbol"] in set(group.target_gene_symbol),
                                        review_status=state, **r))
    crispr = pd.DataFrame(crispr_rows)
    crispr.to_csv(out / "existing_CRISPR_all_competing_genes.tsv", sep="\t", index=False)
    # Existing coloc scope is FOODIE-selected and mainly MCH/MCV/RBCDW; never call absent tests negative.
    coloc_rows = []
    oldroot = args.base / "regenie_gtex_genomewide_20260921/results/priority"
    chroms = sorted({int(k.split(":")[0]) for k in keys})
    for trait in ("MCH", "MCV", "RBCDW"):
        for chrom in chroms:
            folder = oldroot / f"{trait}_chr{chrom}"
            cp2, sp = folder / "foodie_candidates.tsv.gz", folder / "summary.tsv"
            if not cp2.exists() or not sp.exists():
                continue
            cc = read(cp2)
            cc = cc.loc[cc.variant_key.isin(keys)]
            if not cc.empty:
                coloc_rows.append(cc.merge(read(sp), on="comparison_id", validate="many_to_one"))
    coloc = pd.concat(coloc_rows, ignore_index=True) if coloc_rows else pd.DataFrame()
    coloc.to_csv(out / "existing_coloc_rows.tsv.gz", sep="\t", index=False)
    result = []
    for r in fixed.to_dict("records"):
        key = r["variant_key"]
        g = genetics.loc[genetics.variant_key.eq(key)]
        dual = g.loc[g.same_trait_dual09]
        h = hits.loc[hits.variant_key.eq(key)] if not hits.empty else hits
        cg = crispr.loc[crispr.variant_key.eq(key)] if not crispr.empty else crispr
        features = overlaps.loc[overlaps.variant_key.eq(key)]
        record = dict(**r, dual09_traits=";".join(sorted(set(dual.trait))),
                      dual09_traits_without_global_rhat_warning=";".join(sorted(set(dual.loc[dual.gctb_global_rhat_flags.eq(""), "trait"]))),
                      dual09_traits_with_global_rhat_warning=";".join(sorted(set(dual.loc[dual.gctb_global_rhat_flags.ne(""), "trait"]))),
                      any_trait_method_discrepancy=bool(g.method_discrepancy.any()),
                      variant_feature_classes=";".join(sorted(set(features.feature))),
                      CDS_overlap_any_transcript=bool(features.feature.eq("CDS").any()),
                      UTR_overlap_any_transcript=bool(features.feature.eq("UTR").any()),
                      overlapping_gene_symbols=";".join(sorted(set(features.gene_name))),
                      chip_TFs=";".join(sorted(set(h.tf))) if not h.empty else "",
                      chip_files_n=h.file.nunique() if not h.empty else 0,
                      direct_CRISPR_positive_genes=";".join(sorted(set(cg.loc[cg.SNP_inside_perturbed_interval & cg.review_status.eq("positive"), "measuredGeneSymbol"]))) if not cg.empty else "",
                      full_CRE_CRISPR_positive_genes=";".join(sorted(set(cg.loc[cg.review_status.eq("positive"), "measuredGeneSymbol"]))) if not cg.empty else "",
                      CRISPR_scope="existing_benchmark_may_overlap_rE2G_training_not_allele_specific",
                      existing_coloc_recorded=not coloc.empty and key in set(coloc.variant_key),
                      missing_AI_is_negative=False, new_causal_confidence_assigned=False)
        result.append(record)
    pd.DataFrame(result).to_csv(out / "variant28_review.tsv", sep="\t", index=False)
    dump(out / "COMPLETE.json", dict(status="passed", fixed_variants=28, genetic_records=len(genetics),
         reference_checks=28, raw_genetic_QC_retained=True, original_priorities_changed=False,
         CDS_overlap_variants=sum(r["CDS_overlap_any_transcript"] for r in result),
         variants_with_selected_chip=sum(r["chip_files_n"] > 0 for r in result),
         variants_with_direct_CRISPR_positive=sum(bool(r["direct_CRISPR_positive_genes"]) for r in result),
         AI_missing=sum(str(r["ai_status"]).startswith("not_scored") for r in result),
         selected_chip_files_verified=len([v for v in chip_receipts.values() if "md5_verified" in v]),
         gtf_source=str(args.gtf), gtf_size=args.gtf.stat().st_size,
         prior_gtf_sha256="ff32fd55c6799b3b94fe10aa17b2b5d4da952fa1de12fe44afadf32e949ec914",
         crispr_sha256=sha(cp), fixed_chain_sha256=sha(args.run / "fixed28_chains.tsv.gz")))
    print((out / "COMPLETE.json").read_text(), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["freeze", "extract", "review"])
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--base", type=Path, default=Path("/__vartfbridge__/work/varTFBridge"))
    p.add_argument("--source", type=Path, default=Path("/__vartfbridge__/work/varTFBridge/foodie_dnase_comparison_20261026"))
    p.add_argument("--panel", type=Path, default=Path("/__vartfbridge__/work/finemap_gctb_foodie_ai_20261010/panel"))
    p.add_argument("--trait", choices=ERYTHROID_TRAITS)
    p.add_argument("--results-dir", default="results_v2")
    p.add_argument("--chip", type=Path, default=Path("/__vartfbridge__/shared/TFBS_calling_benchmarking/chip_seq/K562_narrowPeak"))
    p.add_argument("--gtf", type=Path, default=Path("/__vartfbridge__/shared/databases/gencode/v49_hg38/gencode.v49.annotation.gtf"))
    p.add_argument("--fasta", type=Path, default=Path("/__vartfbridge__/shared/databases/golden_path_hg38/hg38.fa"))
    a = p.parse_args()
    {"freeze": freeze, "extract": extract, "review": review}[a.stage](a)
