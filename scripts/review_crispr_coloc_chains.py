"""Join current FOODIE candidates to CRISPR and existing coloc evidence on HPC.

Preserves measured-gene alternatives and trait-specific results; computes no
combined posterior and does not treat untested pairs as negative.
"""
import argparse
import csv
import gzip
import json
import math
from collections import defaultdict
from pathlib import Path


def read(path, delimiter="\t"):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def write(path, rows):
    if not rows:
        return
    with open(path, "w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def yes(value):
    return str(value).lower() == "true"


def num(value, default=0):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def min_p(tests):
    values = [num(t["pValueAdjusted"], float("nan")) for t in tests]
    return min([v for v in values if math.isfinite(v)], default="")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--links", type=Path, required=True)
    parser.add_argument("--methods", type=Path)
    args = parser.parse_args()
    root = args.root
    links = read(args.links)
    variants = {}
    gene_links = defaultdict(list)
    for row in links:
        variants.setdefault(row["variant_key"], row)
        gene_links[row["variant_key"], row["target_gene"]].append(row)
    crispr = read(root / "input/EPCrisprBenchmark_ensemble_data_GRCh38.tsv.gz")
    crispr = [r for r in crispr if r["CellType"] == "K562"]
    by_chrom = defaultdict(list)
    for row in crispr:
        by_chrom[row["chrom"]].append(row)
    previous = read(root / "input/variant_motif_gene_CRISPR_GTEx_evidence.csv.gz", ",")
    old = {(r["variant_id"], r["TargetGene"]): r for r in previous}
    coloc = read(root / "input/coloc_results_all.csv", ",")
    coloc_by_pair = defaultdict(list)
    for row in coloc:
        coloc_by_pair[row["variant_id"], row["gene"]].append(row)
    method_rows = read(args.methods or root / "finemap_snapshot/foodie_candidate_method_comparison.tsv")
    methods = defaultdict(list)
    for row in method_rows:
        methods[row["variant_key"]].append(row)
    overlap_rows = []
    pair_tests = defaultdict(list)
    seen = set()
    for row in links:
        fp = row["variant_key"], row["foodie_id"]
        if fp in seen:
            continue
        seen.add(fp)
        start, end = int(row["foodie_start"]), int(row["foodie_end"])
        for test in by_chrom[row["chrom"]]:
            left, right = int(test["chromStart"]), int(test["chromEnd"])
            if left >= end or right <= start:
                continue
            record = dict(variant_key=row["variant_key"], variant=row["gwfm_ids"],
                          foodie_id=row["foodie_id"],
                          variant_direct_overlap=left <= int(row["pos"])-1 < right,
                          **test)
            overlap_rows.append(record)
            pair_tests[row["variant_key"], test["measuredGeneSymbol"]].append(record)
    pair_keys = set(pair_tests)
    for key, row in variants.items():
        for (variant, gene), tests in coloc_by_pair.items():
            if variant in row["gwfm_ids"].split(";"):
                pair_keys.add((key, gene))
    evidence = []
    selected_methods = []
    for key, gene in sorted(pair_keys):
        row = variants[key]
        ids = row["gwfm_ids"].split(";")
        variant = ids[0]
        tests = pair_tests[key, gene]
        valid = [t for t in tests if yes(t["ValidConnection"])]
        positives = [t for t in valid if yes(t["Regulated"])]
        negatives = [t for t in valid if not yes(t["Regulated"]) and num(t["PowerAtEffectSize20"]) >= .8]
        status = ("positive_and_powered_negative" if positives and negatives else
                  "positive" if positives else "powered_negative" if negatives else
                  "negative_low_power" if valid else "invalid_only" if tests else "not_tested")
        prior = old.get((variant, gene), {})
        if prior and (prior["harmonized_chr"] != row["chrom"] or
                      int(prior["harmonized_start"]) != int(row["pos"])-1 or
                      {prior["harmonized_ref"], prior["harmonized_alt"]} != {row["ref"], row["alt"]}):
            prior = {}
        colocs = coloc_by_pair[variant, gene] if prior else []
        best = max(colocs, key=lambda t: num(t["PP.H4"]), default={})
        glinks = gene_links[key, gene]
        record = dict(variant=variant, variant_key=key, gene=gene,
                      current_gwfm_traits=row["traits"], current_max_gwfm_pip=row["max_pip"],
                      foodie_id=row["foodie_id"],
                      primary_tf=row["primary_tf"],
                      previous_prioritized_tf=prior.get("normalized_TF", ""),
                      previous_tf_change=prior.get("TF_change", ""),
                      previous_K562_ChIP_support=prior.get("K562_ChIP_support", ""),
                      exact_tf_changes=row["exact_allele_specific_tf_changes"],
                      re2g_score=max([num(g["re2g_score"]) for g in glinks], default=""),
                      crispr_status=status,
                      crispr_positive_datasets=";".join(sorted({t["Dataset"] for t in positives})),
                      crispr_positive_effects=";".join(sorted({t["EffectSize"] for t in positives})),
                      crispr_positive_min_adjusted_p=min_p(positives),
                      crispr_positive_references=";".join(sorted({t["Reference"] for t in positives})),
                      crispr_positive_direct_variant_overlap=any(t["variant_direct_overlap"] for t in positives),
                      gtex_prior_same_gene_pip=prior.get("gtex_same_gene_max_pip", ""),
                      gtex_prior_same_gene_tissues=prior.get("gtex_same_gene_tissues", ""),
                      coloc_tests=len(colocs), coloc_best_trait=best.get("trait", ""),
                      coloc_best_tissue=best.get("tissue", ""),
                      coloc_PP_H4=best.get("PP.H4", ""),
                      coloc_PP_H4_conservative=best.get("PP.H4_p12_1e-6", ""),
                      coloc_candidate_in_common=best.get("candidate_variant_in_common", ""),
                      coloc_top_shared_rsid=best.get("top_shared_rsid", ""),
                      coloc_provenance="EUR_CELL_2020 N408112; GTEx v8; August 28 coloc.abf")
        evidence.append(record)
        if positives or num(best.get("PP.H4")) >= .8:
            for method in methods[key]:
                selected_methods.append(dict(gene=gene, **method))
    write(root / "all_crispr_footprint_overlaps.tsv", overlap_rows)
    write(root / "evidence_pairs.tsv", evidence)
    write(root / "positive_or_coloc_supported_trait_results.tsv", selected_methods)
    summary = dict(current_variants=len(variants), k562_crispr_tests=len(crispr),
                   k562_valid_crispr_tests=sum(yes(t["ValidConnection"]) for t in crispr),
                   footprint_overlapping_variants=len({r["variant_key"] for r in overlap_rows}),
                   crispr_positive_pairs=sum("positive" in r["crispr_status"] for r in evidence),
                   both_crispr_positive_and_coloc_ge_08=sum("positive" in r["crispr_status"] and num(r["coloc_PP_H4"])>=.8 for r in evidence),
                   strict_both_with_candidate_top_and_conservative_ge_08=sum("positive" in r["crispr_status"] and num(r["coloc_PP_H4_conservative"])>=.8 and r["coloc_top_shared_rsid"]==r["variant"] for r in evidence),
                   coloc_scope="Existing 125 comparisons for seven prior variant-gene pairs; no new coloc run")
    (root / "summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(json.dumps(summary))
    for r in evidence:
        if "positive" in r["crispr_status"] or num(r["coloc_PP_H4"])>=.8:
            print(json.dumps({k:v for k,v in r.items() if k != "exact_tf_changes"}))


if __name__ == "__main__":
    main()
