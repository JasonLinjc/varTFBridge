#!/usr/bin/env python3
"""Run coloc.abf-compatible GTEx colocalisation for K562 FOODIE candidates.

The script queries GTEx v8 regional cis-eQTL summary statistics from the
eQTL Catalogue, matches those variants to full blood-trait GWAS Z statistics,
and enumerates the coloc H0-H4 posterior probabilities. The implementation
follows the equations in the coloc R package (Wakefield approximate Bayes
factors and ``combine.abf``) with its default priors.

Run once without ``--gwas-long`` to fetch/cache GTEx data and create the rsID
list required from the HPC. Then supply the extracted long-form GWAS file to
complete the analysis.
"""

import argparse
import gzip
import io
import json
import math
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp


GTEX_COLUMNS = [
    "variant",
    "r2",
    "pvalue",
    "molecular_trait_object_id",
    "molecular_trait_id",
    "maf",
    "gene_id",
    "median_tpm",
    "beta",
    "se",
    "an",
    "ac",
    "chromosome",
    "position",
    "ref",
    "alt",
    "type",
    "rsid",
]

TRAIT_TO_GWAS = {
    "HC": "hct",
    "HLDRC": "hlr",
    "HLSRP": "hlr_p",
    "HP": "hgb",
    "IRF": "irf",
    "MCH": "mch",
    "MCHC": "mchc",
    "MCV": "mcv",
    "MSCV": "mscv",
    "RBC": "rbc",
    "RBCDW": "rdw_cv",
    "RC": "ret",
    "RP": "ret_p",
}

DEFAULT_TISSUES = [
    "Whole_Blood",
    "Spleen",
    "Cells_EBV-transformed_lymphocytes",
]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", required=True, type=Path)
    parser.add_argument("--gtex-manifest", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--gwas-long", type=Path)
    parser.add_argument("--tabix", default="tabix")
    parser.add_argument("--window-bp", type=int, default=200_000)
    parser.add_argument("--min-common-snps", type=int, default=50)
    parser.add_argument("--query-delay-seconds", type=float, default=2.0)
    parser.add_argument("--p1", type=float, default=1e-4)
    parser.add_argument("--p2", type=float, default=1e-4)
    parser.add_argument("--p12", type=float, default=1e-5)
    return parser.parse_args()


def split_traits(value):
    return [item for item in str(value).split(";") if item]


def split_tissues(value):
    if pd.isna(value) or not str(value).strip():
        return []
    return [item for item in str(value).split(";") if item]


def build_analysis_grid(candidates):
    rows = []
    for candidate in candidates.itertuples(index=False):
        tissues = set(DEFAULT_TISSUES)
        tissues.update(split_tissues(candidate.gtex_same_gene_tissues))
        for tissue in sorted(tissues):
            for trait in split_traits(candidate.traits):
                source = TRAIT_TO_GWAS.get(trait)
                if source is None:
                    continue
                rows.append(
                    {
                        "variant_id": candidate.variant_id,
                        "gene": candidate.TargetGene,
                        "gene_id": candidate.TargetGeneEnsemblID,
                        "chromosome": str(candidate.variant_chr).removeprefix("chr"),
                        "center": int(candidate.variant_start) + 1,
                        "tissue": tissue,
                        "trait": trait,
                        "gwas_trait": source,
                        "gwas_variant_pip": candidate.max_PIP,
                        "motif": candidate.priority_normalized_TF,
                        "motif_change": candidate.priority_TF_change,
                        "re2g_score": candidate.ENCODE_rE2G_Extended_Score,
                    }
                )
    return pd.DataFrame(rows).drop_duplicates().reset_index(drop=True)


def load_manifest(path):
    manifest = pd.read_csv(path, sep="\t")
    manifest = manifest[(manifest["study"] == "GTEx_V8") & (manifest["quant_method"] == "ge")]
    return manifest.set_index("qtl_group")["ftp_path"].to_dict()


def query_gtex(grid, manifest, args):
    cache_path = args.out_dir / "GTEx_v8_shortlist_regional_sumstats.tsv.gz"
    if cache_path.exists():
        return pd.read_csv(cache_path, sep="\t")

    query_cache = args.out_dir / "gtex_query_cache"
    query_cache.mkdir(parents=True, exist_ok=True)
    frames = []
    loci = grid[
        ["variant_id", "chromosome", "center", "tissue", "gene_id"]
    ].drop_duplicates()
    for (variant_id, chromosome, center, tissue), group in loci.groupby(
        ["variant_id", "chromosome", "center", "tissue"], sort=True
    ):
        if tissue not in manifest:
            continue
        query_path = query_cache / f"{variant_id}__{tissue}.tsv.gz"
        if query_path.exists():
            frame = pd.read_csv(query_path, sep="\t")
            if not frame.empty:
                frames.append(frame)
            continue
        url = manifest[tissue].replace("ftp://ftp.ebi.ac.uk", "https://ftp.ebi.ac.uk")
        start = max(1, int(center) - args.window_bp)
        end = int(center) + args.window_bp
        command = [args.tabix, url, f"{chromosome}:{start}-{end}"]
        completed = subprocess.run(command, capture_output=True, text=True, check=False)
        if completed.returncode != 0:
            raise RuntimeError(
                f"tabix failed for {variant_id}/{tissue}: {completed.stderr.strip()}"
            )
        if not completed.stdout.strip():
            pd.DataFrame(
                columns=["candidate_variant_id", "tissue"] + GTEX_COLUMNS
            ).to_csv(query_path, sep="\t", index=False, compression="gzip")
            time.sleep(args.query_delay_seconds)
            continue
        frame = pd.read_csv(
            io.StringIO(completed.stdout),
            sep="\t",
            names=GTEX_COLUMNS,
            header=None,
        )
        genes = set(group["gene_id"])
        frame = frame[frame["gene_id"].isin(genes)].copy()
        if not frame.empty:
            frame.insert(0, "candidate_variant_id", variant_id)
            frame.insert(1, "tissue", tissue)
            frames.append(frame)
        else:
            frame = pd.DataFrame(
                columns=["candidate_variant_id", "tissue"] + GTEX_COLUMNS
            )
        frame.to_csv(query_path, sep="\t", index=False, compression="gzip")
        print(
            f"Cached {variant_id} / {tissue}: {len(frame):,} gene-specific rows",
            flush=True,
        )
        time.sleep(args.query_delay_seconds)

    if frames:
        result = pd.concat(frames, ignore_index=True)
        result = result.drop_duplicates(
            ["candidate_variant_id", "tissue", "gene_id", "variant"]
        )
    else:
        result = pd.DataFrame(columns=["candidate_variant_id", "tissue"] + GTEX_COLUMNS)
    result.to_csv(cache_path, sep="\t", index=False, compression="gzip")
    return result


def write_needed_rsids(gtex, output):
    values = sorted(
        {
            str(value)
            for value in gtex["rsid"].dropna()
            if str(value).startswith("rs")
        }
    )
    output.write_text("\n".join(values) + "\n")
    return len(values)


def estimate_sdy(varbeta, maf, sample_size):
    one_over = 1.0 / np.asarray(varbeta, dtype=float)
    nvx = 2.0 * np.asarray(sample_size, dtype=float) * np.asarray(maf, dtype=float) * (
        1.0 - np.asarray(maf, dtype=float)
    )
    coefficient = np.sum(one_over * nvx) / np.sum(one_over**2)
    if not np.isfinite(coefficient) or coefficient <= 0:
        return np.nan
    return math.sqrt(coefficient)


def log_abf(z, variance, sd_y=1.0):
    prior_variance = (0.15 * sd_y) ** 2
    shrinkage = prior_variance / (prior_variance + variance)
    return 0.5 * (np.log1p(-shrinkage) + shrinkage * np.square(z))


def logdiff(log_x, log_y):
    if log_y >= log_x:
        return -np.inf
    return log_x + math.log1p(-math.exp(log_y - log_x))


def combine_abf(l1, l2, p1, p2, p12):
    combined = l1 + l2
    log_h = np.array(
        [
            0.0,
            math.log(p1) + logsumexp(l1),
            math.log(p2) + logsumexp(l2),
            math.log(p1)
            + math.log(p2)
            + logdiff(logsumexp(l1) + logsumexp(l2), logsumexp(combined)),
            math.log(p12) + logsumexp(combined),
        ]
    )
    posterior = np.exp(log_h - logsumexp(log_h))
    snp_h4 = np.exp(combined - logsumexp(combined))
    return posterior, snp_h4


def classify_result(row):
    if row["status"] != "tested":
        return row["status"]
    if row["PP.H4"] >= 0.8:
        return "strong_colocalisation"
    if row["PP.H4"] >= 0.5:
        return "moderate_colocalisation"
    if row["PP.H3"] >= 0.8:
        return "distinct_association_signals"
    if row["PP.H1"] + row["PP.H2"] >= 0.8:
        return "association_in_one_trait_only"
    return "inconclusive"


def coloc_one(eqtl, gwas, candidate, args):
    eqtl = eqtl.copy()
    eqtl = eqtl[
        eqtl["rsid"].astype(str).str.startswith("rs")
        & eqtl["beta"].notna()
        & eqtl["se"].gt(0)
        & eqtl["maf"].between(0, 0.5, inclusive="neither")
    ]
    eqtl = eqtl.drop_duplicates(["variant"])
    duplicated_rsid = eqtl.groupby("rsid")["variant"].nunique()
    eqtl = eqtl[~eqtl["rsid"].isin(duplicated_rsid[duplicated_rsid > 1].index)]

    subset = gwas[gwas["trait"] == candidate.gwas_trait].copy()
    subset = subset.rename(columns={"trait": "gwas_trait"})
    merged = eqtl.merge(subset, left_on="rsid", right_on="SNP", how="inner")
    if not merged.empty:
        allele_match = merged.apply(
            lambda row: {str(row["ref"]).upper(), str(row["alt"]).upper()}
            == {str(row["A1"]).upper(), str(row["A2"]).upper()},
            axis=1,
        )
        merged = merged[allele_match].copy()

    base = {
        "variant_id": candidate.variant_id,
        "gene": candidate.gene,
        "gene_id": candidate.gene_id,
        "tissue": candidate.tissue,
        "trait": candidate.trait,
        "gwas_trait": candidate.gwas_trait,
        "chromosome": candidate.chromosome,
        "region_start": max(1, candidate.center - args.window_bp),
        "region_end": candidate.center + args.window_bp,
        "n_eqtl_variants": len(eqtl),
        "n_common_snps": len(merged),
        "PP.H0": np.nan,
        "PP.H1": np.nan,
        "PP.H2": np.nan,
        "PP.H3": np.nan,
        "PP.H4": np.nan,
        "PP.H4_p12_1e-6": np.nan,
        "PP.H4_p12_1e-4": np.nan,
        "PP.H4_over_H3_H4": np.nan,
        "top_shared_variant": "",
        "top_shared_rsid": "",
        "top_shared_SNP.PP.H4": np.nan,
        "candidate_SNP.PP.H4": np.nan,
        "candidate_eqtl_pvalue": np.nan,
        "candidate_eqtl_beta": np.nan,
        "candidate_gwas_z": np.nan,
        "candidate_variant_in_common": False,
        "candidate_variant_is_top_shared": False,
        "eqtl_sdY_estimate": np.nan,
        "status": "tested",
    }
    if len(merged) < args.min_common_snps:
        base["status"] = "insufficient_common_snps"
        return base, pd.DataFrame()

    eqtl_variance = np.square(merged["se"].to_numpy(float))
    eqtl_n = merged["an"].to_numpy(float) / 2.0
    eqtl_sdy = estimate_sdy(eqtl_variance, merged["maf"], eqtl_n)
    if not np.isfinite(eqtl_sdy):
        base["status"] = "invalid_eqtl_sdY"
        return base, pd.DataFrame()

    eqtl_z = merged["beta"].to_numpy(float) / merged["se"].to_numpy(float)
    l1 = log_abf(eqtl_z, eqtl_variance, eqtl_sdy)
    gwas_maf = merged["maf"].to_numpy(float)
    gwas_n = merged["N"].to_numpy(float)
    gwas_variance = 1.0 / (2.0 * gwas_n * gwas_maf * (1.0 - gwas_maf))
    l2 = log_abf(merged["Z"].to_numpy(float), gwas_variance, 1.0)
    posterior, snp_h4 = combine_abf(l1, l2, args.p1, args.p2, args.p12)
    posterior_conservative, _ = combine_abf(l1, l2, args.p1, args.p2, 1e-6)
    posterior_permissive, _ = combine_abf(l1, l2, args.p1, args.p2, 1e-4)

    merged["eqtl_lABF"] = l1
    merged["gwas_lABF"] = l2
    merged["SNP.PP.H4"] = snp_h4
    top = merged.iloc[int(np.argmax(snp_h4))]
    candidate_rows = merged[merged["rsid"] == candidate.variant_id]
    base.update(
        {
            "PP.H0": posterior[0],
            "PP.H1": posterior[1],
            "PP.H2": posterior[2],
            "PP.H3": posterior[3],
            "PP.H4": posterior[4],
            "PP.H4_p12_1e-6": posterior_conservative[4],
            "PP.H4_p12_1e-4": posterior_permissive[4],
            "PP.H4_over_H3_H4": posterior[4] / (posterior[3] + posterior[4]),
            "top_shared_variant": top["variant"],
            "top_shared_rsid": top["rsid"],
            "top_shared_SNP.PP.H4": top["SNP.PP.H4"],
            "eqtl_sdY_estimate": eqtl_sdy,
            "candidate_variant_in_common": not candidate_rows.empty,
            "candidate_variant_is_top_shared": top["rsid"] == candidate.variant_id,
        }
    )
    if not candidate_rows.empty:
        row = candidate_rows.sort_values("SNP.PP.H4", ascending=False).iloc[0]
        base.update(
            {
                "candidate_SNP.PP.H4": row["SNP.PP.H4"],
                "candidate_eqtl_pvalue": row["pvalue"],
                "candidate_eqtl_beta": row["beta"],
                "candidate_gwas_z": row["Z"],
            }
        )
    detail_columns = [
        "variant_id",
        "variant",
        "rsid",
        "position",
        "ref",
        "alt",
        "maf",
        "pvalue",
        "beta",
        "se",
        "Z",
        "N",
        "eqtl_lABF",
        "gwas_lABF",
        "SNP.PP.H4",
    ]
    merged.insert(0, "variant_id", candidate.variant_id)
    merged.insert(1, "gene", candidate.gene)
    merged.insert(3, "trait", candidate.trait)
    detail_columns = ["variant_id", "gene", "tissue", "trait"] + detail_columns[1:]
    return base, merged[detail_columns]


def write_report(path, results, grid, gtex, args):
    tested = results[results["status"] == "tested"]
    strong = tested[tested["PP.H4"] >= 0.8]
    moderate = tested[(tested["PP.H4"] >= 0.5) & (tested["PP.H4"] < 0.8)]
    conservative_strong = tested[tested["PP.H4_p12_1e-6"] >= 0.8]
    top = tested.sort_values("PP.H4", ascending=False).head(20)
    candidate_best = tested.loc[
        tested.groupby(["variant_id", "gene"])["PP.H4"].idxmax()
    ].sort_values("PP.H4", ascending=False)
    lines = [
        "# GTEx v8 colocalisation for K562 FOODIE candidates",
        "",
        "## Outcome",
        "",
        (
            f"The analysis attempted {len(grid):,} candidate gene × GTEx tissue × blood-trait "
            f"comparisons. {len(tested):,} had at least {args.min_common_snps} allele-matched "
            f"variants and were tested; {len(strong):,} had PP.H4 ≥ 0.8 and {len(moderate):,} "
            f"had 0.5 ≤ PP.H4 < 0.8. At the conservative p12 = 1e-6, "
            f"{len(conservative_strong):,} remained at PP.H4 ≥ 0.8."
        ),
        "",
        "## Best result per candidate gene",
        "",
        "| Variant | Gene | Best tissue/trait | PP.H4 | PP.H4 at p12=1e-6 | Top shared SNP | Candidate SNP tested? | Interpretation |",
        "|---|---|---|---:|---:|---|---|---|",
    ]
    for _, row in candidate_best.iterrows():
        if row["PP.H4"] >= 0.8 and row["candidate_variant_is_top_shared"]:
            meaning = "variant-specific colocalisation"
        elif row["PP.H4"] >= 0.8:
            meaning = "locus-to-gene support; another SNP is top"
        else:
            meaning = row["interpretation"].replace("_", " ")
        lines.append(
            f"| {row['variant_id']} | {row['gene']} | {row['tissue'].replace('_', ' ')} / {row['trait']} | "
            f"{row['PP.H4']:.3f} | {row['PP.H4_p12_1e-6']:.3f} | {row['top_shared_rsid']} | "
            f"{'yes' if row['candidate_variant_in_common'] else 'no'} | {meaning} |"
        )
    lines.extend(
        [
            "",
            "## Highest PP.H4 comparisons",
            "",
        "| Variant | Gene | GTEx tissue | Blood trait | SNPs | PP.H3 | PP.H4 | H4/(H3+H4) | Top shared variant | Interpretation |",
        "|---|---|---|---|---:|---:|---:|---:|---|---|",
        ]
    )
    for _, row in top.iterrows():
        lines.append(
            f"| {row['variant_id']} | {row['gene']} | {row['tissue'].replace('_', ' ')} | "
            f"{row['trait']} | {row['n_common_snps']} | {row['PP.H3']:.3f} | "
            f"{row['PP.H4']:.3f} | {row['PP.H4_over_H3_H4']:.3f} | "
            f"{row['top_shared_rsid']} | {row['interpretation'].replace('_', ' ')} |"
        )
    lines.extend(
        [
            "",
            "## Method",
            "",
            f"- Region: ±{args.window_bp // 1000} kb around each candidate variant (GRCh38).",
            "- eQTL data: GTEx v8 full regional beta, SE and MAF from the eQTL Catalogue.",
            "- GWAS data: full corrected EUR_CELL_2020 blood-trait Z statistics, N = 408,112.",
            "- Matching: rsID plus exact unordered REF/ALT allele pair; duplicated multiallelic rsIDs are removed.",
            f"- coloc priors: p1={args.p1:g}, p2={args.p2:g}, p12={args.p12:g}.",
            "- Prior sensitivity additionally recomputes PP.H4 at p12 = 1e-6 and 1e-4.",
            "- H4 is a shared causal variant; H3 means both traits associate but favor distinct causal variants.",
            "- `H4/(H3+H4)` is conditional evidence for sharing when both traits are associated and should not replace PP.H4.",
            "",
            "## Caveats",
            "",
            "- This is coloc.abf under the single-causal-variant-per-trait assumption. SuSiE-coloc would require ancestry-matched regional LD and per-signal eQTL/GWAS statistics.",
            "- GTEx tissues are bulk tissues and none is equivalent to K562 erythroid cells. Whole Blood can dilute lineage-specific effects; EBV-transformed lymphocytes are not erythroid.",
            "- The GWAS input provides Z rather than beta/SE, so GWAS Bayes factors use coloc's quantitative-trait p-value/MAF/N approximation. GTEx uses measured beta/SE.",
            "- A low PP.H4 can reflect lack of association or power in GTEx, not proof that the rE2G link is false.",
            "",
            "## Files",
            "",
            "- `coloc_results_all.csv`: one row per candidate/tissue/trait comparison.",
            "- `coloc_shared_variant_details.csv.gz`: SNP-level posterior contributions for tested comparisons.",
            "- `experimental_shortlist_with_coloc.csv`: prior CRISPR/GTEx shortlist plus each gene's best coloc result.",
            "- `GTEx_v8_shortlist_regional_sumstats.tsv.gz`: cached queried GTEx inputs.",
            "- `needed_gwas_rsids.txt`: rsIDs requested from the full GWAS summary statistics.",
        ]
    )
    path.write_text("\n".join(lines) + "\n")


def main():
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    candidates = pd.read_csv(args.candidates)
    grid = build_analysis_grid(candidates)
    grid.to_csv(args.out_dir / "coloc_analysis_grid.csv", index=False)
    manifest = load_manifest(args.gtex_manifest)
    gtex = query_gtex(grid, manifest, args)
    needed_path = args.out_dir / "needed_gwas_rsids.txt"
    needed_count = write_needed_rsids(gtex, needed_path)
    required_traits = sorted(grid["gwas_trait"].unique())
    (args.out_dir / "needed_gwas_traits.txt").write_text(
        "\n".join(required_traits) + "\n"
    )

    if args.gwas_long is None:
        print(
            json.dumps(
                {
                    "analysis_grid_rows": len(grid),
                    "gtex_rows": len(gtex),
                    "needed_rsids": needed_count,
                    "needed_gwas_traits": required_traits,
                    "next_step": "Extract full GWAS Z statistics, then rerun with --gwas-long.",
                },
                indent=2,
            )
        )
        return

    gwas = pd.read_csv(args.gwas_long, sep="\t")
    summary_rows = []
    detail_frames = []
    for candidate in grid.itertuples(index=False):
        eqtl = gtex[
            (gtex["candidate_variant_id"] == candidate.variant_id)
            & (gtex["tissue"] == candidate.tissue)
            & (gtex["gene_id"] == candidate.gene_id)
        ]
        summary, details = coloc_one(eqtl, gwas, candidate, args)
        summary_rows.append(summary)
        if not details.empty:
            detail_frames.append(details)
    results = pd.DataFrame(summary_rows)
    results["interpretation"] = results.apply(classify_result, axis=1)
    results = results.sort_values(
        ["PP.H4", "PP.H4_over_H3_H4"], ascending=[False, False], na_position="last"
    )
    results.to_csv(args.out_dir / "coloc_results_all.csv", index=False)
    best = results.loc[
        results.groupby(["variant_id", "gene"])["PP.H4"].idxmax()
    ].copy()
    best = best[
        [
            "variant_id",
            "gene",
            "tissue",
            "trait",
            "n_common_snps",
            "PP.H3",
            "PP.H4",
            "PP.H4_p12_1e-6",
            "PP.H4_p12_1e-4",
            "PP.H4_over_H3_H4",
            "top_shared_rsid",
            "top_shared_SNP.PP.H4",
            "candidate_variant_in_common",
            "candidate_variant_is_top_shared",
            "candidate_SNP.PP.H4",
            "interpretation",
        ]
    ].rename(columns={"gene": "TargetGene"})
    best = best.rename(
        columns={column: f"coloc_{column}" for column in best.columns if column not in {"variant_id", "TargetGene"}}
    )
    integrated = candidates.merge(
        best, on=["variant_id", "TargetGene"], how="left", validate="one_to_one"
    )
    integrated.to_csv(
        args.out_dir / "experimental_shortlist_with_coloc.csv", index=False
    )
    if detail_frames:
        details = pd.concat(detail_frames, ignore_index=True)
    else:
        details = pd.DataFrame()
    details.to_csv(
        args.out_dir / "coloc_shared_variant_details.csv.gz",
        index=False,
        compression="gzip",
    )
    write_report(args.out_dir / "report.md", results, grid, gtex, args)
    summary = {
        "analysis_grid_rows": len(grid),
        "tested_comparisons": int((results["status"] == "tested").sum()),
        "strong_colocalisations_PP4_ge_0.8": int((results["PP.H4"] >= 0.8).sum()),
        "moderate_colocalisations_0.5_le_PP4_lt_0.8": int(
            ((results["PP.H4"] >= 0.5) & (results["PP.H4"] < 0.8)).sum()
        ),
        "strong_colocalisations_at_p12_1e-6": int(
            (results["PP.H4_p12_1e-6"] >= 0.8).sum()
        ),
        "gtex_regional_rows": len(gtex),
        "needed_rsids": needed_count,
        "gwas_rows": len(gwas),
        "priors": {"p1": args.p1, "p2": args.p2, "p12": args.p12},
        "window_bp": args.window_bp,
        "min_common_snps": args.min_common_snps,
    }
    (args.out_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
