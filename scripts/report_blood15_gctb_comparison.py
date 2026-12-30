#!/usr/bin/env python3
"""Summarize the local, allele-checked old/new genome-wide GCTB comparison."""

import io
import json
from pathlib import Path

import pandas as pd

from compare_blood15_gctb_runs import TRAITS


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/blood15_gctb_old_new_20260908"
PANEL = ROOT / "results/K562_new_FOODIE_finemap/integrated_experimental_prioritization/K562_variant_gene_trait_mechanistic_hypotheses.tsv"


def md_table(headers, rows):
    return "\n".join(["| " + " | ".join(headers) + " |",
                      "| " + " | ".join(["---"] * len(headers)) + " |"] +
                     ["| " + " | ".join(str(v) for v in row) + " |" for row in rows])


def main():
    data = [json.loads((OUT / f"{old}__{new}.json").read_text()) for old, new in TRAITS.items()]
    df = pd.DataFrame(data)
    assert len(df) == 15 and df.old_label.nunique() == 15
    assert (df.shared_snps + df.old_only_snps == df.old_rows).all()
    assert (df.shared_snps + df.new_only_snps == df.new_rows).all()
    assert (df.same_alleles + df.swapped_alleles + df.allele_mismatch == df.shared_snps).all()
    assert (df.both_ge_0_9_sign_agree <= df.both_ge_0_9_sign_n).all()
    metadata = json.loads((OUT / "new_run_metadata.json").read_text())
    qc_rows = []
    for old, trait in TRAITS.items():
        old_lcs = ROOT / "data/GWFM_erythroids/lcs" / f"{old}.lcs"
        lines = [line.split() for line in old_lcs.read_text().splitlines()[1:]] if old_lcs.exists() else None
        lcsres = {line.split(":")[0].strip(): float(line.split(":")[1])
                  for line in metadata[f"results/{trait}.lcsRes"].splitlines()}
        parameters = pd.read_csv(io.StringIO(metadata[f"results/{trait}.parRes"]), sep=r"\s+")
        sourceqc = json.loads(metadata[f"qc/{trait}.json"])
        qc_rows.append({"old_label": old, "new_trait": trait,
                        "old_local_credible_sets": len(lines) if lines is not None else None,
                        "old_singleton_sets": sum(row[1] == "1" for row in lines) if lines is not None else None,
                        "new_local_credible_sets": int(lcsres["Number of 1-SNP credible sets"] + lcsres["Number of multi-SNP credible sets"]),
                        "new_singleton_sets": int(lcsres["Number of 1-SNP credible sets"]),
                        "new_mean_cs_size": lcsres["Average credible set size"],
                        "new_hsq": float(parameters.loc[parameters.Parameter == "hsq", "Mean"].iloc[0]),
                        "new_parameter_max_rhat": float(parameters.GelmanRubin_R.max()),
                        "new_input_variants": sourceqc["counts"]["retained"],
                        "new_analysis_n": sourceqc["analysis_n"]})
    qc = pd.DataFrame(qc_rows)
    df = df.merge(qc, on=["old_label", "new_trait"], validate="one_to_one")
    for c in [0.1, 0.5, 0.9, 0.95]:
        a, b, both = df[f"shared_old_ge_{c}"], df[f"shared_new_ge_{c}"], df[f"both_ge_{c}"]
        df[f"shared_universe_jaccard_ge_{c}"] = both / (a+b-both)
        df[f"shared_universe_old_retained_ge_{c}"] = both / a
        df[f"shared_universe_new_confirmed_ge_{c}"] = both / b
    df.to_csv(OUT / "trait_comparison.tsv", sep="\t", index=False)
    cand = pd.concat([pd.read_csv(OUT / f"{a}__{b}.candidates.tsv", sep="\t") for a, b in TRAITS.items()], ignore_index=True)
    assert len(cand) == 195 and not cand.duplicated(["old_label", "snp"]).any()
    cand.to_csv(OUT / "candidate_comparison.tsv", sep="\t", index=False)
    panel = pd.read_csv(PANEL, sep="\t")
    selected = panel.merge(cand, left_on=["variant_id", "top_trait"], right_on=["snp", "old_label"], validate="one_to_one")
    assert len(selected) == 13
    best = cand.loc[cand.groupby("snp").new_pip.idxmax(), ["snp", "new_trait", "new_pip"]]
    best.columns = ["snp", "new_best_trait", "new_best_pip"]
    selected = selected.merge(best, on="snp", validate="one_to_one")
    selected["mapping_status"] = selected.top_trait.map(lambda x: "provisional" if x in {"HC", "HP", "LP"} else "matched_label")
    selected["palindromic_alleles_excluded_before_imputation"] = [set([a, b]) in [set("AT"), set("CG")] for a, b in zip(selected.old_a1, selected.old_a2)]
    selected.to_csv(OUT / "original_13_candidate_summary.tsv", sep="\t", index=False)
    union = pd.concat([pd.read_csv(OUT / f"{a}__{b}.high_pip_union.tsv", sep="\t") for a, b in TRAITS.items()], ignore_index=True)
    union.sort_values("delta_pip", ascending=False).to_csv(OUT / "high_pip_union_all_traits.tsv", sep="\t", index=False)
    confirmed = union.loc[(union.old_pip >= .9) & (union.new_pip >= .9)]
    nominal = df.loc[~df.old_label.isin(["HC", "HP", "LP"])]
    rows = []
    for r in df.to_dict("records"):
        label = r["old_label"] + ("*" if r["mapping_status"] == "provisional" else "")
        rows.append([label, f'{r["old_pip_ge_0.9"]:,}', f'{r["new_pip_ge_0.9"]:,}',
                     f'{r["both_ge_0.9"]:,}', f'{r["pip_pearson_all_shared"]:.3f}',
                     f'{r["shared_universe_jaccard_ge_0.9"]:.1%}'])
    candidates_table = []
    for r in selected.to_dict("records"):
        candidates_table.append([r["variant_id"], r["gene_hypothesis"], r["top_trait"],
                                 f'{r["old_pip"]:.4g}', f'{r["new_pip"]:.4g}',
                                 f'{r["new_best_trait"]} ({r["new_best_pip"]:.4g})'])
    lcs_rows = [[r["old_label"], "unavailable" if pd.isna(r["old_local_credible_sets"]) else int(r["old_local_credible_sets"]),
                 r["new_local_credible_sets"], r["new_mean_cs_size"], r["new_skeptical_n"],
                 r["new_pip_ge_0.9_rhat_gt_1_2"], f'{r["new_parameter_max_rhat"]:.4f}'] for r in df.to_dict("records")]
    report = f"""# Old versus new 15-trait GCTB results

Compared 8 September 2026. This is a whole-genome comparison, not restricted to FOODIE footprints or the original 13 candidates. Original inputs/results were not modified; no candidate panel was uploaded to HPC.

## Main findings

- New run: **15/15 completed**, each with **{int(df.new_rows.iloc[0]):,} SNPs**. Each old file has **{int(df.old_rows.iloc[0]):,} rows**. Exact Index/SNP-name checks and allele checks cover every shared row; {int(df.allele_mismatch.sum()):,} allele mismatches and {int(df.swapped_alleles.sum()):,} swaps were found.
- Across the nominal 15 trait pairings, **{int(df['old_pip_ge_0.9'].sum()):,} old** versus **{int(df['new_pip_ge_0.9'].sum()):,} new** SNP–trait pairs have PIP ≥ 0.9; **{int(df['both_ge_0.9'].sum()):,} pairs** meet that threshold in both. These are *SNP–trait pairs*, not independent loci or unique variants; the overlap contains {confirmed.snp.nunique():,} unique variants.
- For the 12 pairings excluding provisional HC/HP/LP mappings: {int(nominal['old_pip_ge_0.9'].sum()):,} old, {int(nominal['new_pip_ge_0.9'].sum()):,} new and {int(nominal['both_ge_0.9'].sum()):,} shared high-PIP pairs.
- Genome-wide PIP Pearson correlations range from {df.pip_pearson_all_shared.min():.3f} to {df.pip_pearson_all_shared.max():.3f}. This shows partial reproducibility, not interchangeability. Across both-high-PIP pairs, {int(df.both_ge_0_9_sign_agree.sum()):,}/{int(df.both_ge_0_9_sign_n.sum()):,} posterior effect signs agree after exact allele checks (nominal mappings).

## Genome-wide high-PIP comparison

Thresholds are inclusive. Old/new columns count all reported SNPs. Shared counts and Jaccard use the common analyzed SNP universe; missing rows are not assigned PIP zero.

{md_table(["Old label", "Old PIP ≥ .9", "New PIP ≥ .9", "Both ≥ .9", "All-shared PIP r", "Shared-universe Jaccard"], rows)}

*HC→hemoglobin and HP→hematocrit are provisional: repository metadata conflict. LP→lymphocyte percentage agrees with the candidate panel but conflicts with the old README's “Low peroxidase” description; source phenotype coding needs verification. These three pairings must not be treated as validated phenotype matches.*

## Original 13 candidates

Old/new PIPs below use the panel's originally selected trait, not whichever new trait produces the strongest result. The final column separately gives the maximum new PIP across 15 traits; that is an exploratory, correlated-trait selection, not independent validation. Gene labels remain hypotheses from the existing panel.

{md_table(["Variant", "Gene hypothesis", "Original trait", "Old PIP", "New same-trait PIP", "Best new trait (PIP)"], candidates_table)}

For rs2720659, the old HC phenotype is unresolved; the full candidate table also contains the new hematocrit result. rs118072619's LP comparison is likewise provisional. In particular, rs79548834's MCH PIP changes from 0.714205 to 0.184405. This weakens the statistical prioritization under the new run, but does not establish absence of regulatory function.

The clearest stable high-PIP candidates are rs144204502 (TK1 hypothesis) and rs4332427 (ARHGAP21/PRTFDC1 hypotheses). The MYC-region candidate rs2720659 also has strong new support in both hemoglobin (0.932047) and hematocrit (0.980993), although the old HC label cannot yet establish an exact same-phenotype comparison. Major decreases include rs187500777, rs34819705 and rs140674337. The latter's new MCH result also has R-hat=1.35536 and warrants a convergence flag. Retain these contrasts for framework assessment rather than silently replacing the original panel with newly selected winners.

Candidate posterior effects, effect alleles, R-hat flags and skeptical-SNP flags are preserved in `original_13_candidate_summary.tsv` and the full 195-row `candidate_comparison.tsv`. `A1Effect` is the GCTB posterior effect, **not the marginal GWAS beta**. Original trait units/transformations are unverified; do not interpret changes in absolute effect size as disease severity or compare them directly with the Marini variant.

## Credible sets and convergence

New local credible-set summaries use PIP=0.9 and PEP=0.7. Old counts are computed from the existing `.lcs` files; old LP/Lymphocyte `.lcs` files are unavailable locally, not zero. These set counts are distinct from counts of individual high-PIP SNPs. R-hat >1.2 is reported as a diagnostic flag, not proof of validity below that cutoff.

{md_table(["Trait", "Old local CS", "New local CS", "New mean CS size", "New skeptical SNPs", "New PIP≥.9 with R>1.2", "Max parameter R"], lcs_rows)}

New run-level parameter R-hat maxima are {df.new_parameter_max_rhat.min():.4f}–{df.new_parameter_max_rhat.max():.4f}, but SNP-level flags remain. The supplied `.parRes` files also contain `-nan` SD values for `NumSnp1`; these are retained as an output QC caveat rather than silently repaired. New skeptical counts total {int(df.new_skeptical_n.sum()):,} SNP–trait flags. GCTB logs state that skeptical SNP posterior effects are set to zero. High-PIP counts with finite R≤1.2 and no skeptical flag are provided separately in the detailed table. This diagnostic screen is not an external calibration of posterior probabilities.

Each new result has 7,418 SNPs with Position=0 inherited from unmapped reference entries. They can be compared by SNP ID, but must be excluded or remapped before hg38 coordinate-based FOODIE/TF annotation. Whole-genome counts here include those reported entries; do not equate them with coordinate-ready counts.

## Why the runs differ

1. **GWAS inputs differ.** The old project README describes REGENIE inputs, lifted from hg38 to hg19. The new analysis uses EUR_CELL_2020 BOLT-format inputs, with analysis N=408112. The old effective sample sizes, phenotype transformations and exact cohort overlap have not been independently recovered. This is a cross-input sensitivity comparison, not independent-cohort replication or an isolated hg19/hg38 benchmark.
2. **SNP coverage differs.** The new outputs contain 66,392 fewer SNPs than the full reference. The new log reports 963 rather than 964 LD blocks. A full scan of the compact MCH Index column confirms the sole absent interval as one-based result indices 5,018,026–5,084,417, matching chr6 reference block 360 (zero-based reference indices 5,018,025–5,084,416). Reference endpoints are chr6:25,684,359–32,714,813 in hg38 (hg19:25,684,587–32,682,590). For example, old high-PIP MCH variants rs1800730 and rs1264457 are absent, not PIP-zero. Missing variants must not be labelled low PIP. Matched-universe counts in the detailed table remove this denominator difference.
3. **Mixture-model selection differs.** Old tables contain five mixture columns except Lymphocyte (two); all 15 new parameter summaries have four components. New MCH logs select four automatically after testing two to five components. This was automatic model selection, not a manually fixed like-for-like prior comparison.
4. **Reference terminology matters.** New GCTB uses the official UKB **10K** eigen LD bundle with hg38 coordinates/gene mapping and inherited SNP-ID-keyed annotations. It does **not** use the UKB 25K PLINK reference used by the project's SuSiE/FINEMAP jobs. Annotation tracks were not recomputed in hg38. Identical SNP/allele identifiers do not by themselves prove identical historical LD matrices or settings.
5. **Input filtering and imputation matter.** The new preparation removes ambiguous A/T and C/G variants, low-MAF variants (≤1%), INFO≤0.9, non-SNV records and duplicate IDs before summary imputation. Some reported SNP PIPs therefore depend on imputed rather than directly supplied summary statistics. The 13-candidate table marks palindromic allele pairs known to be excluded by that preparation rule; directly supplied versus imputed status for other individual candidates has not been audited here.

## Interpretation for varTFBridge

Retain old and new PIPs as separate evidence columns. Candidates supported strongly in both runs are more stable priorities; large decreases identify sensitivity that should be investigated before presenting a clean association→variant→TF→gene chain. Do not average PIPs from correlated runs or call a lower PIP proof of no function. The existing SuSiE/FINEMAP comparison can add method sensitivity, but its different LD reference must remain explicit. These results do not yet validate the whole statistical/AI/FOODIE framework.

## Reproducibility and files

- Old full tables: `data/GWFM_erythroids/snpRes_hg38/*.snpRes`.
- New full tables: `cluster.invalid:{next(iter(data))['new_source'].rsplit('/',1)[0]}/*.snpRes`.
- Compact whole-genome downloads: `results/blood15_gctb_old_new_20260908/new_compact/` (lossless selected text columns, not footprint-filtered).
- `trait_comparison.tsv`: all thresholds, common-universe overlap, correlations, coverage and QC.
- `original_13_candidate_summary.tsv`: original-trait comparison plus best new trait.
- `candidate_comparison.tsv`: 13 variants × 15 traits, with alleles and posterior effects.
- `high_pip_union_all_traits.tsv`: every variant with PIP≥0.1 in either run, including absent rows.
- `new_run_metadata.json`: preserved source QC and parameter/credible-set summaries.

Commands (from repository root):

```bash
python scripts/compare_blood15_gctb_runs.py fetch
python scripts/compare_blood15_gctb_runs.py metadata
python scripts/compare_blood15_gctb_runs.py compare
python scripts/report_blood15_gctb_comparison.py
python scripts/test_compare_blood15_gctb_runs.py
```

The comparison uses inclusive thresholds, exact SNP-name validation at matched reference indices, explicit missingness and same/swapped allele checks. Pearson correlation of average ranks supplies Spearman without an additional SciPy dependency. The high-PIP-union correlations are selection-conditioned and should not be compared directly with genome-wide correlations. Sources remain unchanged; only comparison artifacts are new.
"""
    path = ROOT / "reports/blood15_gctb_old_vs_new_20260908.md"
    path.write_text(report)
    print(path)
    print(df[["old_label", "old_pip_ge_0.9", "new_pip_ge_0.9", "both_ge_0.9", "pip_pearson_all_shared"]].to_string(index=False))
    print(selected[["variant_id", "top_trait", "old_pip", "new_pip", "new_best_trait", "new_best_pip"]].to_string(index=False))


if __name__ == "__main__":
    main()
