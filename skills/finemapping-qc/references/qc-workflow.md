# Fine-mapping review details

## Regional selection from GWAS clumps

The MCH REGENIE GWAS-only branch in `hpc/mch_regenie_clump_finemap/clump_mch.py` in the research workspace provides a checked example. Identify the branch and verify its frozen command and manifests before reporting these settings for another trait or run.

1. **Select clumps.** PLINK uses harmonized chromosome-wide GWAS statistics and the native hg38 UKB 25K EUR genotype reference. The MCH command sets index P1 to 5e-8, secondary P2 to 0.01, clumping r² to 0.1, search radius to 1,000 kb and genotype missingness limit to 0.02. The index and reported SP2 members in the chromosome's PLINK output supply the coordinates for the next step.
2. **Construct regions.** Within each clump take the minimum and maximum positions across the index and reported members. Extend each end by 500,000 bp, with a lower bound of coordinate 1. A clump without secondary members uses its index position for both ends. Merge overlapping padded intervals on the same chromosome. Several clumps can yield one region. The region manifest reports the smallest-P SNP in the merged interval, so recover individual clump index IDs from the PLINK output.
3. **Restore regional variants and verify fit inputs.** The script selects every harmonized record between the inclusive region endpoints for the regional summary and extract list. At this point neither clump membership, the clumping P thresholds nor a minimum r² to the index restricts inclusion. Follow downstream QC and verify the final ordered SNP list against each model's signed LD matrix. Keep counts for the regional extract and the actual fitted variants separate. Check the deferred manifest for oversized regions.

For a membership question, consult the chromosome's `.clumped` file, final `regions.tsv` after dispatch, regional `summary.raw.tsv` / `variants.extract`, and final model input in that order. Report the evidence appropriate to the question: clump membership explains the interval, fitting establishes eligibility for a PIP, and model output establishes signal-specific credible-set membership. High-LD proxy selection during functional follow-up has its own named anchor and cutoff.

## Representation and LD

Use the [repository LD standard](../../../AGENTS.md#regional-fine-mapping-ld-standard) for the primary panel. Check that SuSiE, FINEMAP and RSparsePro within a region and branch use the same signed matrix, ordered variants and PLINK A1 orientation. Verify hashes or compare inputs directly, recording any differences in serialization. Report unverified inputs explicitly. Trace GCTB and S-LDSC LD independently.

For LD-only comparisons hold GWAS, window, SNPs and model settings constant. If another panel changes coverage, report exclusions, retained target and proxy coverage, and window changes. Label a restricted comparison as a separate sensitivity branch. A larger reference from the same cohort does not establish independent replication.

Verify hg38 REF against the stated FASTA. Record normalization/liftover provenance, including indels. Diagnose A/T and C/G ambiguity with available reference/frequency evidence; do not automatically impose blanket exclusions or MAF/INFO/MAC thresholds merely because an old pipeline used them. Any filter requires a scientific rationale, an exclusion ledger and a sensitivity branch where appropriate.

Check signed LD rather than substituting r-squared. Require consistent variant order between summary statistics, LD rows/columns and the tool input. Inspect finite entries, diagonal, symmetry and frequency concordance. Label sampled spectral checks as sampled; they do not certify the full matrix or validate the original genotypes. Near singularity and suspicious Z–LD patterns require investigation, not automatic ridge regularization.

For each diagnostic specify whether it evaluates representation, numerical stability, reference compatibility or scientific assumptions. Report frequency orientation and sample sizes; a large difference may have several sources. Do not imply a universal cutoff establishes correctness.

## Method-specific reporting

| Method | Record |
|---|---|
| FINEMAP | binary/config versions, causal-count cap, prior, search settings, fresh-process/seed handling, convergence, posterior mass at cap, evaluated configurations, warnings, target PIP, regional PIP differences, CS definition and membership |
| SuSiE | implementation/version, L, convergence, residual-variance settings, LD assumptions, credible-set coverage/purity and unresolved components |
| RSparsePro | branch and trigger, requested and fitted K, stopping history, fitted or fixed vare, convergence, effect group, score definition, reported set and membership |
| GCTB | version/model, chain settings, per-block diagnostics, convergence metrics such as available Gelman–Rubin R, PIP and failed/excluded blocks |

Choose numerical tolerances and screening thresholds for the particular analysis before inspecting its favorable outcomes. Record their rationale. Do not generalize the thresholds in a candidate-specific script to all future loci.

Independent searches should expose instability rather than select the most favorable PIP. State whether RNG seeds were controlled. Repeated configuration hashes or identical output copies are not independent evidence. Compare target PIP range, credible-set agreement and regional all-variant PIP differences across caps/references/QC branches. Increasing the causal-count cap alone does not solve LD–GWAS mismatch.

For one-method failures, preserve the failure even if another method passes. Cross-method agreement is supporting robustness, not independent biological validation. Comparing effects across GWAS requires known phenotype transformation and units.

## RSparsePro branches

1. Match the exact variant, trait, region and branch. Preserve the adaptive fit, including intermediate K, convergence and the rule that selected the final K. A reduction to K=1 can follow a converged fit. Check the history before assigning a failure reason.
2. Read each fixed-`vare` fit independently. Distinguish untested, failed, unconverged, converged nonmember and converged member. Preserve a reported score or membership even when the fit failed QC. Only count a branch as supporting membership when convergence and explicit membership are both confirmed. Keep missing values unknown.
3. Use the implementation's score definition. Do not relabel a score as a marginal PIP or infer membership from its magnitude. Preserve ties and same-group competitors. A change in K as well as `vare` limits attribution to either parameter alone.
4. Report fixed-only support as model sensitivity. Branches sharing data count as one method. For recovery rates show the trigger, eligible and tested denominators, converged subset, and number satisfying the stated rule. Exclude untested branches from negative counts.

For the historical K562 panel consult `reports/k562_210_rsparsepro_20261125/qc_summary.md`, `collection/all_branches.tsv` under that run and `scripts/classify_k562_210_rsparsepro_tiers.py`. The frozen v2 dual-fixed recovery requires both fixed fits to converge and report membership. Reproduce tiers only with their recorded rule version. Keep later S2b diagnostics alongside the frozen tier and original QC.

## Existing code and historical example

From the repository root, inspect `scripts/run_rs*_sensitivity.py` and `hpc/rs*_finemap_20261105/sensitivity_core.py`. Match the wrapper and core to their run manifest. Historical wrappers may fix a single target and model settings. Adapt explicitly for a new target; do not execute these as a generic runner without review.

The frozen example is `reports/TK1_TNPO1_direction_transcript_20261105/`: `finemap_summary.json`, `finemap_run_summary.tsv`, `finemap_pairwise_comparison.tsv`, `finemap_credible_sets.json`, and `finemap_representation_audit.json`. Keep the result tied to its original variant, trait and regional inputs. Use the source manifest to locate full HPC outputs.
