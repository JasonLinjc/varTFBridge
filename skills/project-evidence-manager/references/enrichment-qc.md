# FOODIE enrichment QC

First identify the estimand, cell and annotation version, genomic unit, background, exclusions, tested family and correction. Check the actual trait list against the manifest. Network analyses use the 14-trait erythroid panel. Blood S-LDSC always uses the complete 29-trait panel in the [repository standard](../../../AGENTS.md#blood-trait-s-ldsc-standard), including when presenting a lineage subset.

## Blood S-LDSC

1. Confirm corrected EUR_CELL_2020 inputs (N=408112), MHC handling, hg38 baselineLD v2.2, EUR frequencies and regression weights from the run configuration. Record annotation boundaries, extension, SNP coverage and the regression model. Check for failed fits, warnings, missing or nonfinite estimates and invalid standard errors.
2. Derive expected regression keys from trait × model, then expand each model by its requested target annotations. Compare exact key sets and duplicates before counting rows. Use run-specific receipts, logs and collected tables. For authorized submission or recovery use `hpc-slurm-runner`.
3. Distinguish heritability enrichment, conditional coefficient, standardized coefficient and direct contrast. For a joint contrast use the covariance of the fitted estimates in its standard error. Significance for one annotation and a nonsignificant result for another cannot establish a difference. Report the tested direction, raw P, adjustment family and adjusted result.

| Design example | Expected checks |
|---|---|
| GM12878 FPraw/FP50 | 29 × 2 regressions, 58 unique collected rows before updating comparison figures or notebook |
| `reports/k562_joint_sldsc_29traits_20261223/` | 116 regression results, 290 target rows across four models. Verify model-specific annotation sets |
| `reports/k562_3partition_sldsc_20261224/` | 29 fits, 87 rows for FOODIE-only, shared and DNaseFP-only. Verify disjoint partitions, covariance availability and the 29 direct contrasts separately |

The two K562 examples have `COLLECTION_RECEIPT.json` files. Completion counts establish collection only. Recalculate expectations for a different design.

## Overlap and matched backgrounds

- Define the unit (base, interval, variant, merged region or donor), build, chromosome universe, overlap rule and reference set. Check coverage, length, accessibility and promoter/distal matching as applicable. Retain shared donor identities and correlated loci.
- For primary-cell S5, use the track catalog and report the strata and contingency counts behind Fisher or Cochran–Mantel–Haenszel tests. Check whether a pooled estimate masks stratum differences. A genomic shuffle asks a different question. Record shuffle constraints, random seed if available, valid iterations B and the tail. For a plus-one empirical P, use `(extreme + 1)/(B + 1)` with minimum `1/(B + 1)`.
- For network and motif controls follow the [evidence contract](evidence-contract.md#interpretation-rules). Check LD-group counts, background balance, missing PIP and locus sensitivity. Report sparse or unmatched controls explicitly. Keep matching and correction families specific to the analysis.
