---
name: finemapping-qc
description: Audit FOODIE blood-trait clumps, regional SNP inclusion, signed LD, FINEMAP/SuSiE/GCTB PIPs, RSparsePro adaptive and fixed fits, credible sets and regional stability.
---

# Fine-mapping QC

Start from the exact variant–trait–study–method–run, not an rsID alone. Preserve every existing PIP and QC record. Read [qc-workflow.md](references/qc-workflow.md) for diagnostics and existing implementation anchors.

When explaining how a region was selected or why a SNP entered a fit, trace the path from clump members to the merged genomic interval, then to the ordered fitted variants. The [MCH regional selection example](references/qc-workflow.md#regional-selection-from-gwas-clumps) identifies the artifacts for each step.

## Audit sequence

1. Identify original GWAS source, coordinate build, LD ancestry/sample/variant representation, annotation version, filtering, sample-size convention and software settings. Treat absent metadata as unknown.
2. Apply the [regional LD standard](../../AGENTS.md#regional-fine-mapping-ld-standard) to new analyses. For historical runs verify the actual panel, reference alleles, effect mapping, signed LD and variant order. Check duplicates, frequency differences, beta/SE/Z and sample-size provenance.
3. Inspect FINEMAP cap saturation, search variability and numerical warnings, SuSiE convergence and credible-set quality, and GCTB chain and block diagnostics. For [RSparsePro](references/qc-workflow.md#rsparsepro-branches), audit each adaptive and fixed fit separately. Keep reported score, explicit set membership and convergence distinct. Job completion alone cannot establish scientific QC.
4. Compare target PIP and credible-set membership separately from regional behavior. Record the definition/coverage/model conditioning of credible sets. A stable target can coexist with unstable neighboring signals.
5. If a rerun is warranted and authorized, freeze original inputs and specify the change, rationale and acceptance criteria before execution. Use new branches for different QC filters, references or causal-count caps. Retain the original branch and all failed attempts.
6. Deliver additive QC fields plus an interpretable report. Keep FINEMAP and GCTB evidence separate; external QTL PIP is not the candidate's blood-trait GWAS PIP. Unknown PIP is never zero.

For linked candidates, compare the union of same-signal credible-set members and high-LD proxies requested for the named anchor. Record membership in each method's set, set size, anchor identity, pairwise r², and the proxy cutoff separately. A proxy threshold alone cannot assign a SNP to a credible set. Keep per-SNP PIPs and run-specific QC side by side, including discrepancies between studies of the same trait. Describe genetic prioritization separately from which SNP has stronger sequence or occupancy evidence. A shared signal contributes one locus to a case count.

Do not convert a sensitivity-screen pass into a calibrated probability that the regional model or downstream mechanism is correct. Genetic stability cannot validate TF identity, target gene, tissue specificity or AI direction.
