---
name: cre-gene-linking
description: Reconstruct FOODIE CRE-to-gene and transcript evidence using cell-matched DNase-only rE2G, TSS/CAGE, RNA expression and tissue-aware eQTL/colocalization. Use to compare all supported target genes without overwriting genetic QC or assuming the nearest gene is causal.
---

# CRE Gene Linking

Use DNase-only rE2G consistently across K562, GM12878 and HepG2. K562 is the
primary erythroid model; the other cells are comparators. Read
[linking-contract.md](references/linking-contract.md) for joins, source discovery
and interpretation.

Keep development of the separate FOODIE E2G/V2G predictor outside this manuscript workflow. For manuscript reviews, record Hi-C contacts and CRISPR perturbations as separate observations with cell, resolution, tested element and readout. Retain the DNase-only rE2G assignments and competing genes. Neither contact nor an element-level perturbation alone resolves the causal allele.

For annotation-version bridges, alternative promoters or model-derived CAGE/RNA
scores, read [transcript-endpoints.md](references/transcript-endpoints.md).

## Workflow

1. Resolve the normalized hg38 variant, raw FOODIE footprint and candidate CRE
   coordinates with explicit BED versus 1-based conventions. Preserve the source
   footprint/network version and whether the variant itself overlaps the CRE.
2. Identify and verify the cell-specific DNase-only rE2G release/accession and
   input checksum. Inspect source metadata, not a convenience filename alone.
   Retain every released qualifying link and its original score/threshold context;
   do not substitute a legacy extended rE2G table or only keep the top gene.
3. Recompute the variant–footprint–CRE–gene joins with checked cardinality. Record
   partial/full footprint overlap and direct variant overlap separately. Validate
   gene IDs, annotation/build, coordinate conversions and duplicates.
4. Add all relevant gene/transcript expression and TSS/CAGE context. Preserve
   transcript-version mismatches, shared promoters, alternative TSSs and missing
   quantification. Low abundance of one transcript does not exclude an entire
   gene. Do not use nearest TSS as exclusive assignment.
5. Inspect existing eQTL/coloc and Open Targets sources for the same variant,
   trait/signal, gene, molecular phenotype and tissue. Use connected tools when
   fresh queries are requested and available; otherwise label cached sources and
   their retrieval date. Keep L2G, QTL PIP, colocalization and expression effect
   estimates as distinct observations. Check allele direction before comparison.
6. Preserve competitors and contradictory tissues. A gene-level perturbation can
   support a regulatory relationship but cannot independently assign this CRE or
   variant. RNA/UTR and TF-binding explanations may coexist.
7. Write an additive evidence ledger and interpretation with source/QC status for
   each link. Missing QTL or unmeasured tissue is not negative evidence. Preserve
   prior genetic and target-assignment fields; flag corrections in new fields.

## Deliver

Produce complete target-link rows, transcript/TSS context, source/assay/tissue
ledger, missingness and competing-gene notes. Report whether the TF–footprint,
footprint–CRE, CRE–gene and gene–trait links are measured, inferred, unsupported or
not assessed. Do not call the full chain validated because any single link is
strong. Large joins and annotations stay on HPC; local outputs are small summaries.
