---
name: foodie-tf-binding
description: Audit FOODIE footprint overlap, noncoding scope, motif identity and cell-matched TF occupancy. Use for candidate TF assignments, matched-background calibration of allele effects, and direction checks with independently measured binding matrices.
---

# FOODIE TF Binding

The manuscript concerns TF-binding-related noncoding mechanisms within FOODIE footprints. K562 is the primary erythroid model; GM12878 and HepG2 provide cell-context comparisons. Keep unresolved candidates visible rather than excluding them to improve the narrative.

Read [binding-evidence.md](references/binding-evidence.md) before scoring or promoting a chain.

For a claim that a sequence change is unusually large, use [Matched motif backgrounds](references/matched-motif-backgrounds.md). For a claim that a second matrix supports the allelic direction, use [Independent motif validation](references/independent-motif-validation.md). A case can support one claim while leaving the other unresolved.

## Workflow

1. Resolve the exact cell-specific footprint file, build, release, motif annotation and extension convention from manifests. Confirm whether a variant overlaps a raw footprint, an extended interval, only a motif, or only a broader DNase/ATAC peak. Never call extension-only overlap a raw-footprint overlap.
2. Verify REF/ALT sequence and coordinate conventions. For indels record the full affected span and normalization. Check all relevant transcript annotations for CDS, UTR, splice and promoter context; a noncoding MANE consequence does not erase a coding alternative transcript.
3. Map motif accession/species and TF identity using checked annotations. Keep composite motifs, paralogs and unresolved family assignments explicit. Freeze identity rules independently of the GWAS result. Distinguish the footprint's original motif assignment from a new sequence rescan. When reproducing an existing project scan, preserve its pseudocount, background, alignment/tie handling, score units and filter definitions; a different setting is a separately labeled sensitivity branch, not a replacement.
4. Add cell-matched RNA expression and direct DNA occupancy evidence with accessions, antibody/assay, assembly and peak/signal context. Missing assays remain unknown. Expression permits a TF hypothesis but does not establish binding.
5. Add allele-specific motif and AI changes as distinct measurements. Compare only compatible endpoints and effect-allele conventions. AI accessibility gain is not proof that a named gene's RNA increases.
6. Retain candidate TFs and competing target genes. Use `scope_status` (eligible/pending/excluded with reason), `tf_identity_status`, and evidence-specific support rather than a single confidence label.

Deliver a chain overlay with original QC retained, exact footprint/CRE coordinates, motif identity, occupancy status, competing explanations, provenance and a bounded conclusion. Do not label a chain experimentally validated unless the relevant links were actually tested.
