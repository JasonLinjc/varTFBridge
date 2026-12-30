# Evidence contract

Use this contract for new overlays and adapters. Do not force migration of existing frozen tables. Missing values remain null/NA with an explicit reason, never numerical zero or a failed test.

## Three linked evidence layers

| Layer | Row identity | Required context |
|---|---|---|
| Genetic evidence | normalized variant + trait/study + method + run + locus/signal | build, REF/ALT, effect allele, beta/SE and units when known, sample size provenance, LD reference, PIP, credible-set definition, QC and source |
| Regulatory chain | normalized variant + cell + footprint/CRE + motif/TF component + gene/transcript + network version | footprint version and overlap type, motif identity, AI endpoint/direction, CRE–gene evidence, competing explanations |
| External observation | source dataset/accession + tested entity/pair + cell/tissue + assay + analysis version | measured quantity, direction convention, p/q and testing universe, measurement status, supporting scope and source locator |

Use stable IDs as well as display symbols. Retain rsIDs as aliases, not the only variant key. Record transcript versions and distinguish exact-version from stable-ID-only matches. Track one-to-many joins explicitly: multiple TF components or transcripts are not accidental duplicates.

Common provenance fields: `source_path_or_url`, `source_record_id`, `retrieved_at`, `source_version`, `run_id`, `input_sha256` when measured, `measurement_status`, `qc_status`, `interpretation`, `supersedes` if applicable. A file-stat comparison is not a checksum. A local report containing a source path is not verification that the remote file still exists.

Useful measurement states: `measured`, `not_measured`, `not_available`, `fetch_failed`, `not_applicable`. Scientific QC can be `pass`, `fail`, `pending`, or `not_assessed`; retain reasons and check scope. A measured nonsignificant result is different from a missing result. Significance also needs a named multiple-testing universe.

## Interpretation rules

- Keep FINEMAP, SuSiE, GCTB and external Open Targets PIPs in distinct records. Store RSparsePro scores, explicit membership and convergence by branch. A QC-passing analysis in one method does not clear another method's failure.
- Keep GWAS beta, QTL beta/NES, motif-score change, AI score change, and knockdown log2FC separate. Harmonize effect allele, assay and tissue before discussing directional agreement. Do not flip QTL beta because the gene is on the negative strand.
- A regional ChIP peak is occupancy support, not allele-specific binding. TF knockdown expression effects are not evidence that a particular variant or CRE caused them.
- Preserve LCL versus K562 versus primary erythroid context. Colocalization supports a shared signal under its assumptions, not a complete TF mechanism. Open Targets L2G is not colocalization or direct experimental validation.
- K562 is the main erythroid model; GM12878 and HepG2 are comparators. Network work uses the agreed 14-trait erythroid panel; blood S-LDSC uses all 29 traits per `AGENTS.md`. Verify panel manifests rather than inventing trait membership.
- Motif perturbation calibration and network–trait enrichment have different null hypotheses. Preserve unknown-PIP, FINEMAP-low-PIP, GCTB-low-PIP and jointly low-PIP backgrounds separately. Record LD grouping, matching diagnostics and leave-dominant-locus sensitivity.

## Manuscript claims

For each case, identify what can be said about genetic localization, raw footprint overlap, regional TF occupancy, predicted allelic sequence change and the target gene or transcript. Cite the table row or experimental accession for each material claim. State any tissue gap. Keep plausible competitors and identify the specific evidence needed to distinguish them.

Link a regional ChIP observation to every supported footprint by experiment, file and peak interval. Count distinct experiments separately from peak records, files and overlapping SNPs. A peak spanning two footprints can support regional occupancy at the locus while leaving the responsible site unresolved. Likewise, track shared experimental origins when multiple matrices agree.

Assign placement to the claim as well as the locus. A genetically well-localized promoter can appear in the main text even if the named TF mechanism belongs in the supplement. A credible set with several plausible variants can illustrate competing mechanisms when the text identifies what is unresolved. Preserve the original selection and QC when adding a new interpretation.

## Preservation checks

For an additive overlay, every original row and column must retain its original value. If a legitimate scientific correction is needed, write corrected fields and an explicit reason in a new version. Never silently replace old QC. Preserve gene/TF alternatives, unresolved identity, and RNA/UTR explanations even when they weaken the preferred narrative.
