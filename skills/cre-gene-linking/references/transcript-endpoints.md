# Transcript bridges and expression endpoints

## Recover identity without inventing annotation

Keep old and current gene IDs, symbols, transcript versions and annotation
releases. A renamed symbol with the same stable gene ID is distinct from a gene
ID replacement. For the latter, inspect stable transcript IDs and genomic context;
a shared symbol alone is not a universal proof of equivalence.

Quantification tables may contain a measured stable transcript ID and TPM even
when the annotation-side versioned ID or old TSS is missing. Prefer the explicit
stable ID when present; use a parsed versioned ID only as a checked fallback.
Missing annotation IDs are not duplicate transcripts and do not justify dropping
the measurements. Check conflicting identifiers, gene assignment and join
cardinality before bridging to the current transcript model.

Keep exact-version, stable-ID-only, missing-old-TSS, changed-TSS and unresolved
matches separate. Do not transfer old TSS-specific expression silently when the
old and current TSS disagree. A missing-old-TSS bridge assigns a measured
transcript to a current annotation hypothesis; it is not measured initiation at
that TSS. Preserve the uncertainty in the endpoint table.

Deduplicate identical source records only after checking why they repeat. Sum
TPM over unique supported transcript mappings. Report measured/mapped counts and
whether a sum is partial; unmatched transcripts are NA, not zero. A highest-TPM
TSS among zero-valued measured transcripts is not evidence of an active promoter.

## Preserve the promoter and gene comparison

Retain all supported competing genes and annotated alternative TSSs. Useful
prespecified views include MANE, TSSs supported by existing cell-matched RNA/CAGE,
and proximity to the candidate. Record ties and incomplete expression coverage.
These views supplement the full table; neither MANE, proximity nor the largest
predicted effect uniquely assigns the target. Keep both directions of a shared
promoter even when one gene is the preferred manuscript hypothesis.

Do not call a transcript's abundance an independent measurement of its exact
initiation site. Nearby or shared CAGE windows may contain the same signal and
must not be counted as independent transcript validations.

## Model-derived CAGE and RNA

Label predictions separately from measured RNA/CAGE. Freeze windows, annotations,
strands and competing targets before inference; document selection from prior
predictions when applicable.

- CAGE: define the TSS window and matched strand; retain transcript IDs sharing
  it and overlapping-window relationships. No universal window width is implied.
- RNA: if using a gene exon union, merge overlapping exons to avoid double
  counting, use the matching strand, and identify unstranded tracks as
  supplementary. Exon-union signal is not transcript-specific expression and
  does not resolve splicing or RNA stability.
- Coverage: record intended and covered bases for every endpoint and context.
  For a full-window analysis, out-of-window or partial endpoints remain NA with
  a reason. A separately defined truncated-window branch must not be labeled a
  complete gene score. Some promoters can remain assessable when the gene-level
  RNA window is not.
- Effects: retain REF/ALT sums and the exact transform. Log-sum differences are
  neither GWAS beta nor measured expression fold change. Compare context
  direction within an endpoint and retain baseline magnitude; a large score on
  a weakly expressed competitor does not establish it as the primary target.

Route model execution and conditional-ISM controls to `sequence-ai-evidence`.
Gene-expression prediction alone does not prove that a particular TF mediates
the variant effect. Preserve competing TFs, targets, tissues and genetic QC.
