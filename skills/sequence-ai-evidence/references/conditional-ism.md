# Conditional ISM and gene-endpoint follow-up

## Freeze the scientific contrast

Distinguish three analyses in manifests and conclusions:

- Original REF/ALT predictions at TF, accessibility, CAGE or RNA endpoints.
- Local ISM scored at TF/accessibility endpoints.
- Local ISM scored at specified gene/promoter endpoints.

The first two together do not demonstrate that the edited motif mediates the
gene effect. The third can test that hypothesis within the model, but does not
establish experimental TF identity or biological mediation. Outputs from one
checkpoint are correlated evidence, not independent validations.

Freeze edited positions, allele backgrounds, candidate TF families, competing
genes, output windows and controls before the follow-up inference. When selecting
a bounded follow-up from an earlier ISM, record that selection and its source;
do not describe selected strong positions as an independent validation set.
Use motif positions and suitable flanking controls to distinguish localized
sequence dependence from a general response to sequence edits. There is no
universal flank width, context length or biological score threshold.

## Allele backgrounds and controls

For SNVs, mutate each scanned position to the three nonidentity bases on each
unmodified REF and ALT background. Compare each mutant with its own background:
for a frozen log-sum scorer, `log2(1 + mutant_sum) - log2(1 + background_sum)`.
Keep genomic scoring coordinates fixed for a given contrast and retain sums,
edited sequences or hashes, track identifiers and coordinates.

At the focal SNP, REF-to-ALT and ALT-to-REF edits should reproduce the opposite
background baseline within the prespecified numerical tolerance. Retain these
reciprocal controls. Exclude the focal position from paired conditional-landscape
comparisons unless explicitly aligning identical final sequences: its available
substitutions differ between backgrounds. Do not extend this SNV convention to
indels without defining homologous positions and an alignment rule.

Check expected mutation counts, duplicate keys, finite signals, identical-allele
controls and reproduction of compatible historical baselines. Completion and
coverage are separate: all jobs can complete with some gene windows unassessable.
Preserve partial attempts and label recovery; use the HPC runner for execution.

## Endpoint-specific robustness and interpretation

Record separately which endpoints received shifts, reverse complements and
additional checkpoints. Robust original REF/ALT predictions do not make a
single-context ISM robust. For reverse-complement expression predictions, reverse
genomic indexing and map strand-specific track identities before comparison.

Read the CRE–gene transcript/endpoint contract before defining CAGE or RNA
windows. Preserve low-baseline predictions, missing windows and competing
promoters; do not select a target solely by the largest predicted score.

A base-resolution input edit does not change a coarse output's resolution.
Keep TF ChIP scoring-bin widths visible. Motif-span versus flank summaries are
descriptive unless a suitable null has been calibrated. For composite motifs,
state whether spans were analyzed separately or as a union; a motif span is not
necessarily a set of equally informative core bases. Compare signed effects as
well as magnitudes, and retain disagreements with PWM or accessibility results.

Local motif disruption plus expression change supports sequence dependence in
that model. It does not identify the unique TF, establish direct TF activation
or repression, resolve RNA/UTR alternatives, or override fine-mapping QC.
