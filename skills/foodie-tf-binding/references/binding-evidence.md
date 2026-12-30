# Binding evidence and reuse

## Interpretation boundaries

| Observation | Supports | Does not establish |
|---|---|---|
| FOODIE footprint overlap | Local footprint context in the assayed cell | Named TF identity or allelic binding |
| Motif match/change | Sequence compatibility and predicted perturbation | Which family member occupies the locus |
| Cell-matched TF expression | TF availability | Direct binding |
| ChIP-seq/ChIP-exo/CUT&RUN | Regional DNA occupancy when the assay/data support it | Allele-specific binding or causal gene regulation |
| eCLIP | RNA binding | DNA occupancy |
| Accessibility AI prediction | Predicted endpoint change for the stated model/context | Named TF binding or target-gene RNA direction |
| TF knockdown RNA/ATAC | Total perturbation effect in that experiment | Variant-mediated or direct CRE-mediated effect |
| eQTL/colocalization | Expression association/shared-signal evidence in that tissue | Direct TF binding or transfer to an untested cell |

For primary erythroid comparisons trace each file to experiment, biosample, donor and differentiation stage. Expand union tracks to their source datasets before counting. A union adds no donors or experiments. Count multiple datasets from one donor as one donor and mark unresolved overlap as unknown. Report primary-cell overlap separately from K562 and distinguish regional overlap from measured allelic imbalance.

An unreported peak is not proof of absent occupancy; distinguish no dataset, no called peak, no significant signal and a completed negative assay. BigWig signal inspection must use the correct assembly, normalization, replicates and controls. A HEK293T track cannot be labeled K562.

Use adjusted p-values with their original test universe; retain nominal p-values separately. Bulk perturbation and Perturb-seq estimates remain separate even when they disagree. Preserve the observation and explain scope rather than selecting whichever supports the preferred mechanism.

UTR sequence may overlap a promoter or DNA-binding element. Keep DNA and RNA mechanisms as alternatives until discriminated. CAGE supports transcription initiation, not allele-specific regulation or exclusive assignment to one transcript. Shared promoters and TF families often prevent unique gene/TF attribution.

## Existing implementations

Before rescoring motifs, record the PFM release/checksum, per-base pseudocount,
background frequencies, sequence context, paired-site selection rule, strand
canonicalization, tie tolerance and effect normalization. Raw log-odds delta and
normalized modulation are not interchangeable, even when their signs agree.
The historical uniform candidate audit uses `load_pwms` and `score_batch` from
`scripts/run_motif_perturbation_pilot.py`: inspect that run's actual implementation
and metadata before reproducing it. Do not choose a fresh pseudocount or reuse a
numeric threshold with different units silently. Preserve any exploratory branch
and compare under the legacy definition in a distinct output when needed.

A raw footprint annotated `no_significant_motif` can acquire a new sequence-based
TF hypothesis under a different scan. Keep both observations and their methods;
the new hypothesis does not retroactively become an original assay assignment.

Inspect these repository-relative scripts before reuse:

- `scripts/harmonize_foodie_tf_identity.py`: accession-aware TF mapping, aliases, orthology and complex handling.
- `scripts/audit_k562_noncoding_scope_20261102.py`: reference/footprint/transcript audit; historical fixed paths and numeric parsing require review.
- `scripts/audit_tk1_tnpo1_transcripts.py`: GTF, RNA and CAGE integration; distinguish transcript-version matching.
- `scripts/review_tk1_tnpo1_chains.py`: candidate evidence selection and competing-gene context.
- `scripts/audit_znf800_perturbation.py`: source-specific bulk RNA/ATAC review; do not treat it as a generic perturbation pipeline.

Do not assume a motif database release from a filename alone. The historical scope audit points to JASPAR2026; verify the actual source/version/checksum for each active network, and do not relabel older network annotations.
