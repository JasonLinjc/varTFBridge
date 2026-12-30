# Independent motif validation

Use an independently measured binding profile to check whether the same allele improves sequence compatibility at the same footprint. Evaluate source independence, allelic direction and binding strength separately.

## Check the experimental source

Trace the original and comparison matrices to the primary study and, where available, the underlying experiment or selection library. Record accession, release, species, TF or complex, assay, DNA modification state and matrix identifier. A second database can distribute the same measurement. Mark reused, independent and unresolved origins explicitly. If a frozen results table supplies only an independence flag, attribute it to that table and state what would require primary-source verification.

For an exact human TF check, select directly measured human matrices of the requested assay and condition. Keep inferred orthologs, paralogs, dimers and methylated selections labeled if explored. Retain exclusions and missing coverage. Count distinct source experiments or studies separately from profiles derived from them. Set selection rules independently of the observed direction.

## Score the same biological site

Verify the hg38 allele pair, original core coordinates and raw footprint. Record how much overlap with the core is required when widths differ. For each eligible matrix, select an SNP-spanning alignment using the declared rule, then hold position and strand fixed between alleles. Document probabilities or counts, smoothing, log base and background. Mark a missing valid alignment explicitly.

Report ALT−REF, both allele scores or the better-allele score relative to the matrix consensus, the strength definition and threshold, and how many eligible profiles were scored. A positive delta can arise from two poor matches. When only direction reproduces, report directional agreement and the absolute fit. A project cutoff such as a better-allele/consensus ratio of 0.5 applies to its stated scoring convention. It is not a binding probability. Compare signs within each matrix and interpret magnitudes in their own score units.

If neighboring linked SNPs have competing TF hypotheses, distinguish the originally assigned SNP–profile comparisons from exploratory cross-scoring. Report contradictions, alternative TFs and shared regional peak accessions. Sequence agreement from an in vitro profile can support a binding hypothesis. Allele-specific binding in the study cell requires evidence that distinguishes the alleles there.
