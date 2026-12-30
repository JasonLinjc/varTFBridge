# Matched motif backgrounds

Use this comparison to ask how often a comparable substitution produces an equally large sequence-score change under the same profile in the assayed cell. Define the background before examining the target rank. A trait-enrichment test requires its own null.

## Define an exchangeable comparison

- Record cell, assembly, SNP panel ascertainment, accessible-region assay, footprint release and interval convention. For the strict comparison, require the SNP and entire scored motif within the same raw footprint. Report boundary-crossing sites separately. A broader DNase-accessible background answers a wider question. State whether accessibility applies to the SNP, motif center or entire motif.
- Match the directional substitution (reverse-complement equivalents may be pooled), local GC, quantitative accessibility and REF starting strength for the exact profile. Record window, units, signal aggregation, missing-value handling and calipers. If a promoter-specific interpretation matters, report whether promoter context was matched. Keep sequence-only, genetically measured and method-specific low-PIP backgrounds identifiable.
- Apply the same SNP-spanning site-selection rule to foreground and controls. Score REF and ALT at the same start and strand at each site. Record ties and any selection on the better allele. Matching both the substituted column and the oriented base change under an additive PWM fixes the delta and makes that comparison uninformative.
- Exclude the target LD unit or chromosome as specified in the design. Identify the LD panel, grouping rule and any second grouping used for sensitivity. Select representatives by matching quality with a deterministic tie rule, independently of delta. If the target is absent from the background panel, document how its sequence, covariates and exclusion were verified.

## Interpret the denominator

Report eligible SNPs, independent LD groups, chromosomes, matching balance, and groups meeting or exceeding the target effect. For one representative per group and an absolute-effect comparison, the descriptive empirical P is `(1 + number of |control delta| >= |target delta|) / (1 + number of groups)`. Count ties and disclose numerical tolerance. A directional test or weighted pool needs its own definition.

With zero groups, leave P missing and explain which background lacks support. With few groups, show the attainable resolution, including the smallest possible P of `1/(n+1)`. When many matched groups have equally large effects, that is evidence about how common the change is in that background. Sparse controls leave rarity unresolved. Preserve both results if the broader background is better populated. Mark post-selection ranks as descriptive and record the testing universe for any formal multiplicity adjustment.
