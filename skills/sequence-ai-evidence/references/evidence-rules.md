# AI evidence interpretation and schema

Use one row per normalized variant, cell, model/checkpoint/fold, track, context,
orientation and scoring endpoint. Suggested fields:

`variant_key`, `rsid`, `build`, `position_1based`, `start0`, `ref`, `alt`,
`cell`, `oracle`, `model_version`, `invocation_route`, `sdk_version`,
`source_version_or_hash`, `model_sha256`, `hash_missing_reason`, `track_id`,
`imputation_mode`, `output_bin_bp`, `assay`, `fold`, `input_length`, `sequence_ref_sha256`,
`sequence_alt_sha256`, `variant_offset`, `context_shift`, `orientation`,
`score_start0`, `score_end0`, `ref_score`, `alt_score`, `effect_formula`,
`signed_effect`, `direction`, `measurement_status`, `control_status`, `run_id`,
`source_path`.

Store large arrays on HPC. The table is a suggested adapter contract, not a
requirement to rewrite frozen legacy tables. Preserve metadata for any columns
that cannot be reconstructed; do not invent checkpoint versions or sequences.

## AlphaGenome versions and tracks

- In the frozen manuscript comparison preserve the AG1 baseline and record AG2
  separately as version sensitivity or exploratory screening. Identify direct
  PyTorch, hosted API and Chorus calls from the actual runner. A reaggregation
  inherits the source run identity. For an opaque API checkpoint record NA and
  the reason, model label, fold selection, SDK and request date. Never substitute
  a client hash for the weights.
- Match cell, assay, target, strand, library type, context, shift, transform and
  scoring interval before comparing effects. Record differences or missing
  comparators. Use track metadata to distinguish `observed`, `imputed_supported`
  and `imputed_exploratory`. Library layout alone cannot identify imputation.
  Prefer eligible observed tracks for S3 and retain alternatives separately.
  For the S4 observed-only summary leave an unavailable observed target missing.
  Even an observed-track prediction is model output.
- Record requested coordinates, bin origin and width, selected bins and actual
  covered span per allele and shift. The archived AG2 `CHIP_TF` tracks use
  128 bp bins. A 501 bp scoring window may span 512 or 640 bp of bins. Verify
  resolution for each run and align indels explicitly. Keep this regional
  prediction separate from experimental peaks and allele-specific binding.
- S4 selected eight of thirteen unassigned variants by AG1 accessibility
  stability. Report AG2 concordance conditional on selection. Missing a
  qualifying TF assignment does not imply absence of a footprint motif.
  Repeat requests check service repeatability only. Evaluate shift, strand
  and version sensitivity separately and mark untested dimensions.

For the frozen S3 and S4 comparisons inspect the manifests and summaries in
`reports/core5_alphagenome2_sensitivity_20261218/` and
`reports/motif_negative_ag2_chiptf_20261221/`. Use the latter's v2 review
and explicitly distinguish its matched-bin follow-up from the original windows.

## Direction and robustness

- Define ALT-minus-REF or ALT/REF once. Record the GWAS effect allele separately.
  Natural-log expression ratios, log2 accessibility ratios, raw MPRA differences,
  profile-shape scores and saliency are different quantities.
- Compare directional agreement within the same endpoint first. Accessibility,
  reporter activity and endogenous gene expression may disagree without a
  software error. Preserve such disagreement.
- Predicted accessibility gain does not name the bound TF or imply a target
  gene increases. Motif disruption may affect activators, repressors or unrelated
  family members; interpreting sign requires independent evidence.
- Report shifts, reverse-complement handling, folds or seeds actually tested.
  A single successful centered prediction is not context-robust evidence.
- Multiple wrappers sharing a checkpoint, training data or calibration background
  are correlated evidence. Do not count them as independent model votes.
- Distinguish identical-allele controls, repeatability, context sensitivity and
  biological validation. A known positive example is not a universal benchmark.
- If numerical disagreement occurs, compare sequence hashes, windows, profile
  orientation and transformations before attributing it to biological uncertainty.
  Do not tune these choices to obtain the desired direction.

## Minimal candidate test

Before inference, freeze the requested models/tracks, allele representation,
scoring window, available sensitivity contexts and numeric tolerances. Run an
identical REF/REF control. If reproducing a historical matched prediction, retain
the untouched historical value and compare in a separate evaluator output. If
the new endpoint differs, label the result complementary evidence rather than
claiming exact reproduction. Conclude with coverage, agreement, disagreement and
missing evidence rather than a combined causal confidence score.
