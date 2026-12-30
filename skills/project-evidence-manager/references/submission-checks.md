# Submission checks

Use the [project map](project-map.md) to locate the requested version. Record each file's role, source, key, allowed transformation and checksum. Work in a fresh directory for any rebuild. Keep internal provenance in the private record.

## Choose the comparison by file role

- **Frozen copy.** Compare file digests when the package claims byte identity. Check missing files, unexpected extras and obsolete names against the intended inventory as well as the checksum list.
- **Additive audit.** Compare S2 with S2b using `scripts/verify_overlay.py` inside this skill with `--key variant_key --key trait --key locus_id`. Require unique keys, unchanged source values including blank and NA, and zero extra rows. Compare the added columns with their documented sources. Keep the existing verifier strict.
- **Public derivative.** For December 2026 S1, use the [public S1 verifier](../scripts/verify_public_s1.py) with `--source FROZEN.tsv --public PUBLIC.tsv`. Supply the verified project root through `--source-prefix` or the repository-local `vartfbridge.hpcRoot` setting. Never derive the expected prefix from the public file. It checks the ordered header, key set, exact mapping of the project HPC prefix to `hpc_archive:` in `audit_source` and equality of every other field. Investigate a changed key or PIP as a release blocker. This comparison does not authorize other substitutions.

Inspect builders before running them. In particular, `scripts/build_submission_supplementary_tables_20261227.py` copies the internal S1 into a fixed submission directory and refreshes checksums there. Do not run it in place on a release. Stage only designated public files, check TSVs and workbook sheets for internal paths and restricted content, and generate the final manifest after validation. A valid checksum can still describe the wrong file.

## Reconcile the scientific claims

1. Match the package index, column dictionary, workbook tabs, figures, captions, Methods and Results to the same versions. Check dimensions, headers, identifiers and the denominator behind each reported count. Include S5a–d even if the opening index omits them.
2. Trace each material number to a source row or reproducible aggregate. Separate selected candidates, loci, footprints, assays and donors. Verify allele direction, tissue, model version, missingness and competing explanations against the [evidence contract](evidence-contract.md).
3. Report completed/planned fits separately from QC outcomes among completed fits. For example, count searches at the causal-count cap among completed fits. Preserve the snapshot time and keep results for other traits separate.
4. Log discrepancies with artifact, row or section, competing values, supporting source and proposed correction. Report unresolved checks explicitly. A review alone leaves all source files unchanged.
