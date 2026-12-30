---
name: sequence-ai-evidence
description: Generate or audit FOODIE sequence-model evidence via Chorus or direct AlphaGenome runs. Compare AG1 and AG2, track imputation, allele direction, context robustness and endpoint coverage.
---

# Sequence AI Evidence

Prefer Chorus for new inference when it supports the requested model and endpoint. Read [chorus-execution.md](references/chorus-execution.md) for that route and [evidence-rules.md](references/evidence-rules.md) before integrating results. For direct API and version comparisons follow the [AlphaGenome rules](references/evidence-rules.md#alphagenome-versions-and-tracks).

For the current manuscript, use cell-matched AlphaGenome as the primary
functional model. Keep GPN-Star and other model results as separately labeled
supplementary evidence; Chorus is an invocation interface, not an independent
model vote.

For local saturation mutagenesis or motif-to-expression follow-up, also read
[conditional-ism.md](references/conditional-ism.md). Keep the edited interval,
model input context and output scoring window distinct. For gene endpoints,
coordinate transcript and strand definitions with the `cre-gene-linking` skill.

## Workflow

1. Identify the normalized hg38 variant, REF/ALT, cell, requested endpoint and prior run. Verify REF against the actual FASTA and freeze inputs before inference. Do not use rsID alone or silently rescue a reference mismatch by swapping alleles.
2. For Chorus runs, discover available Chorus MCP tools. If they are absent or insufficient, use the existing HPC Chorus Python installation. Report the actual invocation route. Confirm the installed API, environment, source version/hash and local weights before running.
   For new Chorus production runs, verify the official latest release and current main commit. Record the observation time and exact selected commit. If an upgrade is required, use an isolated pinned checkout, validate the imported module paths and smoke-test the requested oracles before scaling. Preserve the previous run.
3. Choose available cell-matched tracks for the scientific question, recording why each was chosen. Use the existing matched model suite where feasible. Missing tracks, credentials or weights remain explicit; do not silently replace K562 with another cell or claim all models ran when only a subset did.
4. Write an isolated run manifest containing reference identity, REF/ALT sequence hashes, coordinate convention, context length and shifts, strand/orientation handling, scoring interval, track, checkpoint/fold, prediction transform and effect formula. Reuse verified assets on HPC; avoid blanket model installation or automatic large downloads.
5. Execute genuine inference when requested. Use Slurm for HPC model loading and scoring. For hosted API runs record the actual request settings and available server metadata. Include identical-allele and finite-output checks and, when relevant, batch/strand/context checks. Preserve sufficient intermediate predictions to reproduce the score independently.
6. Distinguish new inference from cached predictions, reaggregation and independent reimplementation. Compare historical outputs only when model hashes, sequence, orientation, transform and scoring interval match. Differences in these settings define a new analysis branch, not a failed exact reproduction.
7. Integrate through additive evidence rows. Preserve original genetic QC and AI outputs; never use an attractive prediction to clear a failed fine-mapping region. Keep failed/missing prediction states distinct from zero effect.

## Output

Produce a long-form per-model/track/context table and a coverage manifest. Include reference/alternate predictions, signed effect, exact formula, model/track/version provenance, sequence checks, runtime/job IDs, controls, completion status and limitations. Summarize direction by endpoint before across-model comparisons. Treat a TF name or gene annotation as separate evidence, not an inferred identity from accessibility change.

If Chorus cannot run, preserve a concrete diagnostic and complete unaffected evidence integration. Do not relabel direct-model inference or cached tables as a successful Chorus call. Repair only within the authorized scientific scope; do not change shared environments or overwrite old runs to force agreement.
