---
name: project-evidence-manager
description: Locate and reconcile FOODIE manuscript results, preserve candidate evidence and historical QC, check submission tables and figures, or audit blood-trait S-LDSC and footprint enrichment. Use for project handoffs and analysis planning.
---

# Project Evidence Manager

Read the repository's `AGENTS.md` and the user's current scope first. This project presents an analysis framework linking TF–footprint–Gene to traits; do not imply development of a new prediction algorithm. New experiments are currently outside manuscript scope unless the user changes that scope.

## Locate and reconcile

1. Resolve the checkout with `git rev-parse --show-toplevel`. Use `git config --local --get vartfbridge.hpcRoot` or the authorized run manifest for remote discovery. Confirm availability separately.
2. Search small manifests and reports before opening large tables. Read `HPC_STORAGE.json`, source/checksum manifests, validation receipts, and run-specific QC. A newer filename or mtime alone does not establish an authoritative result.
3. Identify the requested trait, cell, variant representation, reference panel, method, and run version. Separate job completion, successful collection, scientific QC, and manuscript eligibility.
4. Read [evidence-contract.md](references/evidence-contract.md) before adding or joining evidence. Read [project-map.md](references/project-map.md) when locating existing implementations or historical examples.
5. Reconcile new evidence through an additive, versioned overlay. Preserve original PIP, QC, candidate rows and negative/unknown evidence; record source keys and explicit supersession reasons. Check join cardinality and row counts.
6. Report the best-supported interpretation, competing explanations, and the specific next analysis that could resolve a gap. Do not manufacture a single aggregate confidence score.

For manuscript placement, state the strongest defensible sentence per locus and which mechanistic details belong in the supplement. Follow the claim-level guidance in [the evidence contract](references/evidence-contract.md#manuscript-claims). When reproducing a placement, derive the assessment from the observation and QC tables before opening earlier editorial decisions.

## Route work

- Scheduler status, submission, recovery: use `hpc-slurm-runner` if available.
- PIP, LD harmonization, credible sets, convergence: use `finemapping-qc`.
- Footprint overlap, motif identity, TF occupancy: use `foodie-tf-binding`.
- Sequence-model inference and AI direction/robustness: use `sequence-ai-evidence`, with Chorus as the preferred interface.
- DNase-only rE2G, transcript context and competing target genes: use `cre-gene-linking`.
- Submission tables, figure claims and release checks: follow [submission checks](references/submission-checks.md). Identify frozen sources, additive overlays and public derivatives before comparing files.
- S-LDSC, matched backgrounds and primary-cell overlaps: use [enrichment QC](references/enrichment-qc.md) to identify the null, expected outputs and testing family.

Do not submit computation merely to answer a planning or status question. A request to execute an analysis authorizes necessary routine implementation within its scope; skill activation itself does not expand that scope.

## Deliver

Save small reports under a new `reports/<analysis>_<date>/` directory and large joins/results on HPC. Include source paths and versions, observation date, input/output counts, original-versus-new QC, limitations, and HPC locations. Cite primary external evidence. Validate preserved columns with the bundled helper when applicable:

```bash
python <skill-directory>/scripts/verify_overlay.py --source OLD.tsv --overlay NEW.tsv --key variant_key --key tf_component --key gene
```

Choose a genuinely unique composite key; the helper rejects duplicates rather than silently collapsing evidence. It validates preservation, not scientific truth.
