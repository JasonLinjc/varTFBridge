# Project discovery anchors

Paths are relative to the checkout unless marked HPC. Verify the requested version against its manifest. If a private archive is absent from this worktree, report the missing source and look for an authorized copy before reconstructing results. Inspect scripts for fixed paths and writes before reuse.

## Manuscript snapshot of 2026-12-30

Under `manuscript/foodie_integrative_analysis_20261123/`, begin with `manuscript_full_en.md`, `methods_en.md` and `figure_evidence_labels.md` for claims. Locate frozen inputs in `supplementary_tables/` and the submission package in `supplementary_tables_submission_20261227/` (updated December 29). Compare its `README_submission_tables_20261227.md`, `README_columns_v2.md`, actual files and `SHA256SUMS.txt` using the [submission checks](submission-checks.md). Use `PUBLIC_RELEASE_MANIFEST_20261229.md` for the separate code release.

| Table | Scope in this package | Evidence to inspect |
|---|---|---|
| S1 | 210 historical K562 candidate records across 185 trait–regions | Frozen S1, public `v2_public` derivative, `reports/k562_210_rsparsepro_20261125/` |
| S2 | 44 prioritized records, 43 trait–regions, 42 distinct footprints | Frozen tier and original QC, linked by variant, trait and locus |
| S2b | Audit of those 44 records, 102 preserved plus 199 added columns | `s2b_overlay_validation.json`, `reports/k562_44_finemapping_qc_20261224/` and referenced sensitivity reports |
| S3 v2 | Directional evidence for three cases | `case_directional_alignment_v2.md`, endpoint, allele, tissue and source row |
| S4 v2 | Exploratory AG2 screen of eight selected variants | `reports/motif_negative_ag2_chiptf_20261221/review_zh_v2.md` |
| S5a–d | Stratified tests, per-variant overlaps, shuffle null and track catalog | `reports/primary_erythroid_bridge_20261229/` |

The 462-variant screen and S1 were ascertained separately. Check `in_screen462_any_trait` and `in_screen462_same_trait` against `screen462_overlap_map.tsv` in the S1 run. Calculate both denominators from the active inputs and label the release.

## Earlier implementation examples (2026-11-06)

| Task | Existing implementation or evidence |
|---|---|
| Candidate scope audit | `scripts/audit_k562_noncoding_scope_20261102.py` (fixed HPC paths; contains permissive numeric parsing that must not be reused for missing PIP) |
| TF identity | `scripts/harmonize_foodie_tf_identity.py` (accession-aware identity mapping; complexes stay complexes) |
| Two-chain review | `scripts/review_tk1_tnpo1_chains.py` |
| Transcript/TSS/CAGE context | `scripts/audit_tk1_tnpo1_transcripts.py` |
| ZNF800 perturbation audit | `scripts/audit_znf800_perturbation.py` |
| Preserved-input FINEMAP sensitivity | `scripts/run_rs*_sensitivity.py`; `hpc/rs*_finemap_20261105/sensitivity_core.py` |
| Frozen chain baseline | `reports/TK1_TNPO1_chain_review_20261105/chain_evidence.tsv` |
| Additive follow-up | `reports/TK1_TNPO1_direction_transcript_20261105/candidate_chain_overlay.tsv` |
| Follow-up report and QC | `reports/TK1_TNPO1_direction_transcript_20261105/review.md`, `VALIDATION.json`, `finemap_summary.json` |
| Remote follow-up root | `TK1_TNPO1_direction_transcript_20261105/` relative to the configured HPC project root |

For newer results, search scoped `reports/`, `scripts/` and `hpc/` paths with `rg`; check source manifests and collection receipts. Remote `rg` may be unavailable; use bounded `find` or Python directory inspection rather than scanning the entire shared filesystem.

## Historical review cases

For shared promoters, keep competing genes, transcript-dependent UTR annotations
and the tissue context of QTL directions. For sensitivity reviews, assess genetic
stability separately from TF identity and direction. Preserve adjusted P values
and distinguish bulk perturbations from Perturb-seq.

For a blinded review, supply source tables and a neutral request before sharing
earlier interpretations or editorial decisions.
