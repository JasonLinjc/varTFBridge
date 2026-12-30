# FOODIE blood-trait analysis code

The manuscript links variants, TF footprints, candidate genes and traits. K562 is the primary model, with GM12878 and HepG2 as comparators. These directories contain independent stages and historical sensitivity analyses. Select the branch that matches the input manifest. There is no single command that regenerates the paper from this checkout.

## Find a stage

| Question | Starting points |
|---|---|
| Which TF and gene hypotheses are supported? | [Cell resources](scripts/prepare_foodie_three_cell_resources.py), [TF identity](scripts/harmonize_foodie_tf_identity.py), [regulon scaffold](scripts/build_foodie_regulon_scaffold.py), [network](scripts/build_bulk_foodie_network.py) |
| Which variants entered a fine-mapping region? | [Clump construction](hpc/mch_regenie_clump_finemap/clump_mch.py), [regional workflow](hpc/blood15_regenie_unified_ld), [RSparsePro](hpc/k562_210_rsparsepro_20261125), [tier classification](scripts/classify_k562_210_rsparsepro_tiers.py) |
| How stable is a candidate? | [Regional checks](reports/k562_44_finemapping_qc_20261224/code), [follow-up](reports/k562_5_finemapping_followup_20261224/code), [external LD](reports/k562_two_external_ld_20261224/code) |
| How are sequence readouts compared? | [Chorus](hpc/agent_chorus210_20261106), [AG2 sensitivity](scripts/run_core5_alphagenome2_sensitivity.py), [track comparison](scripts/summarize_motif_negative_ag2_chiptf.py) |
| How is enrichment evaluated? | [GM12878 S-LDSC](hpc/foodie_ldsc_260818/submit_gm12878_29_ldsc.sh), [joint models](hpc/k562_joint_sldsc_29traits_20261223), [partition contrasts](hpc/k562_3partition_sldsc_20261224), [primary erythroid overlap](scripts/audit_primary_erythroid_systematic_20261229.py) |
| Where are the figures and tables built? | [K562 figure scripts](scripts/figures/k562/evo2_palette_v1), [candidate tables](scripts/build_supplementary_k562_210_table.py), [submission table builder](scripts/build_submission_supplementary_tables_20261227.py) |

Use the [project standards](AGENTS.md) and [evidence map](skills/project-evidence-manager/references/project-map.md) for panel selection and QC. The [network projection](scripts/project_foodie_three_cell_finemapping.py) uses 14 erythroid traits. The [GWFM dispatch list](hpc/erythroid14_gwfm_hg38/traits.tsv) has 13 rows because the [panel summary](hpc/erythroid14_gwfm_hg38/summarize_panel.py) reuses the separate MCH fit. Blood S-LDSC uses all 29 corrected traits. Verify actual input identities before use. Historical and comparison models can use different panels. Keep the original QC when adding sensitivity results.

## Inputs and environments

This code release includes small trait, annotation and resource manifests. Supply authorized GWAS and LD files, genome references, footprints, DNase-only rE2G inputs, model weights and study-specific intermediates separately. Public variant identifiers, genomic positions, analysis thresholds and case-specific checks are retained in code. No participant records, fitted matrices, credentials or job logs are supplied. The original research paths in the evidence map describe the workspace layout.

The core requirements cover the original pipelines. Use separate environments for hosted model clients, local model weights and GPN annotations as indicated by the optional requirements files. Inspect each stage's imports, software versions, references and Slurm resources. Some launchers expect the site's external LDSC pipeline, container images, or workflow files staged in a run directory. Supply API credentials outside version control. Historical verification scripts may require the original receipts and hashes. Redacted or edited source files will have different hashes.

## Configure a private copy

The [configuration utility](tools/configure_analysis.py) replaces path markers in a new directory. Run it from a clean Git checkout with Python 3.10 or later. Preview a single workflow with the following commands. Use an empty private directory and edit the JSON values before rendering.

```bash
private_dir=$(mktemp -d)
python3 tools/configure_analysis.py --select hpc/foodie_ldsc_260818 > "$private_dir/site.json"
# Fill in the paths in site.json using the approved site manifest.
python3 tools/configure_analysis.py --select hpc/foodie_ldsc_260818 \
  --config "$private_dir/site.json" --out "$private_dir/run"
```

Repeat `--select` to include other workflow directories or helper scripts. Omit it in both commands for all analysis sources. The utility copies the selected files only, without discovering dependencies or launching jobs. For a private configuration shared by multiple stages, preview the full set of keys first. Use absolute paths with no spaces, shell metacharacters or trailing slash.

| Key | Meaning of the replacement |
|---|---|
| work | Parent of the cluster project directory named varTFBridge and sibling historical runs |
| shared | Shared parent of databases, software and benchmarking pipelines |
| ldsc | Parent of the corrected 29-trait directory and S-LDSC workflows |
| references | Reference collection containing public_data and project subdirectories |
| slurm | Directory containing sbatch, squeue and related executables |
| mount | Filesystem mount for container bind arguments |
| models, conda, atlas_venv | Parent of model checkouts, Conda installation root and Atlas virtual environment |
| checkout, annotations, query_helpers | Local project root, cached annotation root and optional external query adapters |
| host | SSH alias replacing cluster.invalid in remote lookup helpers |

The utility leaves the public checkout untouched. Inspect the rendered paths, scheduler options, historical defaults and file writes before running a stage. Use fresh output directories. Some historical scripts run at import time. Site-specific transfers, cancellations and one-off recovery steps are omitted. Reconstruct job dependencies from your own receipts. The archived 44-candidate verification script expects a private provenance/job_ids.json mapping its named groups to job IDs.

The submission builder requires a verified public S1, its frozen source, a private root mapping and a fresh output directory. It assembles S1–S4 with S2b. S5 and the workbook are separate. Figure scripts retain the original directory depth. Supply chart inputs, supplemental tables and track files or adjust those paths for a new rendering.

## Local checks

The following tests use small fixtures and mocked scheduler calls. The Linux shell test requires flock. The GPN suite uses Polars 1.40 or later. Its two Atlas client tests additionally require anndata. Full research runs require the external inputs above.

```bash
python -m pip install -r requirements.txt -r requirements-gpn-atlas.txt scipy pytest
python -m compileall -q scripts hpc reports tools
python -m pytest -q scripts/tests scripts/test_compare_blood15_gctb_runs.py
(cd hpc/blood_finemap_full_29 && python -m pytest -q)
python -m pip install anndata
(cd hpc/blood_regenie_gpn_atlas && python -m pytest -q)
```
