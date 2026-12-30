# Repository Guidelines

## FOODIE Manuscript Agent Scope and Skills

The current manuscript presents an analysis framework linking TF–footprint–Gene
to traits. It does not claim a new prediction algorithm. New experiments are
outside the current manuscript scope unless the user changes that scope.
K562 is the primary erythroid model; GM12878 and HepG2 are comparison systems.
Network analysis uses the agreed 14-trait erythroid panel; S-LDSC uses the full
29-trait blood panel specified below. Verify trait membership from manifests.

Project skill sources are in `skills/`. Read the relevant `SKILL.md` when needed:

- `project-evidence-manager`: locate results, reconcile evidence, check submission files and audit enrichment including S-LDSC.
- `hpc-slurm-runner`: inspect, submit, collect and recover authorized HPC analyses.
- `finemapping-qc`: harmonization, signed LD, PIPs, RSparsePro branches, credible sets and regional stability.
- `foodie-tf-binding`: footprint scope, motif identity and TF occupancy evidence.
- `sequence-ai-evidence`: Chorus inference, AlphaGenome version and track audits, endpoint-specific robustness.
- `cre-gene-linking`: DNase-only rE2G, transcript context and competing target genes.

Preserve old outputs and QC in versioned analyses. Keep FINEMAP/GCTB evidence
separate; missing PIP is not zero. Distinguish compute completion from scientific
QC, regional binding from allele-specific binding, and TF knockdown effects from
variant-mediated effects. Preserve competing TFs, genes and RNA/UTR mechanisms.
Normalize effect-allele conventions before interpreting directional agreement.
Do not infer red-cell effects from LCL evidence without recording the tissue gap.
Skills do not themselves authorize new experiments, unrelated computation or
overwriting results. Reuse existing scripts only after checking fixed paths,
parameters, side effects and dependencies.

## Local resource paths

Resolve the checkout with `git rev-parse --show-toplevel`. Site-specific paths
belong in local configuration and stay out of the public repository. For a new
checkout with authorized HPC access, set these keys from the site's manifest
using `git config --local <key> <path>`.

- `vartfbridge.hpcRoot` identifies the project root on the cluster.
- `vartfbridge.bloodSumstats` identifies the corrected blood-trait directory.
- `vartfbridge.chorusSource` is an optional hint for the historical installation.

Check the run manifest and actual imported modules before reuse. Some examples
refer to scripts, reports and frozen inputs available only in the research
workspace. Report unavailable sources explicitly. Keep private paths, account
identifiers and restricted inputs out of public artifacts.

## Project Structure & Module Organization

`scripts/` contains Python analysis stages and shell pipeline runners. Keep inputs and references in `data/`, generated artifacts in `results/` or `reports/`, and exploratory work in `notebook/`. `ABC-FP/` is a bundled Snakemake workflow; `alphagenome/` is installed separately when required. Do not force-add ignored large or restricted datasets.

## Build, Test, and Development Commands

Create a Python 3.8+ environment, then install the core dependencies:

```bash
python -m pip install -r requirements.txt
bash scripts/run_comvar_pipeline.sh --skip-alphag
bash scripts/run_rarevar_pipeline.sh --skip-alphag
```

Use `--only N` for one stage or `--from N` to resume. Set `PYTHON=/path/to/python`; otherwise runners use a maintainer-specific path. Run ABC-FP with `cd ABC-FP && snakemake -j <cores> --use-conda`. Required external tools include `bedtools`, FIMO/MEME Suite, and liftOver.

## Coding Style & Naming Conventions

Follow PEP 8: four-space indentation, `snake_case` names, and `UPPER_CASE` constants. Keep scripts stage-focused, expose inputs through `argparse`, and prefer `pathlib` or repository-relative paths. Shell scripts retain `set -euo pipefail`, quoted variables, and uppercase configuration names. Use Black-compatible formatting under `ABC-FP/`.

## Testing Guidelines

There is no top-level automated suite. Run the smallest affected stage with representative data, verify columns and row counts, and compare key outputs with `results/`. Syntax-check Python using `python -m compileall scripts`; test runner argument parsing and resume behavior. Document prerequisites when full reproduction is impractical.

## Blood-Trait S-LDSC Standard

Always analyze the complete 29-trait EUR_CELL_2020 blood panel; do not default to the earlier 20-trait subset. On the HPC, resolve the approved `gwas_munged_29_blood_traits_rmMHC_N408112_20260819/` directory from `git config --local --get vartfbridge.bloodSumstats` or the verified site manifest. Confirm the runner uses that directory through `SUMSTATS_DIR`. These files preserve SNP, A1, A2, and Z while correcting every trait's sample size to `N=408112`. Use the hg38 baselineLD v2.2, 1000G EUR frequency, and hg38 regression-weight references configured in the shared pipeline. For new GM12878 footprints, run `bash hpc/foodie_ldsc_260818/submit_gm12878_29_ldsc.sh`: it submits 58 regressions (29 traits × FPraw/FP50) to `cpu2`. Require 58 collected rows before updating the comparison notebook or figures.

## Regional Fine-Mapping LD Standard

Use the native hg38 UKB Random25K EUR GEL panel (24,986 unrelated individuals)
and signed LD computed from mean-imputed, centered, normalized PLINK A1
dosages. SuSiE, FINEMAP and RSparsePro share the exact matrix, ordered SNP
list and effect-allele orientation for each region and input branch. For
LD-only migrations, retain the original GWAS inputs, SNP set, window and model
settings. Record the old and new LD provenance and preserve both QC records.
Record the LD source of GCTB and S-LDSC analyses separately.

## Large Analysis Data Storage

Keep large analysis inputs, checkpoints and result tables on the HPC. Run large
joins and downstream processing there; retain only small reports, summaries,
manifests and file-location records locally. Before removing a local data copy,
verify the HPC copy with SHA256 and record its path. Do not automatically download
bulk outputs during status checks. Existing annotation locations are recorded in each run's
`HPC_STORAGE.json` and `reports/annotation_hpc_storage_20260919/`.

## Commit & Pull Request Guidelines

Use short, imperative, lowercase commit subjects. Pull requests should explain the scientific or workflow change, commands run, input/reference versions, and expected output differences. Link issues and include screenshots for changed figures or reports. Never commit secrets, participant-level data, large genomes, or caches; provide regeneration instructions.
