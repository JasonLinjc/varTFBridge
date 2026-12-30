# Chorus execution contract

Primary upstream source: https://github.com/pinellolab/chorus (inspected 2026-11-06).
Use the installed source for exact signatures. The upstream package is installed
from source; the PyPI name `chorus` belongs to a different project. Do not run
`pip install chorus` to obtain this genomics interface.

At the 2026-11-06 version check,
the latest released tag was v0.7.5 (peeled commit
`cc8aabe9f5e4e562f0fc8b8bfa838fb100cba52b`), while official main was
`7f0698e2631097dc835772f8c61723fa394e6948`. These are historical observations,
not permanent latest-version constants. Recheck upstream for each new production
run; pin the chosen revision and distinguish release from main. Keep checkpoints
and calibration versions explicit: updating the interface is not evidence of
updated model weights.

The November 6 migration found a material scoring change: the older local
ChromBPNet adapter used `softmax(profile) * exp(logcounts)`, while the pinned
current implementation uses `expected_counts_profile` with `expm1(logcounts)`
for the single-track ATAC/DNASE count head. Verify the installed implementation;
do not inherit an old formula label. Preserve old scores and treat a corrected
transform as a versioned analysis. A historical equality test is only meaningful
after separately aligning the scoring definitions, never by changing the new
primary prediction to force agreement.

## Invocation routes

- Prefer a connected Chorus MCP server when its tools and model configuration meet
  the task. Discover the actual schemas instead of inventing tool names.
- Otherwise use Chorus's Python API on the existing HPC. A Python call is a valid
  Chorus invocation but must not be described as MCP usage.
- Locate the historical installation via `git config --local --get vartfbridge.chorusSource`
  or its run manifest. It may lack Git metadata. If a commit cannot be established, record that fact and
  hash the imported modules rather than borrowing a commit from a historical
  report. Inspect `module.__file__` to verify the loaded installation.
- Known project code: `scripts/run_k562_accessibility_oracle.py` calls Chorus
  ChromBPNet/Cherimoya oracles and its scorer. Inspect its hard-coded tracks,
  model settings, background requirements and coordinate conventions before use.
  `scripts/integrate_k562_sequence_oracle_consensus.py` integrates those outputs;
  it is not a generic inference driver.
- The later `cs_210_uniform_scope_20261105/workflow/score.py` on HPC directly loads
  model implementations. Reusing its weights does not make that old run a Chorus
  API execution. Match transforms and windows explicitly when comparing routes.

## Coordinates and scoring

Upstream documents region strings as 1-based inclusive and coordinate tuples as
0-based half-open. Verify this in the installed parser. Convert once, retain both
representations, and check the exact reference base and edited index. Do not pass
BED coordinates to a string-region API without conversion.

Model input context and output bins need not equal the requested scoring region.
Record output offsets/bin widths and explicitly select the desired interval.
Never average the whole returned output while labeling it a local score.
For indels, account for altered lengths and reference-to-query mapping; do not
subtract unaligned arrays or use the SNV-only path silently.

Prefer local checkpoints and explicit track IDs. Inference may need separate
TensorFlow/PyTorch environments; discover the working runner, not an assumed
`python` executable. Pin CPU/OpenMP/BLAS use to Slurm resources. For a small test,
one or two existing model families are sufficient if their coverage is reported;
do not provision every supported oracle merely because it is listed upstream.

Inspect any prediction transform: model log-counts may require `exp` or `expm1`,
profile logits may require softmax, and an API may already perform these steps.
Do not transform twice. Preserve both the chosen transformation and the source
module/checkpoint hashes.

Chorus reference percentiles are per-track empirical summaries. Record the
background version, size, score transform and reference population. They are not
project-specific matched-background p-values, FDRs or causal probabilities. A
missing background may prevent a percentile while leaving raw inference usable;
record the two availability states separately. Do not use a Chorus causal-ranking
helper to replace the project's FINEMAP/GCTB evidence.
