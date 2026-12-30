# CRE–gene evidence contract and implementation anchors

## Source discovery

Use manifests and source metadata for the active network. Existing anchors:

- `scripts/prepare_foodie_three_cell_resources.py`: validates ENCODE metadata,
  assembly, released status, DNaseOnly aliases and expression sources. Known
  historical primary accessions are K562 `ENCFF976OKL`, GM12878 `ENCFF978BWG`;
  inspect the actual HepG2 primary/alternative manifest rather than guessing.
- `scripts/build_foodie_regulon_scaffold.py`: builds a GWAS-independent scaffold
  and aggregates transcript TPM by stable Ensembl gene ID with duplicate checks.
- `scripts/audit_tk1_tnpo1_transcripts.py`: useful TSS/RNA/CAGE logic but fixed to
  historical candidates. Parameterize a new isolated copy for a new candidate;
  its legacy manifest omits CAGE library sizes, so record that input separately.
- `scripts/link_foodie_to_encode_re2g.py`: historical extended-rE2G workflow with
  hard-coded accessions and top-gene convenience outputs. Do not treat it as the
  required DNase-only analysis without inspecting and adapting its assumptions.
- `scripts/query_cs210_opentargets.py`, `scripts/collect_cs210_opentargets.py`, and
  `scripts/review_tk1_tnpo1_chains.py`: cached query and signal-selection patterns;
  check fixed paths, trait matching, pagination/completeness and API versions.

Resolve the HPC project root from the [local resource settings](../../../AGENTS.md#local-resource-paths). Three-cell inputs
and source metadata historically reside under `foodie_three_cell_20261020/` and
its `resources_v2/` directory. These are discovery anchors, not an assertion of
current version or availability. Do not export large source tables locally.

## Join semantics

Use stable Ensembl IDs with versioned transcript IDs; preserve display symbols as
annotations. A regulatory edge key includes cell, element coordinates/ID, target
gene/transcript where defined, method and source version. Keep rsIDs as aliases.

BED overlap is `start_a < end_b and start_b < end_a`. For a SNV at 1-based p, the
reference span is `[p-1,p)`. Define indel reference/affected spans explicitly.
Record direct variant–CRE overlap separately from footprint–CRE overlap; a wide
footprint overlapping a CRE does not guarantee the candidate base overlaps it.

For thresholded released links, record the publisher threshold context. Do not
invent a universal rE2G cutoff or interpret its score as fine-mapping PIP.
Deduplicate exact edge copies only; preserve alternative transcripts, CREs and
distinct evidence sources. Compare raw and post-join counts and inspect unexpected
one-to-many growth. Never multiply PIP by the number of duplicate links.

## Evidence boundaries

- rE2G predicts a cell-specific regulatory association; it does not prove the
  variant or TF causes expression change. Retain weak/absent source coverage as
  such rather than replacing it with the nearest gene.
- CAGE supports active transcription initiation, not unique transcript or allele
  attribution. Preserve matched strand, genomic interval, replicate counts,
  normalization and library-size provenance.
- A strand label on a CAGE peak does not establish that its counts were computed
  with strand restriction. Inspect the count-building command. If it aggregated
  both strands, retain that status; use a separate strand-aware CTSS recount before
  calling the quantitative signal same-strand support. Do not extrapolate a
  candidate-only recount to all historical peaks.
- Sum transcript expression only under validated mappings. A missing transcript
  in the quantification annotation is NA, not zero. Track exact-version versus
  stable-ID-only matches. TF/gene expression permits hypotheses, not causal links.
- Open Targets variant-to-gene L2G scores, study-locus PIPs and colocalization
  values answer different questions. A top L2G gene is not automatically a
  colocalized gene. Record matched GWAS phenotype/signal and trait transformation;
  do not combine an unrelated trait's colocalization as if it were the same signal.
- Record QTL molecular phenotype (gene expression, transcript expression, exon,
  splicing), cell/tissue, sample size if available, effect allele and direction.
  LCL evidence does not establish the same effect in K562 or primary erythroid
  cells. Do not flip signs solely because a gene lies on the negative strand.
- A locus or gene perturbation and a TF-wide knockdown have different resolution.
  Preserve assay-level significance and test universe; neither substitutes for
  missing allele-specific occupancy.

## Suggested per-link fields

`variant_key`, `cell`, `footprint_id`, `footprint_source`, `element_id`,
`cre_chrom`, `cre_start0`, `cre_end0`, `direct_variant_overlap`,
`footprint_overlap_type`, `gene_id`, `gene_symbol`, `transcript_id`,
`link_method`, `link_score`, `source_accession`, `source_version`,
`source_sha256`, `tss0`, `strand`, `expression_status`, `tissue`,
`gwas_study_signal`, `qtl_phenotype`, `coloc_method`, `coloc_value`,
`effect_allele`, `effect_direction`, `measurement_status`, `qc_status`,
`competing_explanation`, `interpretation_scope`.

Adapt frozen tables rather than forcing a rewrite. Fields not measured remain
missing with a reason, and any source retrieval failure is retained separately
from measured absence of support.
