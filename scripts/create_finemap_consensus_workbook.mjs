#!/usr/bin/env node

import fs from "node:fs/promises";
import path from "node:path";
import { SpreadsheetFile, Workbook } from "@oai/artifact-tool";

const root = process.cwd();
const resultRoot = path.join(root, "results", "fine_mapping_consensus");
const outputRoot = path.join(root, "outputs", "finemap_consensus_20260906");
const previewRoot = path.join(outputRoot, "previews");
const outputPath = path.join(outputRoot, "varTFBridge_finemap_consensus.xlsx");
await fs.mkdir(previewRoot, { recursive: true });

const numericHeaders = new Set([
  "priority_order", "max_PIP", "A1Effect", "beta", "se", "p",
  "gctb_pip", "susie_pip", "finemap_pip", "rE2G_score",
  "consensus_min_q", "chromosome", "position", "absolute_beta",
  "methods_available_recomputed", "methods_pip_ge_0.1_recomputed",
  "min_available_pip", "mean_available_pip",
  "susie_finemap_pip_difference", "original_priority_order", "variants",
  "gctb_top_pip", "gctb_pip_ge_0.1", "gctb_pip_ge_0.5",
  "gctb_pip_ge_0.9", "susie_top_pip", "susie_pip_ge_0.1",
  "susie_pip_ge_0.5", "susie_pip_ge_0.9", "finemap_top_pip",
  "finemap_pip_ge_0.1", "finemap_pip_ge_0.5", "finemap_pip_ge_0.9",
  "spearman_gctb_susie", "spearman_gctb_finemap",
  "spearman_susie_finemap", "susie_finemap_top_pip_difference",
  "task_id", "prepared", "imputed", "complete", "snpRes_rows",
  "lcs_rows", "gcs_rows"
  , "traits", "loci_planned", "loci_complete", "loci_collected",
  "susie_finemap_same_top_fraction", "median_spearman_susie_finemap",
  "variants_susie_finemap_both_ge_0.1",
  "variants_susie_finemap_both_ge_0.5",
  "strict_consensus_rows_in_k562_foodie", "gctb_loci_compared",
  "wanted_rsids", "matched_gctb_pips"
]);
const booleanHeaders = new Set([
  "K562_matched_ChIP", "H14CORE", "k562_foodie_overlap",
  "reference_K562_ChIP_support", "original_13_candidate",
  "all_available_methods_same_top", "susie_finemap_same_top",
  "reference_activity_supported", "gctb_variant_pips_integrated"
]);

function parseValue(header, value) {
  if (value === "" || value === "nan" || value === "NaN") return null;
  if (booleanHeaders.has(header)) {
    if (["True", "true", "1"].includes(value)) return true;
    if (["False", "false", "0"].includes(value)) return false;
  }
  if (numericHeaders.has(header)) {
    const number = Number(value);
    return Number.isFinite(number) ? number : null;
  }
  return value;
}

async function readTsv(filePath, selectedHeaders = null) {
  const text = (await fs.readFile(filePath, "utf8")).trimEnd();
  const lines = text.split(/\r?\n/);
  const sourceHeaders = lines[0].split("\t");
  const headers = selectedHeaders || sourceHeaders;
  const indexes = headers.map(function (header) {
    const index = sourceHeaders.indexOf(header);
    if (index < 0) throw new Error("Missing " + header + " in " + filePath);
    return index;
  });
  const rows = lines.slice(1).map(function (line) {
    const fields = line.split("\t");
    return indexes.map(function (index, position) {
      return parseValue(headers[position], fields[index] || "");
    });
  });
  return { headers, rows };
}

function columnLetter(number) {
  let value = number;
  let label = "";
  while (value > 0) {
    value -= 1;
    label = String.fromCharCode(65 + (value % 26)) + label;
    value = Math.floor(value / 26);
  }
  return label;
}

function headerColumn(headers, name) {
  const index = headers.indexOf(name);
  if (index < 0) throw new Error("Missing workbook header " + name);
  return columnLetter(index + 1);
}

function addDataSheet(workbook, name, tableName, data) {
  const sheet = workbook.worksheets.add(name);
  const lastColumn = columnLetter(data.headers.length);
  const lastRow = data.rows.length + 1;
  sheet.getRange("A1").write([data.headers].concat(data.rows));
  const table = sheet.tables.add("A1:" + lastColumn + lastRow, true, tableName);
  table.style = "TableStyleMedium2";
  table.showBandedColumns = false;
  table.showFilterButton = true;
  sheet.freezePanes.freezeRows(1);
  sheet.showGridLines = false;
  sheet.getRange("A1:" + lastColumn + lastRow).format.font = {
    name: "Aptos", size: 10
  };
  sheet.getRange("A1:" + lastColumn + "1").format = {
    fill: "#17365D",
    font: { name: "Aptos", size: 10, bold: true, color: "#FFFFFF" },
    wrapText: true,
    verticalAlignment: "center"
  };
  sheet.getRange("A1:" + lastColumn + Math.min(lastRow, 250)).format.autofitColumns();
  return sheet;
}

function setWidth(sheet, headers, name, pixels) {
  const column = headerColumn(headers, name);
  sheet.getRange(column + ":" + column).format.columnWidthPx = pixels;
}

function setNumberFormat(sheet, headers, name, format, rowCount) {
  const column = headerColumn(headers, name);
  if (rowCount > 0) {
    sheet.getRange(column + "2:" + column + (rowCount + 1)).format.numberFormat = format;
  }
}

const consensusHeaders = [
  "panel", "trait", "locus_id", "rsid", "chromosome", "position",
  "effect_allele", "other_allele", "beta", "se", "p", "gctb_pip",
  "gctb_provenance",
  "susie_pip", "finemap_pip", "susie_finemap_tier", "cross_method_tier",
  "methods_available_recomputed", "methods_pip_ge_0.1_recomputed",
  "min_available_pip", "mean_available_pip",
  "susie_finemap_pip_difference", "k562_foodie_overlap",
  "k562_foodie_footprint", "two_oracle_consensus", "consensus_class",
  "consensus_direction", "consensus_min_q", "motif_TF", "motif_change",
  "reference_K562_ChIP_support", "rE2G_top_target_gene", "rE2G_score",
  "original_13_candidate", "original_priority_order"
];
const experimentalHeaders = [
  "priority_order", "experimental_phase", "luciferase_priority", "role",
  "variant_id", "primary_gene_hypothesis", "top_trait", "effect_allele_A1",
  "A1Effect", "max_PIP", "gctb_pip", "susie_pip", "finemap_pip",
  "motif_hypothesis", "K562_matched_ChIP", "H14CORE", "best_local_rE2G",
  "CRISPR", "GTEx_or_coloc", "AlphaGenome_summary", "OpenTargets_summary",
  "literature_status", "recommendation", "mechanistic_confidence",
  "direction_assessment", "panel_source", "k562_foodie_footprint",
  "susie_finemap_tier", "cross_method_tier"
];
const locusHeaders = [
  "panel", "trait", "locus_id", "variants", "gctb_top_variant",
  "gctb_top_pip", "susie_top_variant", "susie_top_pip",
  "finemap_top_variant", "finemap_top_pip", "susie_finemap_same_top",
  "spearman_gctb_susie", "spearman_gctb_finemap",
  "spearman_susie_finemap", "susie_finemap_top_pip_difference",
  "gctb_pip_ge_0.1", "susie_pip_ge_0.1", "finemap_pip_ge_0.1",
  "qc_grade", "qc_flags"
];

const summaryData = await readTsv(path.join(resultRoot, "fine_mapping_qc_summary.tsv"));
const locusData = await readTsv(
  path.join(resultRoot, "fine_mapping_qc_loci.tsv"), locusHeaders
);
const consensusData = await readTsv(
  path.join(resultRoot, "consensus_variants.tsv"), consensusHeaders
);
const experimentalData = await readTsv(
  path.join(resultRoot, "experimental_panel.tsv"), experimentalHeaders
);
const gctbData = await readTsv(
  path.join(resultRoot, "biochemical_gctb_status.tsv")
);
const bloodGctbData = await readTsv(
  path.join(resultRoot, "blood_gctb_trait_coverage.tsv")
);

const workbook = Workbook.create();
const summary = workbook.worksheets.add("Summary");
const locus = addDataSheet(workbook, "Locus QC", "LocusQCTable", locusData);
const consensus = addDataSheet(
  workbook, "Consensus variants", "ConsensusVariantsTable", consensusData
);
const experimental = addDataSheet(
  workbook, "Experimental panel", "ExperimentalPanelTable", experimentalData
);
const gctb = addDataSheet(
  workbook, "Biochemical GCTB", "BiochemicalGCTBTable", gctbData
);
const bloodGctb = addDataSheet(
  workbook, "Blood GCTB coverage", "BloodGCTBCoverageTable", bloodGctbData
);
const methods = workbook.worksheets.add("Methods & definitions");

summary.showGridLines = false;
summary.tabColor = "#17365D";
summary.mergeCells("A1:J2");
summary.getRange("A1").values = [[
  "varTFBridge fine-mapping consensus and experimental priority"
]];
summary.getRange("A1:J2").format = {
  fill: "#17365D",
  font: { name: "Aptos Display", size: 20, bold: true, color: "#FFFFFF" },
  verticalAlignment: "center"
};
summary.mergeCells("A3:J3");
summary.getRange("A3").values = [[
  "29 blood traits + 28 biochemical traits | hg38 | UKB 25K EUR LD | 2026-09-06"
]];
summary.getRange("A3:J3").format = {
  fill: "#D9EAF7",
  font: { name: "Aptos", size: 11, italic: true, color: "#17365D" }
};

const compactHeaders = [
  "panel", "traits", "loci_complete", "loci_planned",
  "susie_finemap_same_top_fraction", "median_spearman_susie_finemap",
  "variants_susie_finemap_both_ge_0.1",
  "variants_susie_finemap_both_ge_0.5",
  "strict_consensus_rows_in_k562_foodie",
  "gctb_loci_compared"
];
const compactLabels = [
  "Panel", "Traits with loci", "Complete loci", "Planned loci",
  "Same lead fraction", "Median PIP rank rho", "Both PIP >= 0.1",
  "Both PIP >= 0.5", "Strict rows in K562 FP", "GCTB loci compared"
];
const compactIndexes = compactHeaders.map(function (header) {
  return summaryData.headers.indexOf(header);
});
const compactRows = summaryData.rows.map(function (row) {
  return compactIndexes.map(function (index) { return row[index]; });
});
summary.getRange("A5").write([compactLabels].concat(compactRows));
const summaryTable = summary.tables.add("A5:J7", true, "PanelSummaryTable");
summaryTable.style = "TableStyleMedium2";
summary.getRange("A5:J7").format.font = { name: "Aptos", size: 10 };
summary.getRange("A5:J5").format.wrapText = true;
summary.getRange("A5:J5").format.rowHeightPx = 44;
summary.getRange("E6:E7").format.numberFormat = "0.0%";
summary.getRange("F6:F7").format.numberFormat = "0.000";
summary.getRange("B6:D7").format.numberFormat = "#,##0";
summary.getRange("G6:I7").format.numberFormat = "#,##0";

summary.getRange("A10:B10").values = [["Experimental subset", "Count"]];
summary.getRange("A11:A14").values = [
  ["Phase 1 core"], ["Phase 1 extensions"],
  ["Original K562 panel"], ["Biochemical reserves"]
];
const phaseCol = headerColumn(experimentalHeaders, "experimental_phase");
const sourceCol = headerColumn(experimentalHeaders, "panel_source");
const expLastRow = experimentalData.rows.length + 1;
summary.getRange("B11:B14").formulas = [
  ["=COUNTIF('Experimental panel'!$" + phaseCol + "$2:$" + phaseCol + "$" + expLastRow + ",\"phase_1_core\")"],
  ["=COUNTIF('Experimental panel'!$" + phaseCol + "$2:$" + phaseCol + "$" + expLastRow + ",\"phase_1_extension\")"],
  ["=COUNTIF('Experimental panel'!$" + sourceCol + "$2:$" + sourceCol + "$" + expLastRow + ",\"original_13_k562\")"],
  ["=COUNTIF('Experimental panel'!$" + phaseCol + "$2:$" + phaseCol + "$" + expLastRow + ",\"reserve_after_k562_rescoring\")"]
];
summary.getRange("A10:B10").format = {
  fill: "#17365D",
  font: { name: "Aptos", size: 11, bold: true, color: "#FFFFFF" }
};
summary.getRange("A10:B14").format.borders = {
  preset: "all", style: "thin", color: "#B8C6D1"
};

summary.mergeCells("D10:J10");
summary.getRange("D10").values = [["Decision summary"]];
summary.getRange("D10:J10").format = {
  fill: "#17365D",
  font: { name: "Aptos", size: 11, bold: true, color: "#FFFFFF" }
};
summary.mergeCells("D11:J12");
summary.getRange("D11").values = [[
  "Use the 13 K562 candidates as the principal luciferase panel. Prioritize rs79548834, rs144204502, rs140674337, rs4332427, and positive-control rs187500777 in the first batch."
]];
summary.mergeCells("D13:J14");
summary.getRange("D13").values = [[
  "Add rs10749636 and rs10898910 as blood benchmark extensions. Keep rs174538 and rs2952293 as biochemical reserves until K562 motif and target evidence is stronger."
]];
summary.getRange("D11:J14").format = {
  fill: "#F3F7FA",
  font: { name: "Aptos", size: 11, color: "#203040" },
  wrapText: true,
  verticalAlignment: "center",
  borders: { preset: "all", style: "thin", color: "#B8C6D1" }
};

summary.mergeCells("A17:J17");
summary.getRange("A17").values = [["Interpretation guardrails"]];
summary.getRange("A17:J17").format = {
  fill: "#C65911",
  font: { name: "Aptos", size: 11, bold: true, color: "#FFFFFF" }
};
summary.mergeCells("A18:J20");
summary.getRange("A18").values = [[
  "PIP is a causal-probability measure, not an effect size. Blood beta is a standardized working effect reconstructed as Z/sqrt(N); biochemical beta scales differ by trait. FOODIE overlap, sequence models, motif disruption, rE2G, CRISPR, and colocalization remain separate evidence layers."
]];
summary.getRange("A18:J20").format = {
  fill: "#FFF2CC",
  font: { name: "Aptos", size: 11, color: "#5B3A00" },
  wrapText: true,
  verticalAlignment: "center"
};
summary.getRange("A:A").format.columnWidthPx = 190;
summary.getRange("B:C").format.columnWidthPx = 105;
summary.getRange("D:D").format.columnWidthPx = 105;
summary.getRange("E:F").format.columnWidthPx = 145;
summary.getRange("G:I").format.columnWidthPx = 135;
summary.getRange("J:J").format.columnWidthPx = 125;
summary.getRange("A1:J2").format.rowHeightPx = 34;
summary.getRange("D11:J14").format.rowHeightPx = 35;
summary.getRange("A18:J20").format.rowHeightPx = 35;
summary.freezePanes.freezeRows(5);

for (const item of [
  [locus, locusHeaders, locusData.rows.length],
  [consensus, consensusHeaders, consensusData.rows.length],
  [experimental, experimentalHeaders, experimentalData.rows.length]
]) {
  const sheet = item[0];
  const headers = item[1];
  const rowCount = item[2];
  for (const name of headers) {
    if ((name.includes("pip") || name === "max_PIP" || name === "rE2G_score") &&
        numericHeaders.has(name)) {
      setNumberFormat(sheet, headers, name, "0.000", rowCount);
    }
  }
}
setNumberFormat(consensus, consensusHeaders, "beta", "0.000000", consensusData.rows.length);
setNumberFormat(consensus, consensusHeaders, "se", "0.000000", consensusData.rows.length);
setNumberFormat(consensus, consensusHeaders, "p", "0.00E+00", consensusData.rows.length);
setNumberFormat(experimental, experimentalHeaders, "A1Effect", "0.000000", experimentalData.rows.length);
setNumberFormat(experimental, experimentalHeaders, "max_PIP", "0.000", experimentalData.rows.length);

setWidth(locus, locusHeaders, "locus_id", 330);
setWidth(locus, locusHeaders, "qc_flags", 320);
for (const name of ["trait", "k562_foodie_footprint", "two_oracle_consensus"]) {
  setWidth(consensus, consensusHeaders, name, 190);
}
setWidth(consensus, consensusHeaders, "locus_id", 330);
for (const name of ["trait", "variant_id", "top_trait", "experimental_phase", "luciferase_priority"]) {
  if (experimentalHeaders.includes(name)) {
    setWidth(experimental, experimentalHeaders, name, name === "variant_id" ? 120 : 170);
  }
}
setWidth(experimental, experimentalHeaders, "primary_gene_hypothesis", 190);
setWidth(experimental, experimentalHeaders, "motif_hypothesis", 220);
for (const name of [
  "CRISPR", "GTEx_or_coloc", "AlphaGenome_summary", "OpenTargets_summary",
  "literature_status", "recommendation", "mechanistic_confidence",
  "direction_assessment"
]) {
  setWidth(experimental, experimentalHeaders, name, 300);
  const column = headerColumn(experimentalHeaders, name);
  experimental.getRange(column + "2:" + column + (experimentalData.rows.length + 1)).format.wrapText = true;
}
experimental.getRange(
  "A2:" + columnLetter(experimentalHeaders.length) + (experimentalData.rows.length + 1)
).format.rowHeightPx = 46;

const gradeCol = headerColumn(locusHeaders, "qc_grade");
locus.getRange(gradeCol + "2:" + gradeCol + (locusData.rows.length + 1))
  .conditionalFormats.add("containsText", {
    text: "discordant",
    format: { fill: "#F4CCCC", font: { color: "#9C0006", bold: true } }
  });
locus.getRange(gradeCol + "2:" + gradeCol + (locusData.rows.length + 1))
  .conditionalFormats.add("containsText", {
    text: "concordant",
    format: { fill: "#D9EAD3", font: { color: "#274E13", bold: true } }
  });
for (const name of ["gctb_pip", "susie_pip", "finemap_pip"]) {
  const column = headerColumn(consensusHeaders, name);
  consensus.getRange(column + "2:" + column + (consensusData.rows.length + 1))
    .conditionalFormats.add("colorScale", {
      colors: ["#FCE8E6", "#FFF2CC", "#D9EAD3"],
      thresholds: ["min", { type: "percentile", value: 50 }, "max"]
    });
}

methods.showGridLines = false;
methods.mergeCells("A1:D2");
methods.getRange("A1").values = [["Methods, thresholds, and interpretation"]];
methods.getRange("A1:D2").format = {
  fill: "#17365D",
  font: { name: "Aptos Display", size: 18, bold: true, color: "#FFFFFF" },
  verticalAlignment: "center"
};
const definitions = [
  ["Field / rule", "Definition", "Use", "Do not infer"],
  ["SuSiE / FINEMAP", "Uniform-prior locus fine-mapping using the same hg38 UKB 25K EUR LD reference.", "Primary method-comparison benchmark.", "Agreement does not prove biological function."],
  ["Blood GCTB", "Existing 15-trait GCTB GWFM results used official hg19 GCTB LD; output coordinates were lifted to hg38 and PIPs were joined by rsID.", "Independent historical comparator for 45/87 loci.", "Not a matched rerun with the hg38 UKB 25K LD panel."],
  ["Biochemical GCTB", "Genome-wide fine-mapping with annotation-informed priors and the hg38 coordinate view of the official 13M reference.", "Independent comparator for all eligible biochemical loci.", "Do not compare calibration as if priors were identical."],
  ["high_both_ge_0.5", "SuSiE PIP >= 0.5 and FINEMAP PIP >= 0.5.", "High statistical consensus.", "Not equivalent to a validated mechanism."],
  ["supported_both_ge_0.1", "SuSiE PIP >= 0.1 and FINEMAP PIP >= 0.1.", "Cross-method supported candidate.", "Not necessarily a one-variant credible set."],
  ["K562 FOODIE overlap", "Variant falls inside a new K562 FOODIE footprint.", "Cell-context regulatory prior.", "Not another posterior probability."],
  ["Sequence-oracle consensus", "Agreement among ChromBPNet, Cherimoya, and AlphaGenome-derived evidence.", "Predicts allele-dependent direction.", "Does not independently assign a target gene."],
  ["rE2G / CRISPR / coloc", "Element-to-gene, perturbation, and shared-signal evidence retained separately.", "Strengthens target assignment.", "None alone proves the full causal chain."],
  ["Blood beta", "Working beta = Z/sqrt(408112); SE = 1/sqrt(408112).", "Preserves the fine-mapping Z-score.", "Not the original clinical measurement unit."],
  ["Biochemical beta", "Source effect size and allele orientation used by the benchmark.", "Within-trait direction/effect.", "Do not rank differently scaled traits without standardization."],
  ["Luciferase", "Allelic reporter assay outside the endogenous chromosome.", "Validates sequence-dependent activity.", "Does not prove endogenous TF occupancy or target regulation."]
];
methods.getRange("A4").write(definitions);
const methodsTable = methods.tables.add("A4:D15", true, "DefinitionsTable");
methodsTable.style = "TableStyleMedium2";
methods.getRange("A4:D15").format = {
  font: { name: "Aptos", size: 11 },
  wrapText: true,
  verticalAlignment: "top"
};
methods.getRange("A:A").format.columnWidthPx = 210;
methods.getRange("B:D").format.columnWidthPx = 330;
methods.getRange("A5:D15").format.rowHeightPx = 58;
methods.freezePanes.freezeRows(4);

for (const name of ["snpRes_rows", "lcs_rows", "gcs_rows"]) {
  setNumberFormat(gctb, gctbData.headers, name, "#,##0", gctbData.rows.length);
}
for (const name of ["wanted_rsids", "matched_gctb_pips"]) {
  setNumberFormat(bloodGctb, bloodGctbData.headers, name, "#,##0", bloodGctbData.rows.length);
}
setWidth(bloodGctb, bloodGctbData.headers, "benchmark_trait", 270);
setWidth(bloodGctb, bloodGctbData.headers, "source_file", 460);
setWidth(bloodGctb, bloodGctbData.headers, "provenance", 380);

const inspection = await workbook.inspect({
  kind: "workbook,sheet,table",
  maxChars: 9000,
  tableMaxRows: 5,
  tableMaxCols: 10,
  tableMaxCellChars: 80
});
console.log(inspection.ndjson);
const errorScan = await workbook.inspect({
  kind: "match",
  searchTerm: "#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A|#NUM!|#NULL!|#SPILL!|#CALC!",
  options: { useRegex: true, maxResults: 300 },
  summary: "final formula error scan"
});
console.log(errorScan.ndjson);

const previews = [
  ["Summary", "A1:J20", "summary.png"],
  ["Locus QC", "A1:T22", "locus_qc.png"],
  ["Consensus variants", "A1:AH20", "consensus_variants.png"],
  ["Experimental panel", "A1:AC18", "experimental_panel.png"],
  ["Biochemical GCTB", "A1:H29", "biochemical_gctb.png"],
  ["Blood GCTB coverage", "A1:F16", "blood_gctb_coverage.png"],
  ["Methods & definitions", "A1:D15", "methods_definitions.png"]
];
for (const item of previews) {
  const preview = await workbook.render({
    sheetName: item[0], range: item[1], scale: 1, format: "png"
  });
  await fs.writeFile(
    path.join(previewRoot, item[2]),
    new Uint8Array(await preview.arrayBuffer())
  );
}
const xlsx = await SpreadsheetFile.exportXlsx(workbook);
await xlsx.save(outputPath);
console.log("Saved " + outputPath);
