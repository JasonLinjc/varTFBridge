#!/usr/bin/env node

const fs = require("fs");
const path = require("path");
const sharp = require("sharp");

if (![7, 8].includes(process.argv.length)) {
  process.stderr.write(
    "Usage: plot_three_cell_fpraw_ldsc_barplot.js K562.tsv GM12878.tsv HepG2.tsv [FPraw|FP10|FP50] output.svg output.png\n",
  );
  process.exit(2);
}

const args = process.argv.slice(2);
const [k562Path, gm12878Path, hepG2Path] = args;
const annotation = args.length === 5 ? "FPraw" : args[3];
const svgPath = args.length === 5 ? args[3] : args[4];
const pngPath = args.length === 5 ? args[4] : args[5];
if (!["FPraw", "FP10", "FP50"].includes(annotation)) {
  throw new Error(`Unsupported annotation: ${annotation}`);
}
const annotationLabel = {
  FPraw: "FPraw",
  FP10: "FP + 10 bp",
  FP50: "FP + 50 bp",
}[annotation];
const cells = ["K562", "GM12878", "HepG2"];
const inputPaths = {
  K562: k562Path,
  GM12878: gm12878Path,
  HepG2: hepG2Path,
};
const colors = {
  K562: "#4E79A7",
  GM12878: "#8064A2",
  HepG2: "#E59D45",
};

const panels = [
  {
    title: "Red-cell and reticulocyte traits",
    traits: [
      "rbc",
      "hgb",
      "hct",
      "mcv",
      "mch",
      "mchc",
      "rdw_cv",
      "mrv",
      "ret",
      "ret_p",
      "irf",
      "hlr",
      "hlr_p",
      "mscv",
    ],
  },
  {
    title: "Platelet traits",
    traits: ["plt", "mpv", "pct", "pdw"],
  },
  {
    title: "White-cell traits",
    traits: [
      "wbc",
      "lym",
      "lym_p",
      "mono",
      "mono_p",
      "neut",
      "neut_p",
      "eo",
      "eo_p",
      "baso",
      "baso_p",
    ],
  },
];

const labels = {
  rbc: "RBC",
  hgb: "HGB",
  hct: "HCT",
  mcv: "MCV",
  mch: "MCH",
  mchc: "MCHC",
  rdw_cv: "RDW-CV",
  mrv: "MRV",
  ret: "RET",
  ret_p: "RET %",
  irf: "IRF",
  hlr: "HLR",
  hlr_p: "HLR %",
  mscv: "MSCV",
  plt: "PLT",
  mpv: "MPV",
  pct: "PCT",
  pdw: "PDW",
  wbc: "WBC",
  lym: "LYM",
  lym_p: "LYM %",
  mono: "MONO",
  mono_p: "MONO %",
  neut: "NEUT",
  neut_p: "NEUT %",
  eo: "EO",
  eo_p: "EO %",
  baso: "BASO",
  baso_p: "BASO %",
};

function escapeXml(value) {
  return String(value)
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;")
    .replaceAll('"', "&quot;");
}

function parseTsv(filePath, cell) {
  const lines = fs.readFileSync(filePath, "utf8").trim().split(/\r?\n/);
  const header = lines[0].split("\t");
  const index = Object.fromEntries(header.map((name, i) => [name, i]));
  const required = [
    "trait",
    "annotation",
    "Enrichment",
    "Enrichment_std_error",
    "Enrichment_p",
  ];
  for (const name of required) {
    if (!(name in index)) throw new Error(`Missing ${name} in ${filePath}`);
  }
  return lines
    .slice(1)
    .map((line) => line.split("\t"))
    .filter((fields) => fields[index.annotation] === annotation)
    .map((fields) => ({
      cell,
      trait: fields[index.trait],
      enrichment: Number(fields[index.Enrichment]),
      se: Number(fields[index.Enrichment_std_error]),
      p: Number(fields[index.Enrichment_p]),
    }));
}

function bhAdjust(rows) {
  const order = rows
    .map((row, i) => ({ i, p: row.p }))
    .sort((a, b) => a.p - b.p);
  let previous = 1;
  for (let j = order.length - 1; j >= 0; j -= 1) {
    const { i, p } = order[j];
    previous = Math.min(previous, (p * order.length) / (j + 1));
    rows[i].q = previous;
  }
}

function niceStep(span, targetTicks = 6) {
  const raw = span / targetTicks;
  const exponent = 10 ** Math.floor(Math.log10(raw));
  const fraction = raw / exponent;
  const niceFraction = fraction <= 1 ? 1 : fraction <= 2 ? 2 : fraction <= 5 ? 5 : 10;
  return niceFraction * exponent;
}

function axisRange(rows) {
  let low = Math.min(0, ...rows.map((row) => row.enrichment - row.se));
  let high = Math.max(1, ...rows.map((row) => row.enrichment + row.se));
  const span = Math.max(10, high - low);
  low -= span * 0.08;
  high += span * 0.12;
  const step = niceStep(high - low);
  return {
    low: Math.floor(low / step) * step,
    high: Math.ceil(high / step) * step,
    step,
  };
}

function formatTick(value) {
  if (Math.abs(value) >= 100) return value.toFixed(0);
  if (Math.abs(value) >= 10) return value.toFixed(0);
  return value.toFixed(1).replace(/\.0$/, "");
}

const rows = cells.flatMap((cell) => parseTsv(inputPaths[cell], cell));
if (rows.length !== 87) {
  throw new Error(`Expected 87 ${annotation} rows, found ${rows.length}`);
}
bhAdjust(rows);
const byKey = new Map(rows.map((row) => [`${row.cell}:${row.trait}`, row]));

const width = 2800;
const height = 1780;
const left = 180;
const right = 80;
const top = 190;
const bottom = 105;
const panelGap = 74;
const panelHeight = (height - top - bottom - panelGap * 2) / 3;
const plotWidth = width - left - right;
const parts = [];

parts.push(
  `<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}">`,
  `<rect width="100%" height="100%" fill="#FFFFFF"/>`,
  `<style>
    text { font-family: Arial, Helvetica, sans-serif; fill: #20242A; }
    .title { font-size: 42px; font-weight: 700; }
    .subtitle { font-size: 22px; fill: #545C66; }
    .panel-title { font-size: 24px; font-weight: 700; }
    .axis { font-size: 17px; fill: #4D5560; }
    .trait { font-size: 18px; font-weight: 600; }
    .legend { font-size: 20px; }
    .sig { font-size: 22px; font-weight: 700; fill: #111111; }
    .footnote { font-size: 18px; fill: #59616C; }
  </style>`,
  `<text x="${left}" y="58" class="title">FOODIE ${annotationLabel} S-LDSC enrichment across three cell lines</text>`,
  `<text x="${left}" y="94" class="subtitle">29 blood traits · EUR_CELL_2020 · N=408,112 · baselineLD v2.2 conditioned</text>`,
);

let legendX = left;
for (const cell of cells) {
  parts.push(
    `<rect x="${legendX}" y="119" width="26" height="20" rx="3" fill="${colors[cell]}"/>`,
    `<text x="${legendX + 37}" y="136" class="legend">${cell}</text>`,
  );
  legendX += cell === "GM12878" ? 190 : 155;
}
parts.push(
  `<text x="${legendX + 20}" y="136" class="legend"><tspan font-weight="700">*</tspan> nominal P&lt;0.05</text>`,
  `<text x="${legendX + 235}" y="136" class="legend"><tspan font-weight="700">●</tspan> BH-FDR q&lt;0.05</text>`,
);

for (let panelIndex = 0; panelIndex < panels.length; panelIndex += 1) {
  const panel = panels[panelIndex];
  const panelTop = top + panelIndex * (panelHeight + panelGap);
  const panelBottom = panelTop + panelHeight;
  const panelRows = panel.traits.flatMap((trait) =>
    cells.map((cell) => byKey.get(`${cell}:${trait}`)),
  );
  const range = axisRange(panelRows);
  const yScale = (value) =>
    panelBottom - ((value - range.low) / (range.high - range.low)) * panelHeight;

  parts.push(
    `<text x="${left}" y="${panelTop - 18}" class="panel-title">${escapeXml(panel.title)}</text>`,
  );

  for (let tick = range.low; tick <= range.high + range.step / 10; tick += range.step) {
    const y = yScale(tick);
    parts.push(
      `<line x1="${left}" y1="${y}" x2="${width - right}" y2="${y}" stroke="#E4E7EB" stroke-width="1"/>`,
      `<text x="${left - 18}" y="${y + 6}" text-anchor="end" class="axis">${formatTick(tick)}</text>`,
    );
  }

  const nullY = yScale(1);
  const zeroY = yScale(0);
  parts.push(
    `<line x1="${left}" y1="${zeroY}" x2="${width - right}" y2="${zeroY}" stroke="#79818B" stroke-width="1.5"/>`,
    `<line x1="${left}" y1="${nullY}" x2="${width - right}" y2="${nullY}" stroke="#333941" stroke-width="2" stroke-dasharray="9 7"/>`,
    `<text x="${width - right - 4}" y="${nullY - 7}" text-anchor="end" class="axis">null = 1</text>`,
  );

  const groupWidth = plotWidth / panel.traits.length;
  const innerWidth = Math.min(groupWidth * 0.78, 145);
  const barGap = 5;
  const barWidth = (innerWidth - barGap * 2) / 3;

  panel.traits.forEach((trait, traitIndex) => {
    const center = left + groupWidth * (traitIndex + 0.5);
    const start = center - innerWidth / 2;
    cells.forEach((cell, cellIndex) => {
      const row = byKey.get(`${cell}:${trait}`);
      const x = start + cellIndex * (barWidth + barGap);
      const valueY = yScale(row.enrichment);
      const rectY = Math.min(valueY, zeroY);
      const rectHeight = Math.max(1.5, Math.abs(valueY - zeroY));
      const errorTop = yScale(row.enrichment + row.se);
      const errorBottom = yScale(row.enrichment - row.se);
      const cap = Math.max(5, barWidth * 0.23);
      const midX = x + barWidth / 2;
      parts.push(
        `<rect x="${x.toFixed(2)}" y="${rectY.toFixed(2)}" width="${barWidth.toFixed(2)}" height="${rectHeight.toFixed(2)}" rx="2" fill="${colors[cell]}" opacity="0.94"/>`,
        `<line x1="${midX.toFixed(2)}" y1="${errorTop.toFixed(2)}" x2="${midX.toFixed(2)}" y2="${errorBottom.toFixed(2)}" stroke="#292E35" stroke-width="2"/>`,
        `<line x1="${(midX - cap).toFixed(2)}" y1="${errorTop.toFixed(2)}" x2="${(midX + cap).toFixed(2)}" y2="${errorTop.toFixed(2)}" stroke="#292E35" stroke-width="2"/>`,
        `<line x1="${(midX - cap).toFixed(2)}" y1="${errorBottom.toFixed(2)}" x2="${(midX + cap).toFixed(2)}" y2="${errorBottom.toFixed(2)}" stroke="#292E35" stroke-width="2"/>`,
      );
      const marker = row.q < 0.05 ? "●" : row.p < 0.05 ? "*" : "";
      if (marker) {
        const markerY = row.enrichment >= 0 ? errorTop - 10 : errorBottom + 25;
        parts.push(
          `<text x="${midX.toFixed(2)}" y="${markerY.toFixed(2)}" text-anchor="middle" class="sig">${marker}</text>`,
        );
      }
    });
    parts.push(
      `<text x="${center.toFixed(2)}" y="${panelBottom + 30}" text-anchor="middle" class="trait">${escapeXml(labels[trait])}</text>`,
    );
  });

  const labelX = 40;
  const labelY = panelTop + panelHeight / 2;
  parts.push(
    `<text x="${labelX}" y="${labelY}" text-anchor="middle" class="axis" transform="rotate(-90 ${labelX} ${labelY})">S-LDSC enrichment ± SE</text>`,
    `<rect x="${left}" y="${panelTop}" width="${plotWidth}" height="${panelHeight}" fill="none" stroke="#BFC5CC" stroke-width="1.2"/>`,
  );
}

parts.push(
  `<text x="${left}" y="${height - 38}" class="footnote">Significance uses the reported enrichment P-value; BH correction is across all 87 ${annotationLabel} cell-line–trait tests. Negative conditional estimates are retained.</text>`,
  `</svg>`,
);

const svg = parts.join("\n");
fs.mkdirSync(path.dirname(svgPath), { recursive: true });
fs.writeFileSync(svgPath, svg);

sharp(Buffer.from(svg))
  .png({ compressionLevel: 9, adaptiveFiltering: true })
  .toFile(pngPath)
  .then(() => {
    process.stdout.write(`Wrote ${svgPath}\nWrote ${pngPath}\n`);
  })
  .catch((error) => {
    process.stderr.write(`${error.stack}\n`);
    process.exit(1);
  });
