#!/usr/bin/env python3
"""Evaluate rare variant-TF-Gene-Trait links against known biology.

Combines multiple evidence layers:
  1. Burden test & leave-one-out driver analysis
  2. TF binding changes (JASPAR motif scanning)
  3. Common variant co-localization at the same FOODIE footprint
  4. K562 ChIP-seq co-localization (clustered + ENCODE4)
  5. AlphaGenome variant effect predictions (H3K27ac, ATAC, TF ChIP)
  6. Pathway membership (MSigDB GO/curated)
  7. CRISPR perturbation benchmark
  8. Literature knowledge base

Classifies each link as Known / Partially Known / Novel and scores discovery priority.
Generates an interactive Plotly HTML5 report.
"""

import json
import os

import pandas as pd

# ── Paths ────────────────────────────────────────────────────────────────────
RAREVAR_LINKAGE = "results/K562_rarevar2grn.csv"
RAREVAR_ALPHAG_SCORES = "results/alphag_scores/K562_rarevar_alphag_scores_K562.tsv"
CREDIBLE_SET_DIR = "data/GWFM_erythroids/credible_set_snpRes"
COMVAR_GRN = "results/K562_comvar2grn.csv"
GO_GMT = "data/GSEA_MSigDB/c5.go.v2025.1.Hs.symbols.gmt"
C2_GMT = "data/GSEA_MSigDB/c2.all.v2025.1.Hs.symbols.gmt"
CHIP_BED = "data/TF_ChIP/encRegTfbsClusteredWithCells.K562.hg38.bed"
ENCODE2_DIR = "data/TF_ChIP/K562_narrowPeak/ENCODE2"
ENCODE3_DIR = "data/TF_ChIP/K562_narrowPeak/ENCODE3"
ENCODE4_DIR = "data/TF_ChIP/K562_narrowPeak/ENCODE4"
CRISPR_DATA = "data/CRISPR/EPCrisprBenchmark_ensemble_data_GRCh38.tsv.gz"
GENE_INFO = "data/gene_expr/Ensembl_v65.Gencode_v10.ENSG.gene_info.txt"
GTEX_EQTL = "data/GTEx/GTEx_30tissues_hg38.SUSIE.cs.expressedTPM1.tsv.gz"
TF_EXPR = "data/gene_expr/TF_K562_GM12878_expression.csv"
OPENTARGETS_GWAS = "results/opentargets/full_839_opentargets_gwas.csv"
OUT_HTML = "results/K562_rarevar_discovery_report.html"
OUT_CSV = "results/K562_rarevar_biology_assessment.csv"

# ── Erythroid keyword patterns for GMT filtering ─────────────────────────────
ERYTHROID_KEYWORDS = [
    "ERYTHRO", "HEMATOPOIETIC", "MYELOID", "RED_BLOOD", "HEMOGLOBIN",
    "IRON_HOMEOSTASIS", "IRON_ION", "HEME_BIOSYNTHETIC", "HEME_METABOLIC",
    "MEGAKARYOCYTE", "PLATELET", "RETICULOCYTE", "GLOBIN",
]

# ── Literature references (verified PMIDs) ───────────────────────────────────
LITERATURE_REFS = {
    "GATA1": [
        {"authors": "Cantor AB, Orkin SH", "year": 2002,
         "title": "Transcriptional regulation of erythropoiesis: an affair involving multiple partners",
         "journal": "Oncogene", "pmid": "12032775"},
        {"authors": "Fujiwara T, O'Geen H, Keles S, et al.", "year": 2009,
         "title": "Discovering hematopoietic mechanisms through genome-wide analysis of GATA factor chromatin occupancy",
         "journal": "Mol Cell", "pmid": "19941826"},
    ],
    "GATA1::TAL1": [
        {"authors": "Cheng Y, Wu W, Kumar SA, et al.", "year": 2009,
         "title": "Erythroid GATA1 function revealed by genome-wide analysis of transcription factor occupancy, histone modifications, and mRNA expression",
         "journal": "Genome Res", "pmid": "19887574"},
        {"authors": "Wadman IA, Osada H, Grutz GG, et al.", "year": 1997,
         "title": "The LIM-only protein Lmo2 is a bridging molecule assembling an erythroid, DNA-binding complex which includes the TAL1, E47, GATA-1 and Ldb1 proteins",
         "journal": "EMBO J", "pmid": "9214632"},
    ],
    "KLF1": [
        {"authors": "Tallack MR, Whitington T, Yuen WS, et al.", "year": 2010,
         "title": "A global role for KLF1 in erythropoiesis revealed by ChIP-seq in primary erythroid cells",
         "journal": "Genome Res", "pmid": "20508144"},
        {"authors": "Siatecka M, Bieker JJ", "year": 2011,
         "title": "The multifunctional role of EKLF/KLF1 during erythropoiesis",
         "journal": "Blood", "pmid": "21613252"},
    ],
    "GATA2": [
        {"authors": "Bresnick EH, Katsumura KR, Lee HY, et al.", "year": 2012,
         "title": "Master regulatory GATA transcription factors: mechanistic principles and emerging links to hematologic malignancies",
         "journal": "Nucleic Acids Res", "pmid": "22492510"},
        {"authors": "Grass JA, Boyer ME, Pal S, et al.", "year": 2003,
         "title": "GATA-1-dependent transcriptional repression of GATA-2 via disruption of positive autoregulation and domain-wide chromatin remodeling",
         "journal": "Proc Natl Acad Sci USA", "pmid": "12857952"},
    ],
    "TAL1": [
        {"authors": "Kassouf MT, Hughes JR, Taylor S, et al.", "year": 2010,
         "title": "Genome-wide identification of TAL1's functional targets: insights into its mechanisms of action in primary erythroid cells",
         "journal": "Genome Res", "pmid": "20566737"},
    ],
    "NFE2": [
        {"authors": "Andrews NC, Erdjument-Bromage H, Davidson MB, et al.", "year": 1993,
         "title": "Erythroid transcription factor NF-E2 is a haematopoietic-specific basic-leucine zipper protein",
         "journal": "Nature", "pmid": "8469283"},
    ],
    "CTCF": [
        {"authors": "Splinter E, Heath H, Kooren J, et al.", "year": 2006,
         "title": "CTCF mediates long-range chromatin looping and local histone modification in the beta-globin locus",
         "journal": "Genes Dev", "pmid": "16951251"},
    ],
    "ID2": [
        {"authors": "Ji M, Li H, Suh HC, et al.", "year": 2008,
         "title": "Id2 intrinsically regulates lymphoid and erythroid development via interaction with different target proteins",
         "journal": "Blood", "pmid": "18523151"},
    ],
    "EGLN1": [
        {"authors": "Percy MJ, Zhao Q, Flores A, et al.", "year": 2006,
         "title": "A family with erythrocytosis establishes a role for prolyl hydroxylase domain protein 2 in oxygen homeostasis",
         "journal": "Proc Natl Acad Sci USA", "pmid": "16407130"},
        {"authors": "Haase VH", "year": 2013,
         "title": "Regulation of erythropoiesis by hypoxia-inducible factors",
         "journal": "Blood Rev", "pmid": "23291219"},
    ],
    "FTH1": [
        {"authors": "Muckenthaler MU, Rivella S, Hentze MW, Galy B", "year": 2017,
         "title": "A Red Carpet for Iron Metabolism",
         "journal": "Cell", "pmid": "28129536"},
    ],
    "CCND3": [
        {"authors": "Sankaran VG, Ludwig LS, Sicinska E, et al.", "year": 2012,
         "title": "Cyclin D3 coordinates the cell cycle during differentiation to regulate erythrocyte size and number",
         "journal": "Genes Dev", "pmid": "22929040"},
    ],
    "SP1": [
        {"authors": "Gillemans N, Tewari R, Lindeboom F, et al.", "year": 1998,
         "title": "Altered DNA-binding specificity mutants of EKLF and Sp1 show that EKLF is an activator of the beta-globin locus control region in vivo",
         "journal": "Genes Dev", "pmid": "9744863"},
    ],
}

# ── Curated literature knowledge base ────────────────────────────────────────
KNOWN_TF_TARGETS = {
    "GATA1": {"CCND3", "ANK1", "GYPA", "GYPB", "SLC4A1", "EPB41", "EPB42",
              "ALAS2", "HBB", "HBD", "HBA1", "HBA2", "AHSP", "KLF1", "NFE2",
              "ZFPM1", "GFI1B", "BCL2L1", "EPOR", "TAL1", "LMO2", "HEMGN",
              "TRIM10", "TRIM58", "SPTA1", "SPTB", "ADD2", "SLC25A37",
              "RHAG", "RHD", "RHCE", "KEL", "GYPC", "XK", "DMTN", "TMOD1"},
    "GATA1::TAL1": {"CCND3", "ANK1", "GYPA", "SLC4A1", "EPB41", "ALAS2",
                    "HBB", "HBA1", "KLF1", "NFE2", "GFI1B", "EPOR", "HEMGN",
                    "ITGA2B", "MYB", "LMO2", "LDB1", "ETO2"},
    "KLF1": {"BCL11A", "HBB", "HBD", "HBA1", "HBA2", "SLC4A1", "AHSP",
             "ALAS2", "EPB49", "DMTN", "ADD2", "SLC25A37", "GYPA", "GYPB",
             "TFR2", "E2F2", "E2F4", "CCND3"},
    "GATA2": {"KIT", "GATA1", "TAL1", "LMO2", "CEBPA", "PU1", "RUNX1",
              "MYB", "GFI1B", "IKZF1", "ETV6"},
    "TAL1": {"CCND3", "GYPA", "KLF1", "NFE2", "GATA1", "EPB41", "ALAS2",
             "HBB", "GFI1B", "EPOR", "LMO2", "ETO2"},
    "NFE2": {"HBB", "HBD", "HBA1", "HBA2", "ALAS2", "SLC25A37"},
    "MYB": {"KIT", "FLT3", "GATA2", "BCL2", "MYC", "CCND1", "CDK6"},
    "SP1": {"GYPA", "EPB41", "SLC4A1", "ALAS2", "EPOR", "GATA1", "KLF1"},
    "EGR1": {"CDKN1A", "PTEN", "TP53", "BCL2", "FOS"},
    "CTCF": {"HBB", "HBD", "HBA1", "HBA2", "MYC", "CCND1", "BCL11A"},
    "NRF1": {"TFAM", "CYTB", "COX4I1", "ATP5A1"},
    "REST": {"SYN1", "SNAP25", "BDNF", "SCN1A"},
}

ERYTHROID_GENES = {
    "GATA1", "GATA2", "TAL1", "KLF1", "NFE2", "GFI1B", "ZFPM1", "LMO2",
    "LDB1", "MYB", "EPOR",
    "HBB", "HBD", "HBA1", "HBA2", "ALAS2", "FECH", "HMBS", "PPOX", "UROS",
    "UROD", "CPOX", "ALAD",
    "ANK1", "SPTA1", "SPTB", "SLC4A1", "EPB41", "EPB42", "GYPA", "GYPB",
    "GYPC", "ADD2", "DMTN", "TMOD1", "RHAG", "RHD", "RHCE",
    "TFR1", "TFR2", "FTH1", "FTL", "SLC40A1", "SLC25A37", "SLC25A28",
    "STEAP3", "ALAS2", "ABCB10",
    "CCND3", "CDK6", "CDK4", "RB1", "E2F2", "E2F4", "CDKN1A", "CDKN1B",
    "KIT", "JAK2", "STAT5A", "STAT5B", "EPO", "EPOR", "BCL2L1", "BCL11A",
    "AHSP", "HEMGN", "TRIM10", "TRIM58", "ID2", "EGLN1", "HIF1A",
    "SLC11A2", "ABCB4",
}

ERYTHROID_TFS = {
    "GATA1", "GATA1::TAL1", "GATA2", "GATA3", "TAL1", "KLF1", "KLF3",
    "NFE2", "GFI1B", "ZFPM1", "LMO2", "LDB1", "MYB", "SP1", "EGR1",
    "CTCF", "NRF1", "REST", "IKZF1", "IKZF3", "ETV6", "RUNX1",
    "EPAS1",
}


# ── Helper functions ─────────────────────────────────────────────────────────

def load_gmt(path, keywords):
    gene_sets = {}
    with open(path) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            name = parts[0]
            if any(kw in name.upper() for kw in keywords):
                gene_sets[name] = set(parts[2:])
    return gene_sets


def check_pathway_membership(gene, go_sets, c2_sets):
    hits = []
    for name, genes in go_sets.items():
        if gene.upper() in {g.upper() for g in genes}:
            hits.append(name)
    for name, genes in c2_sets.items():
        if gene.upper() in {g.upper() for g in genes}:
            hits.append(name)
    return hits


def load_chip_peaks(path):
    peaks = {}
    with open(path) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            chrom, start, end, tf = parts[0], int(parts[1]), int(parts[2]), parts[3]
            score = int(parts[4]) if len(parts) > 4 else 0
            peaks.setdefault(tf, []).append((chrom, start, end, score))
    return peaks


def load_gene_tss(path):
    tss = {}
    with open(path) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) < 7:
                continue
            chrom = f"chr{parts[1]}"
            start, end, strand = int(parts[2]), int(parts[3]), int(parts[4])
            gene = parts[6]
            tss_pos = start if strand == 1 else end
            tss[gene] = (chrom, tss_pos)
    return tss


def check_chip_at_position(tf_name, chrom, pos, chip_peaks, window=5000):
    tf_parts = tf_name.split("::") if "::" in tf_name else [tf_name]
    for tf in tf_parts:
        if tf not in chip_peaks:
            continue
        for pk in chip_peaks[tf]:
            pk_chrom, pk_start, pk_end = pk[0], pk[1], pk[2]
            if pk_chrom == chrom and pk_end >= pos - window and pk_start <= pos + window:
                return True
    return False


def annotate_clustered_chip(chrom, pos, chip_peaks):
    """Find ALL TFs with clustered ChIP peaks directly overlapping the variant."""
    hits = []
    for tf, peak_list in chip_peaks.items():
        for pk in peak_list:
            pk_chrom, pk_start, pk_end, pk_score = pk[0], pk[1], pk[2], pk[3]
            if pk_chrom == chrom and pk_start <= pos < pk_end:
                hits.append((tf, pk_score))
                break
    hits.sort(key=lambda x: -x[1])
    return hits


def load_encode4_narrowpeak(dir_path):
    """Load all ENCODE4 narrowPeak BED files into memory."""
    import gzip
    import glob
    peaks = {}
    files = sorted(glob.glob(os.path.join(dir_path, "*.bed.gz")))
    for fpath in files:
        tf_name = os.path.basename(fpath).split("_")[0]
        tf_peaks = []
        with gzip.open(fpath, "rt") as fh:
            for line in fh:
                parts = line.strip().split("\t")
                chrom = parts[0]
                start, end = int(parts[1]), int(parts[2])
                signal = float(parts[6])
                tf_peaks.append((chrom, start, end, signal))
        peaks[tf_name] = tf_peaks
    return peaks


def annotate_encode4_chip(chrom, pos, encode4_peaks):
    """Find ALL ENCODE4 TFs with narrowPeak directly overlapping the variant."""
    hits = []
    for tf, peak_list in encode4_peaks.items():
        for pk_chrom, pk_start, pk_end, pk_signal in peak_list:
            if pk_chrom == chrom and pk_start <= pos < pk_end:
                hits.append((tf, round(pk_signal, 1)))
                break
    hits.sort(key=lambda x: -x[1])
    return hits


def load_crispr_data(path):
    """Load CRISPR perturbation benchmark data (K562 enhancer-gene pairs)."""
    return pd.read_csv(path, sep="\t")


def annotate_crispr(chrom, pos, target_gene, crispr_df):
    """Check if variant falls within a CRISPR-tested enhancer region."""
    overlaps = crispr_df[
        (crispr_df["chrom"] == chrom)
        & (crispr_df["chromStart"] <= pos)
        & (crispr_df["chromEnd"] >= pos)
    ]
    if len(overlaps) == 0:
        return {
            "crispr_tested": False, "crispr_gene_concordant": False,
            "crispr_summary": "", "crispr_best_pval": None,
            "crispr_best_effect": None,
        }
    conc_sig = overlaps[
        (overlaps["measuredGeneSymbol"] == target_gene) & overlaps["Significant"]
    ]
    if len(conc_sig) > 0:
        best = conc_sig.sort_values("pValueAdjusted").iloc[0]
        summary = (
            f"{target_gene}(ES={best['EffectSize']:.3f},"
            f"p={best['pValueAdjusted']:.1e},{best['Dataset']})"
        )
        return {
            "crispr_tested": True, "crispr_gene_concordant": True,
            "crispr_summary": summary,
            "crispr_best_pval": best["pValueAdjusted"],
            "crispr_best_effect": best["EffectSize"],
        }
    conc = overlaps[overlaps["measuredGeneSymbol"] == target_gene]
    if len(conc) > 0:
        best = conc.sort_values("pValueAdjusted").iloc[0]
        summary = (
            f"{target_gene}(ES={best['EffectSize']:.3f},"
            f"p={best['pValueAdjusted']:.1e},NS,{best['Dataset']})"
        )
        return {
            "crispr_tested": True, "crispr_gene_concordant": False,
            "crispr_summary": summary,
            "crispr_best_pval": best["pValueAdjusted"],
            "crispr_best_effect": best["EffectSize"],
        }
    n_genes = overlaps["measuredGeneSymbol"].nunique()
    sig_genes = overlaps[overlaps["Significant"]]["measuredGeneSymbol"].unique()
    parts = []
    if len(sig_genes) > 0:
        parts.append(f"sig:{';'.join(sig_genes[:3])}")
    parts.append(f"{n_genes} genes tested, not {target_gene}")
    return {
        "crispr_tested": True, "crispr_gene_concordant": False,
        "crispr_summary": ", ".join(parts),
        "crispr_best_pval": None, "crispr_best_effect": None,
    }


def classify_novelty(tf_gene_in_kb, gene_in_erythroid_genes, in_pathway, tf_is_erythroid):
    if tf_gene_in_kb:
        return "Known"
    elif gene_in_erythroid_genes or in_pathway:
        return "Partially Known"
    else:
        return "Novel"


def get_relevant_refs(row):
    refs = set()
    gene = row.get("TargetGene", "")
    tf_str = str(row.get("functional_TFs", ""))
    if gene in LITERATURE_REFS:
        for ref in LITERATURE_REFS[gene]:
            refs.add(ref["pmid"])
    if tf_str and tf_str != "nan":
        for entry in tf_str.split(";"):
            tf = entry.split("(")[0].strip()
            if tf in LITERATURE_REFS:
                for ref in LITERATURE_REFS[tf]:
                    refs.add(ref["pmid"])
            for part in tf.split("::"):
                if part in LITERATURE_REFS:
                    for ref in LITERATURE_REFS[part]:
                        refs.add(ref["pmid"])
    return refs


def build_references_html():
    ref_rows = []
    seen = set()
    for topic, refs in LITERATURE_REFS.items():
        for ref in refs:
            if ref["pmid"] in seen:
                continue
            seen.add(ref["pmid"])
            ref_rows.append(
                f'<tr><td style="white-space:nowrap"><strong>{topic}</strong></td>'
                f'<td>{ref["authors"]} ({ref["year"]}). '
                f'"{ref["title"]}." <em>{ref["journal"]}</em>.</td>'
                f'<td><a href="https://pubmed.ncbi.nlm.nih.gov/{ref["pmid"]}/" '
                f'target="_blank">PMID:{ref["pmid"]}</a></td></tr>'
            )
    return "\n".join(ref_rows)


def get_tf_family(tf_str):
    """Classify TFs into families for grouping."""
    families = set()
    if pd.isna(tf_str) or tf_str == "nan":
        return ""
    for entry in str(tf_str).split(";"):
        tf = entry.split("(")[0].strip()
        if "::" in tf:
            for part in tf.split("::"):
                families.add(_tf_to_family(part))
        else:
            families.add(_tf_to_family(tf))
    return "; ".join(sorted(families - {""}))


def _tf_to_family(tf):
    if tf.startswith("KLF"):
        return "KLF"
    elif tf.startswith("GATA"):
        return "GATA"
    elif tf.startswith("SP") and len(tf) <= 3:
        return "SP"
    elif tf.startswith("EGR"):
        return "EGR"
    elif tf.startswith("ZNF") or tf.startswith("ZSCAN") or tf.startswith("ZBTB"):
        return "ZNF/ZF"
    elif tf.startswith("TFAP2"):
        return "AP-2"
    elif tf.startswith("NF"):
        return "NF"
    elif tf in ("CTCF", "CTCFL"):
        return "CTCF"
    elif tf in ("TAL1", "LMO2", "LDB1"):
        return "TAL1 complex"
    elif tf.startswith("ZIC"):
        return "ZIC"
    elif tf == "REST":
        return "REST"
    elif tf.startswith("PLAG"):
        return "PLAG"
    elif tf.startswith("ELK") or tf.startswith("ETV") or tf.startswith("ELF"):
        return "ETS"
    elif tf.startswith("ESR") or tf.startswith("THRB") or tf.startswith("RARG"):
        return "Nuclear receptor"
    elif tf.startswith("PRDM"):
        return "PRDM"
    return "Other"


# ── Rare-variant-specific functions ──────────────────────────────────────────

def aggregate_rarevar_summary(df):
    """Collapse linkage table (rsID x trait x TF) to per-variant summary rows."""
    records = []
    for rsid, grp in df.groupby("rsID"):
        first = grp.iloc[0]
        # Basic info
        chrom = first["Chromosome"]
        pos = first["Position"]
        ref = first["REF"]
        alt = first["ALT"]
        fp = first["footprint_region"]
        gene = first["TargetGene"]
        distance = first["distance"]
        enhancer_class = first["enhancer_class"]

        # Traits
        traits = sorted(grp["trait"].unique())
        n_traits = len(traits)

        # Burden test (best across traits)
        min_burden_p = grp["burden_p"].min()
        min_loo_p = grp["driver_loo_p"].min()
        max_mac = grp["driver_MAC"].max()

        # Functional TFs (exclude Unchange — already filtered in linkage table)
        tf_entries = []
        seen_tfs = set()
        for _, r in grp.iterrows():
            key = f"{r['TF']}({r['TF_change']})"
            if key not in seen_tfs:
                tf_entries.append(key)
                seen_tfs.add(key)
        functional_tfs = "; ".join(tf_entries)
        n_functional_tfs = len(grp["TF"].unique())

        # ABC score
        abc_max = grp["ABC.Score"].max()

        # AlphaGenome (from linkage table)
        h3k27ac_vals = grp["alphag_H3K27ac_quantile"].dropna()
        atac_vals = grp["alphag_ATAC_quantile"].dropna()
        alphag_h = h3k27ac_vals.iloc[0] if len(h3k27ac_vals) > 0 else None
        alphag_a = atac_vals.iloc[0] if len(atac_vals) > 0 else None

        records.append({
            "rsID": rsid,
            "Chromosome": chrom,
            "Position": pos,
            "REF": ref,
            "ALT": alt,
            "footprint_region": fp,
            "TargetGene": gene,
            "distance": distance,
            "enhancer_class": enhancer_class,
            "traits": ", ".join(traits),
            "n_traits": n_traits,
            "min_burden_p": min_burden_p,
            "min_loo_p": min_loo_p,
            "max_MAC": max_mac,
            "functional_TFs": functional_tfs,
            "n_functional_TFs": n_functional_tfs,
            "ABC_max": abc_max,
            "alphag_h3k27ac": alphag_h,
            "alphag_atac": alphag_a,
        })
    return pd.DataFrame(records)


def load_comvar_at_footprints(credible_set_dir, grn_path, rare_footprints):
    """Intersect all GWFM credible set variants with rare variant footprints.

    Args:
        credible_set_dir: directory with per-trait credible set CSVs
        grn_path: comvar2grn.csv for TF/gene enrichment of variants in the comvar pipeline
        rare_footprints: list of footprint_region strings from rare variant summary

    Returns:
        dict[footprint_region] -> {rsids, tfs, genes, traits, max_pip}
    """
    import glob

    # Parse rare variant footprint coordinates
    fp_coords = []
    for fp in rare_footprints:
        chrom = fp.split(":")[0]
        coords = fp.split(":")[1]
        start, end = int(coords.split("-")[0]), int(coords.split("-")[1])
        fp_coords.append((chrom, start, end, fp))

    # Use ±500bp window around each footprint to capture nearby credible set variants.
    # FOODIE footprints are narrow (10-30bp), so common variants a few bp outside the
    # boundary are still at the same regulatory element.
    WINDOW = 500

    comvar_fp = {}
    # Scan all credible set files for variants near rare variant footprints
    csv_files = sorted(glob.glob(os.path.join(credible_set_dir, "*_credible_set_hg38.csv")))
    for fpath in csv_files:
        trait = os.path.basename(fpath).replace("_credible_set_hg38.csv", "")
        df = pd.read_csv(fpath)
        df = df.dropna(subset=["Start_hg38"])
        df["Start_hg38"] = df["Start_hg38"].astype(int)

        for chrom, start, end, fp in fp_coords:
            overlap = df[
                (df["Chromosome_hg38"] == chrom)
                & (df["Start_hg38"] >= start - WINDOW)
                & (df["Start_hg38"] < end + WINDOW)
            ]
            for _, v in overlap.iterrows():
                vpos = v["Start_hg38"]
                dist = max(start - vpos, vpos - end + 1, 0)  # 0 if inside footprint
                entry = comvar_fp.setdefault(fp, {
                    "rsids": set(), "tfs": set(), "genes": set(),
                    "traits": set(), "max_pip": 0.0, "variant_details": {},
                })
                entry["rsids"].add(v["Name"])
                entry["traits"].add(trait)
                entry["max_pip"] = max(entry["max_pip"], v["PIP"])
                # Track per-variant details
                vd = entry["variant_details"].setdefault(v["Name"], {
                    "pip": 0.0, "dist": dist, "traits": set(),
                })
                vd["pip"] = max(vd["pip"], v["PIP"])
                vd["traits"].add(trait)

    # Enrich with TF/gene info from linkage table for variants that are also in the comvar pipeline
    if os.path.isfile(grn_path):
        grn_df = pd.read_csv(grn_path)
        for fp in comvar_fp:
            rsids_at_fp = comvar_fp[fp]["rsids"]
            matched = grn_df[grn_df["rsID"].isin(rsids_at_fp)]
            if len(matched) > 0:
                func = matched[matched["TF_change"] != "Unchange"]
                comvar_fp[fp]["tfs"].update(func["TF"].unique())
                comvar_fp[fp]["genes"].update(matched["TargetGene"].unique())

    n_with_hits = sum(1 for v in comvar_fp.values() if v["rsids"])
    print(f"  {n_with_hits} rare variant footprints have credible set variants inside them")
    return comvar_fp


def annotate_comvar_concordance(row, comvar_lookup):
    """Check if common variants exist at the same FOODIE footprint."""
    fp = row["footprint_region"]
    if fp not in comvar_lookup:
        return {
            "comvar_at_footprint": False,
            "comvar_same_gene": False,
            "comvar_same_tf": False,
            "comvar_rsids": "",
            "comvar_n": 0,
            "comvar_tfs": "",
            "comvar_genes": "",
            "comvar_nearby": False,
            "comvar_min_dist": None,
            "comvar_location": "",
            "comvar_summary": "No credible set variants within 500bp",
        }

    info = comvar_lookup[fp]
    comvar_rsids = sorted(info["rsids"])
    comvar_tfs = sorted(info["tfs"])
    comvar_genes = sorted(info["genes"])
    comvar_traits = sorted(info.get("traits", set()))
    max_pip = info.get("max_pip", 0.0)

    # Check concordance
    rare_gene = row["TargetGene"]
    same_gene = rare_gene in info["genes"]

    # Extract rare variant TF names
    rare_tf_names = set()
    tf_str = str(row.get("functional_TFs", ""))
    if tf_str and tf_str != "nan":
        for entry in tf_str.split(";"):
            tf = entry.split("(")[0].strip()
            rare_tf_names.add(tf)
    same_tf = bool(rare_tf_names & info["tfs"])

    # Determine if any variant is inside vs all nearby
    vd = info.get("variant_details", {})
    min_dist = min((d.get("dist", 999) for d in vd.values()), default=999)
    any_inside = min_dist == 0
    location = "at footprint" if any_inside else f"nearby ({min_dist}bp)"

    # Summary with distance info
    rsid_details = []
    for rsid in comvar_rsids[:5]:
        d = vd.get(rsid, {})
        pip = d.get("pip", 0)
        dist = d.get("dist", 0)
        loc = "in FP" if dist == 0 else f"{dist}bp"
        rsid_details.append(f"{rsid}(PIP={pip:.3f},{loc})")
    parts = [f"{len(comvar_rsids)} credible set var(s) {location}: {', '.join(rsid_details)}"]
    if comvar_traits:
        parts.append(f"traits: {', '.join(comvar_traits[:5])}")
    if same_gene:
        parts.append(f"SAME gene ({rare_gene})")
    if same_tf:
        shared = rare_tf_names & info["tfs"]
        parts.append(f"Shared TF(s): {', '.join(sorted(shared)[:3])}")

    return {
        "comvar_at_footprint": any_inside,
        "comvar_nearby": not any_inside,
        "comvar_min_dist": min_dist,
        "comvar_location": location,
        "comvar_same_gene": same_gene,
        "comvar_same_tf": same_tf,
        "comvar_rsids": ", ".join(comvar_rsids[:10]),
        "comvar_n": len(comvar_rsids),
        "comvar_tfs": ", ".join(comvar_tfs[:10]),
        "comvar_genes": ", ".join(comvar_genes[:5]),
        "comvar_traits": ", ".join(comvar_traits[:10]),
        "comvar_max_pip": max_pip,
        "comvar_summary": "; ".join(parts),
    }


def load_gtex_at_footprints(gtex_path, rare_footprints):
    """Find GTEx eQTL variants within ±500bp of rare variant footprints.

    Returns:
        dict[footprint_region] -> list of {chrom, pos, tissues, genes, max_pip}
    """
    import gzip

    WINDOW = 500

    # Parse rare variant footprint coordinates
    fp_coords = []
    for fp in rare_footprints:
        chrom = fp.split(":")[0]
        coords = fp.split(":")[1]
        start, end = int(coords.split("-")[0]), int(coords.split("-")[1])
        fp_coords.append((chrom, start, end, fp))

    # Scan GTEx file
    gtex_hits = {}  # (fp, chrom, pos) -> {tissues, genes, max_pip}
    with gzip.open(gtex_path, "rt") as f:
        header = f.readline()
        for line in f:
            parts = line.strip().split("\t")
            chrom = parts[0]
            pos = int(parts[1])
            tissue = parts[4]
            pip = float(parts[5])
            gene = parts[6]

            for fc, fs, fe, fp in fp_coords:
                if chrom == fc and fs - WINDOW <= pos < fe + WINDOW:
                    key = (fp, chrom, pos)
                    if key not in gtex_hits:
                        gtex_hits[key] = {
                            "chrom": chrom, "pos": pos,
                            "tissues": set(), "genes": set(), "max_pip": 0.0,
                        }
                    gtex_hits[key]["tissues"].add(tissue)
                    gtex_hits[key]["genes"].add(gene)
                    gtex_hits[key]["max_pip"] = max(gtex_hits[key]["max_pip"], pip)

    # Aggregate by footprint
    result = {}
    for (fp, chrom, pos), info in gtex_hits.items():
        entry = result.setdefault(fp, [])
        entry.append(info)

    n_fp = len(result)
    n_vars = len(gtex_hits)
    print(f"  {n_fp} rare variant footprints have GTEx eQTL variants nearby ({n_vars} eQTL positions)")
    return result


def annotate_gtex_concordance(row, gtex_lookup):
    """Annotate rare variant with nearby GTEx eQTL evidence."""
    fp = row["footprint_region"]
    rare_pos = int(row["Position"])

    if fp not in gtex_lookup:
        return {
            "gtex_nearby": False,
            "gtex_same_variant": False,
            "gtex_n_positions": 0,
            "gtex_n_tissues": 0,
            "gtex_max_pip": 0.0,
            "gtex_genes": "",
            "gtex_gene_concordant": False,
            "gtex_has_whole_blood": False,
            "gtex_summary": "No GTEx eQTL within 500bp",
        }

    hits = gtex_lookup[fp]
    all_tissues = set()
    all_genes = set()
    max_pip = 0.0
    same_var_tissues = set()
    same_var_genes = set()
    same_var_pip = 0.0
    has_same_variant = False

    for h in hits:
        all_tissues.update(h["tissues"])
        all_genes.update(h["genes"])
        max_pip = max(max_pip, h["max_pip"])
        # Check if this eQTL is at the exact same position as the rare variant
        if h["pos"] == rare_pos:
            has_same_variant = True
            same_var_tissues.update(h["tissues"])
            same_var_genes.update(h["genes"])
            same_var_pip = max(same_var_pip, h["max_pip"])

    rare_gene = row["TargetGene"]
    gene_concordant = rare_gene in all_genes
    has_wb = "Whole_Blood" in all_tissues

    # Build summary with same-variant vs nearby distinction
    if has_same_variant:
        parts = [f"SAME VARIANT eQTL: {len(same_var_tissues)} tissue(s), PIP={same_var_pip:.3f}, genes: {', '.join(sorted(same_var_genes)[:5])}"]
        n_nearby_only = len(hits) - 1
        if n_nearby_only > 0:
            nearby_genes = all_genes - same_var_genes
            if nearby_genes:
                parts.append(f"+ {n_nearby_only} nearby eQTL(s), genes: {', '.join(sorted(nearby_genes)[:3])}")
            else:
                parts.append(f"+ {n_nearby_only} nearby eQTL(s)")
    else:
        # Annotate each nearby hit with distance
        hit_details = []
        for h in sorted(hits, key=lambda x: abs(x["pos"] - rare_pos)):
            dist = abs(h["pos"] - rare_pos)
            hit_details.append(f"{dist}bp away, {len(h['tissues'])} tissue(s), genes: {', '.join(sorted(h['genes'])[:3])}")
        parts = [f"Nearby eQTL(s): {'; '.join(hit_details[:3])}"]
        if len(hits) > 3:
            parts.append(f"+ {len(hits) - 3} more")

    parts.append(f"max_PIP={max_pip:.3f}")
    if gene_concordant:
        parts.append(f"CONCORDANT ({rare_gene})")
    if has_wb:
        parts.append("incl. Whole Blood")

    return {
        "gtex_nearby": True,
        "gtex_same_variant": has_same_variant,
        "gtex_n_positions": len(hits),
        "gtex_n_tissues": len(all_tissues),
        "gtex_max_pip": max_pip,
        "gtex_genes": ", ".join(sorted(all_genes)),
        "gtex_gene_concordant": gene_concordant,
        "gtex_has_whole_blood": has_wb,
        "gtex_summary": "; ".join(parts),
    }


def load_opentargets_at_footprints(ot_path, rare_footprints):
    """Find Open Targets GWAS variants within ±500bp of rare variant footprints.

    Returns:
        dict[footprint_region] -> list of {rsid, chrom, pos, l2g_gene, l2g_score, traits}
    """
    import re

    WINDOW = 500

    # Parse rare variant footprint coordinates
    fp_coords = []
    for fp in rare_footprints:
        chrom = fp.split(":")[0]
        coords = fp.split(":")[1]
        start, end = int(coords.split("-")[0]), int(coords.split("-")[1])
        fp_coords.append((chrom, start, end, fp))

    ot_df = pd.read_csv(ot_path)

    ot_hits = {}  # (fp, rsid, pos) -> {l2g_gene, l2g_score, traits}
    for _, v in ot_df.iterrows():
        ot_chrom = "chr" + str(v["variant.chromosome"])
        ot_pos = int(v["variant.position"]) - 1  # convert to 0-based

        for fc, fs, fe, fp in fp_coords:
            if ot_chrom == fc and fs - WINDOW <= ot_pos < fe + WINDOW:
                rsid = str(v.get("rsID", ""))
                key = (fp, rsid, ot_pos)

                # Parse L2G predictions
                l2g_gene = ""
                l2g_score = 0.0
                l2g_raw = str(v.get("l2GPredictions.rows", ""))
                if "approvedSymbol" in l2g_raw:
                    m = re.search(r"'approvedSymbol': '([^']+)'", l2g_raw)
                    s = re.search(r"'score': ([0-9.]+)", l2g_raw)
                    if m:
                        l2g_gene = m.group(1)
                    if s:
                        l2g_score = float(s.group(1))

                if key not in ot_hits:
                    ot_hits[key] = {
                        "rsid": rsid, "chrom": ot_chrom, "pos": ot_pos,
                        "l2g_gene": l2g_gene, "l2g_score": l2g_score,
                        "traits": set(),
                    }
                trait = str(v.get("study.traitFromSource", ""))
                if trait and trait != "nan":
                    ot_hits[key]["traits"].add(trait)

    # Aggregate by footprint
    result = {}
    for (fp, rsid, pos), info in ot_hits.items():
        entry = result.setdefault(fp, [])
        # Avoid duplicate rsids
        existing = [e for e in entry if e["rsid"] == rsid]
        if existing:
            existing[0]["traits"].update(info["traits"])
            existing[0]["l2g_score"] = max(existing[0]["l2g_score"], info["l2g_score"])
            if info["l2g_gene"]:
                existing[0]["l2g_gene"] = info["l2g_gene"]
        else:
            entry.append(info)

    n_fp = len(result)
    n_vars = sum(len(v) for v in result.values())
    print(f"  {n_fp} rare variant footprints have Open Targets variants nearby ({n_vars} OT variants)")
    return result


def annotate_ot_concordance(row, ot_lookup):
    """Annotate rare variant with nearby Open Targets evidence."""
    fp = row["footprint_region"]

    if fp not in ot_lookup:
        return {
            "ot_nearby": False,
            "ot_n_variants": 0,
            "ot_max_l2g": 0.0,
            "ot_l2g_gene": "",
            "ot_gene_concordant": False,
            "ot_rsids": "",
            "ot_summary": "No Open Targets variants within 500bp",
        }

    hits = ot_lookup[fp]
    rsids = sorted(set(h["rsid"] for h in hits if h["rsid"]))
    all_traits = set()
    max_l2g = 0.0
    best_l2g_gene = ""
    for h in hits:
        all_traits.update(h["traits"])
        if h["l2g_score"] > max_l2g:
            max_l2g = h["l2g_score"]
            best_l2g_gene = h["l2g_gene"]

    rare_gene = row["TargetGene"]
    gene_concordant = rare_gene == best_l2g_gene

    parts = [f"{len(rsids)} OT variant(s): {', '.join(rsids[:3])}"]
    if best_l2g_gene:
        parts.append(f"L2G={best_l2g_gene}({max_l2g:.2f})")
    if gene_concordant:
        parts.append(f"CONCORDANT ({rare_gene})")
    if all_traits:
        parts.append(f"{len(all_traits)} trait(s)")

    return {
        "ot_nearby": True,
        "ot_n_variants": len(rsids),
        "ot_max_l2g": max_l2g,
        "ot_l2g_gene": best_l2g_gene,
        "ot_gene_concordant": gene_concordant,
        "ot_rsids": ", ".join(rsids[:10]),
        "ot_summary": "; ".join(parts),
    }


def load_alphag_tf_chip(alphag_path, rarevar_summary):
    """Extract AlphaGenome TF-specific ChIP quantiles for variant-altered TFs."""
    alphag_tf_data = {}  # rsID -> list of (tf, change, quantile)
    if not os.path.isfile(alphag_path):
        return alphag_tf_data

    # Build lookup of functional TFs per rsID
    func_tfs_by_rsid = {}
    for _, row in rarevar_summary.iterrows():
        rsid = row["rsID"]
        tf_str = str(row.get("functional_TFs", ""))
        if tf_str and tf_str != "nan":
            tfs = {}
            for entry in tf_str.split(";"):
                entry = entry.strip()
                if "(" in entry:
                    tf = entry.split("(")[0]
                    change = entry.split("(")[1].rstrip(")")
                    tfs[tf.upper()] = change
            func_tfs_by_rsid[rsid] = tfs

    # Read AlphaGenome scores for CHIP_TF output_type
    alphag_df = pd.read_csv(alphag_path, sep="\t")
    chip_tf = alphag_df[alphag_df["output_type"] == "CHIP_TF"].copy()

    for rsid, grp in chip_tf.groupby("rsID"):
        if rsid not in func_tfs_by_rsid:
            continue
        func_tfs = func_tfs_by_rsid[rsid]
        entries = []
        for _, r in grp.iterrows():
            tf = str(r.get("transcription_factor", "")).upper()
            if tf in func_tfs:
                q = r.get("quantile_score")
                if pd.notna(q):
                    entries.append((tf, func_tfs[tf], q))
        if entries:
            entries.sort(key=lambda x: abs(x[2]), reverse=True)
            alphag_tf_data[rsid] = entries

    return alphag_tf_data


def compute_rarevar_discovery_score(row):
    """Compute discovery score (0-14.0) based on evidence strength for rare variants."""
    import math
    score = 0.0

    # Burden test signal (0-3): scaled by -log10(min_burden_p)
    burden_p = row.get("min_burden_p")
    if pd.notna(burden_p) and burden_p > 0:
        neg_log_p = -math.log10(burden_p)
        score += min(neg_log_p / 30.0, 1.0) * 3.0

    # LOO driver strength (0-1): lower p = stronger driver
    loo_p = row.get("min_loo_p")
    if pd.notna(loo_p):
        score += max(1.0 - min(loo_p, 1.0), 0.0)

    # TF change type (0-2)
    tf_str = str(row.get("functional_TFs", ""))
    if "Disrupt" in tf_str or "Create" in tf_str:
        score += 2.0
    elif "Increase" in tf_str or "Decrease" in tf_str:
        score += 1.0

    # Multi-trait pleiotropy (0-2)
    score += min(row["n_traits"] / 10.0, 1.0) * 2.0

    # ABC score (0-1)
    abc = row.get("ABC_max")
    if pd.notna(abc):
        score += min(abc, 1.0)

    # AlphaGenome support (0-0.5)
    alphag_h = row.get("alphag_h3k27ac")
    alphag_a = row.get("alphag_atac")
    alphag_max = max(
        abs(alphag_h) if pd.notna(alphag_h) else 0,
        abs(alphag_a) if pd.notna(alphag_a) else 0,
    )
    if alphag_max > 0.5:
        score += 0.5

    # Common variant concordance (0-2)
    if row.get("comvar_at_footprint"):
        score += 1.0  # credible set variant inside the exact footprint
    elif row.get("comvar_nearby"):
        score += 0.5  # credible set variant nearby (within 500bp)
    if row.get("comvar_same_gene"):
        score += 0.5
    if row.get("comvar_same_tf"):
        score += 0.5

    # ChIP overlap evidence (0-1)
    chip_confirmed = row.get("chip_confirmed_n", 0)
    merged_n = row.get("merged_chip_n", 0)
    if chip_confirmed > 0:
        score += 0.5
    if merged_n >= 10:
        score += 0.5

    # CRISPR perturbation evidence (0-1.5)
    if row.get("crispr_gene_concordant"):
        score += 1.5
    elif row.get("crispr_tested"):
        score += 0.25

    # eQTL evidence (0-1.5): GTEx eQTL nearby
    if row.get("gtex_gene_concordant"):
        score += 1.0
    elif row.get("gtex_nearby"):
        score += 0.25
    if row.get("gtex_has_whole_blood"):
        score += 0.25
    if row.get("gtex_n_tissues", 0) >= 3:
        score += 0.25

    # Open Targets evidence (0-1): L2G concordance
    if row.get("ot_gene_concordant"):
        score += 0.5
    elif row.get("ot_nearby"):
        score += 0.25
    ot_l2g = row.get("ot_max_l2g", 0)
    if ot_l2g > 0:
        score += min(ot_l2g, 1.0) * 0.5

    return round(min(score, 17.0), 2)


def evaluate_rarevar(row, pathway_results, chip_peaks, gene_tss,
                     encode4_peaks, crispr_df, comvar_lookup, alphag_tf_data,
                     encode2_peaks=None, encode3_peaks=None,
                     gtex_lookup=None, ot_lookup=None, tf_expr=None):
    """Evaluate a single rare variant across all evidence layers."""
    rsid = row["rsID"]
    gene = row["TargetGene"]
    chrom = row["Chromosome"]
    pos = row["Position"]

    # Layer 1: pathway membership
    gene_pathways = pathway_results.get(gene, [])
    in_pathway = len(gene_pathways) > 0
    gene_in_erythroid = gene in ERYTHROID_GENES

    # Layer 2: ChIP-seq (functional TF ±5kb check)
    func_tfs = []
    tf_str = str(row.get("functional_TFs", ""))
    if tf_str and tf_str != "nan":
        for entry in tf_str.split(";"):
            entry = entry.strip()
            if "(" in entry:
                func_tfs.append(entry.split("(")[0])

    chip_at_variant = False
    chip_at_gene = False
    chip_tfs_at_variant = []
    chip_tfs_at_gene = []

    for tf in func_tfs:
        if check_chip_at_position(tf, chrom, pos, chip_peaks, window=5000):
            chip_at_variant = True
            chip_tfs_at_variant.append(tf)
    if gene in gene_tss:
        gene_chrom, gene_tss_pos = gene_tss[gene]
        for tf in func_tfs:
            if check_chip_at_position(tf, gene_chrom, gene_tss_pos, chip_peaks, window=100000):
                chip_at_gene = True
                chip_tfs_at_gene.append(tf)

    # Layer 2b: Clustered ChIP exact overlap at variant
    clustered_hits = annotate_clustered_chip(chrom, pos, chip_peaks)
    clustered_n = len(clustered_hits)

    # Layer 2c: ENCODE narrowPeak exact overlap at variant (all phases)
    encode2_hits = []
    if encode2_peaks:
        encode2_hits = annotate_encode4_chip(chrom, pos, encode2_peaks)
    encode2_n = len(encode2_hits)
    encode3_hits = []
    if encode3_peaks:
        encode3_hits = annotate_encode4_chip(chrom, pos, encode3_peaks)
    encode3_n = len(encode3_hits)
    encode4_hits = []
    if encode4_peaks:
        encode4_hits = annotate_encode4_chip(chrom, pos, encode4_peaks)
    encode4_n = len(encode4_hits)

    # Merge clustered and all ENCODE phases into unified per-TF annotation
    clustered_dict = {tf: sc for tf, sc in clustered_hits}
    encode2_dict = {tf: sig for tf, sig in encode2_hits}
    encode3_dict = {tf: sig for tf, sig in encode3_hits}
    encode4_dict = {tf: sig for tf, sig in encode4_hits}
    all_chip_tfs = sorted(set(clustered_dict) | set(encode2_dict) | set(encode3_dict) | set(encode4_dict))
    merged_chip_entries = []
    for tf in all_chip_tfs:
        clust_sc = clustered_dict.get(tf)
        enc2_sig = encode2_dict.get(tf)
        enc3_sig = encode3_dict.get(tf)
        enc4_sig = encode4_dict.get(tf)
        clust_part = str(int(clust_sc)) if clust_sc is not None else "-"
        enc2_part = f"{enc2_sig:.1f}" if enc2_sig is not None else "-"
        enc3_part = f"{enc3_sig:.1f}" if enc3_sig is not None else "-"
        enc4_part = f"{enc4_sig:.1f}" if enc4_sig is not None else "-"
        merged_chip_entries.append((tf, clust_part, enc2_part, enc3_part, enc4_part))
    merged_chip_n = len(all_chip_tfs)

    # Layer 2d: ChIP-confirmed TFBS
    clustered_tf_set = {tf for tf, _ in clustered_hits}
    encode2_tf_set = {tf for tf, _ in encode2_hits}
    encode3_tf_set = {tf for tf, _ in encode3_hits}
    encode4_tf_set = {tf for tf, _ in encode4_hits}
    chip_confirmed_tfs = []
    for entry in tf_str.split(";"):
        entry = entry.strip()
        if not entry or "(" not in entry:
            continue
        tf = entry.split("(")[0]
        change = entry.split("(")[1].rstrip(")")
        parts = tf.split("::") if "::" in tf else [tf]
        clust_match = [p for p in parts if p in clustered_tf_set]
        enc2_match = [p for p in parts if p in encode2_tf_set]
        enc3_match = [p for p in parts if p in encode3_tf_set]
        enc4_match = [p for p in parts if p in encode4_tf_set]
        if clust_match or enc2_match or enc3_match or enc4_match:
            sources = []
            if clust_match:
                for p in clust_match:
                    sc = next((s for t, s in clustered_hits if t == p), "")
                    sources.append(f"clustered:{p}({sc})")
            if enc2_match:
                for p in enc2_match:
                    sig = next((s for t, s in encode2_hits if t == p), "")
                    sources.append(f"ENCODE2:{p}({sig})")
            if enc3_match:
                for p in enc3_match:
                    sig = next((s for t, s in encode3_hits if t == p), "")
                    sources.append(f"ENCODE3:{p}({sig})")
            if enc4_match:
                for p in enc4_match:
                    sig = next((s for t, s in encode4_hits if t == p), "")
                    sources.append(f"ENCODE4:{p}({sig})")
            chip_confirmed_tfs.append(f"{tf}({change})[{','.join(sources)}]")
    if chip_confirmed_tfs:
        chip_confirmed_str = "; ".join(chip_confirmed_tfs)
    elif not func_tfs:
        chip_confirmed_str = "No functional TFs"
    elif clustered_n == 0 and encode2_n == 0 and encode3_n == 0 and encode4_n == 0:
        chip_confirmed_str = "No ChIP data"
    else:
        chip_confirmed_str = "No overlap"
    chip_confirmed_n = len(chip_confirmed_tfs)

    # Build per-TF annotation with expression and ChIP status
    tf_annotations = []
    tf_expr_dict = tf_expr or {}
    for entry in tf_str.split(";"):
        entry = entry.strip()
        if not entry or "(" not in entry:
            continue
        tf = entry.split("(")[0]
        change = entry.split("(")[1].rstrip(")")
        # Expression: for dimers like NR1H2::RXRA, look up each subunit
        parts = tf.split("::") if "::" in tf else [tf]
        expr_parts = []
        for p in parts:
            tpm = tf_expr_dict.get(p)
            if tpm is not None:
                expr_parts.append(f"{p}={tpm:.1f}")
        expr_str = ",".join(expr_parts) if expr_parts else "N/A"
        # ChIP at variant: distinguish "no data" vs "no overlap"
        chip_parts = []
        has_any_chip_data = False
        for p in parts:
            if p in chip_peaks or (encode2_peaks and p in encode2_peaks) or (encode3_peaks and p in encode3_peaks) or (encode4_peaks and p in encode4_peaks):
                has_any_chip_data = True
            if p in clustered_tf_set:
                sc = next((s for t, s in clustered_hits if t == p), "")
                chip_parts.append(f"C:{sc}")
            if p in encode2_tf_set:
                sig = next((s for t, s in encode2_hits if t == p), "")
                chip_parts.append(f"E2:{sig}")
            if p in encode3_tf_set:
                sig = next((s for t, s in encode3_hits if t == p), "")
                chip_parts.append(f"E3:{sig}")
            if p in encode4_tf_set:
                sig = next((s for t, s in encode4_hits if t == p), "")
                chip_parts.append(f"E4:{sig}")
        if chip_parts:
            chip_str = ",".join(chip_parts)
        elif has_any_chip_data:
            chip_str = "no overlap"
        else:
            chip_str = "no data"
        tf_annotations.append(f"{tf}({change})[TPM:{expr_str}|ChIP:{chip_str}]")
    tf_annotated = "; ".join(tf_annotations)

    # Layer 3: Literature KB
    tf_gene_in_kb = False
    kb_detail = ""
    for tf in func_tfs:
        if tf in KNOWN_TF_TARGETS and gene in KNOWN_TF_TARGETS[tf]:
            tf_gene_in_kb = True
            kb_detail = f"{tf}->{gene} in literature"
            break
        for known_tf, targets in KNOWN_TF_TARGETS.items():
            if tf in known_tf.split("::") and gene in targets:
                tf_gene_in_kb = True
                kb_detail = f"{tf} (via {known_tf})->{gene} in literature"
                break
        if tf_gene_in_kb:
            break

    tf_is_erythroid = any(
        tf in ERYTHROID_TFS or any(part in ERYTHROID_TFS for part in tf.split("::"))
        for tf in func_tfs
    )

    if tf_gene_in_kb:
        lit_class = kb_detail
    elif gene_in_erythroid:
        lit_class = f"{gene} is known erythroid gene; TF link uncharacterized"
    elif in_pathway:
        top_pathway = gene_pathways[0] if gene_pathways else ""
        lit_class = f"{gene} in pathway ({top_pathway[:50]}); TF link uncharacterized"
    else:
        lit_class = f"No known erythroid role for {gene}; potential novel target"

    novelty = classify_novelty(tf_gene_in_kb, gene_in_erythroid, in_pathway, tf_is_erythroid)

    # AlphaGenome TF-specific ChIP scores
    alphag_tf_summary = ""
    if rsid in alphag_tf_data:
        tf_entries = alphag_tf_data[rsid]
        tf_parts = [f"{tf}({change},Q={q:.2f})" for tf, change, q in tf_entries]
        alphag_tf_summary = "; ".join(tf_parts)

    # Common variant concordance
    comvar = annotate_comvar_concordance(row, comvar_lookup)

    # CRISPR evidence
    if crispr_df is not None and len(crispr_df) > 0:
        crispr_result = annotate_crispr(chrom, pos, gene, crispr_df)
    else:
        crispr_result = {
            "crispr_tested": False, "crispr_gene_concordant": False,
            "crispr_summary": "", "crispr_best_pval": None,
            "crispr_best_effect": None,
        }

    # GTEx eQTL evidence
    gtex = annotate_gtex_concordance(row, gtex_lookup or {})

    # Open Targets evidence
    ot = annotate_ot_concordance(row, ot_lookup or {})

    record = {
        "rsID": rsid,
        "Chromosome": chrom,
        "Position": pos,
        "REF": row["REF"],
        "ALT": row["ALT"],
        "footprint_region": row["footprint_region"],
        "TargetGene": gene,
        "distance": row.get("distance"),
        "enhancer_class": row.get("enhancer_class", ""),
        "min_burden_p": row["min_burden_p"],
        "min_loo_p": row["min_loo_p"],
        "max_MAC": row["max_MAC"],
        "n_traits": row["n_traits"],
        "traits": row["traits"],
        "functional_TFs": row["functional_TFs"],
        "tf_annotated": tf_annotated,
        "n_functional_TFs": row["n_functional_TFs"],
        "ABC_max": row["ABC_max"],
        "alphag_h3k27ac": row.get("alphag_h3k27ac"),
        "alphag_atac": row.get("alphag_atac"),
        "alphag_tf_summary": alphag_tf_summary,
        "in_erythroid_pathway": in_pathway,
        "n_pathway_hits": len(gene_pathways),
        "pathway_hits": "; ".join(gene_pathways[:5]),
        "gene_in_erythroid_genes": gene_in_erythroid,
        "chip_tf_at_variant": chip_at_variant,
        "chip_tfs_at_variant": "; ".join(chip_tfs_at_variant),
        "chip_tf_near_gene": chip_at_gene,
        "chip_tfs_near_gene": "; ".join(chip_tfs_at_gene),
        "tf_is_erythroid": tf_is_erythroid,
        "lit_classification": lit_class,
        "novelty_class": novelty,
        "merged_chip_tfs": "; ".join(f"{tf}(C={c},E2={e2},E3={e3},E4={e4})" for tf, c, e2, e3, e4 in merged_chip_entries),
        "merged_chip_n": merged_chip_n,
        "clustered_chip_n_tfs": clustered_n,
        "encode4_chip_n_tfs": encode4_n,
        "chip_confirmed_tfs": chip_confirmed_str,
        "chip_confirmed_n": chip_confirmed_n,
        # Common variant concordance
        "comvar_at_footprint": comvar["comvar_at_footprint"],
        "comvar_nearby": comvar.get("comvar_nearby", False),
        "comvar_min_dist": comvar.get("comvar_min_dist"),
        "comvar_location": comvar.get("comvar_location", ""),
        "comvar_same_gene": comvar["comvar_same_gene"],
        "comvar_same_tf": comvar["comvar_same_tf"],
        "comvar_rsids": comvar["comvar_rsids"],
        "comvar_n": comvar["comvar_n"],
        "comvar_tfs": comvar["comvar_tfs"],
        "comvar_genes": comvar["comvar_genes"],
        "comvar_traits": comvar.get("comvar_traits", ""),
        "comvar_max_pip": comvar.get("comvar_max_pip", 0.0),
        "comvar_summary": comvar["comvar_summary"],
        # CRISPR
        "crispr_tested": crispr_result["crispr_tested"],
        "crispr_gene_concordant": crispr_result["crispr_gene_concordant"],
        "crispr_summary": crispr_result["crispr_summary"],
        "crispr_best_pval": crispr_result["crispr_best_pval"],
        "crispr_best_effect": crispr_result["crispr_best_effect"],
        # GTEx eQTL
        "gtex_nearby": gtex["gtex_nearby"],
        "gtex_same_variant": gtex["gtex_same_variant"],
        "gtex_n_positions": gtex["gtex_n_positions"],
        "gtex_n_tissues": gtex["gtex_n_tissues"],
        "gtex_max_pip": gtex["gtex_max_pip"],
        "gtex_genes": gtex["gtex_genes"],
        "gtex_gene_concordant": gtex["gtex_gene_concordant"],
        "gtex_has_whole_blood": gtex["gtex_has_whole_blood"],
        "gtex_summary": gtex["gtex_summary"],
        # Open Targets
        "ot_nearby": ot["ot_nearby"],
        "ot_n_variants": ot["ot_n_variants"],
        "ot_max_l2g": ot["ot_max_l2g"],
        "ot_l2g_gene": ot["ot_l2g_gene"],
        "ot_gene_concordant": ot["ot_gene_concordant"],
        "ot_rsids": ot["ot_rsids"],
        "ot_summary": ot["ot_summary"],
    }
    ref_pmids = get_relevant_refs(record)
    record["lit_pmids"] = "; ".join(sorted(ref_pmids)) if ref_pmids else ""
    return record


def generate_rarevar_report(result, out_path):
    """Generate interactive Plotly HTML5 report for rare variant discovery analysis."""
    import math

    novelty_counts = result["novelty_class"].value_counts()
    n_known = novelty_counts.get("Known", 0)
    n_partial = novelty_counts.get("Partially Known", 0)
    n_novel = novelty_counts.get("Novel", 0)
    n_comvar_fp = (result["comvar_at_footprint"] | result["comvar_nearby"]).sum()
    n_gtex = result["gtex_nearby"].sum() if "gtex_nearby" in result.columns else 0
    n_gtex_conc = result["gtex_gene_concordant"].sum() if "gtex_gene_concordant" in result.columns else 0
    n_ot = result["ot_nearby"].sum() if "ot_nearby" in result.columns else 0
    n_ot_conc = result["ot_gene_concordant"].sum() if "ot_gene_concordant" in result.columns else 0
    mean_score = result["discovery_score"].mean()
    refs_html = build_references_html()

    # Build scatter plot data
    scatter_data = {"rsID": [], "gene": [], "neg_log_p": [], "score": [],
                    "novelty": [], "n_traits": [], "tfs": [], "loo_p": [], "mac": []}
    for _, r in result.iterrows():
        scatter_data["rsID"].append(r["rsID"])
        scatter_data["gene"].append(r["TargetGene"])
        bp = r["min_burden_p"]
        scatter_data["neg_log_p"].append(round(-math.log10(bp), 2) if pd.notna(bp) and bp > 0 else 0)
        scatter_data["score"].append(r["discovery_score"])
        scatter_data["novelty"].append(r["novelty_class"])
        scatter_data["n_traits"].append(r["n_traits"])
        scatter_data["tfs"].append(str(r.get("functional_TFs", ""))[:60])
        scatter_data["loo_p"].append(f"{r['min_loo_p']:.3f}" if pd.notna(r.get("min_loo_p")) else "N/A")
        scatter_data["mac"].append(int(r["max_MAC"]) if pd.notna(r.get("max_MAC")) else 0)

    # TF family distribution for novel variants
    novel_result = result[result["novelty_class"] == "Novel"]
    tf_family_counts = {}
    for _, r in novel_result.iterrows():
        families = get_tf_family(r.get("functional_TFs", ""))
        for fam in families.split("; "):
            if fam:
                tf_family_counts[fam] = tf_family_counts.get(fam, 0) + 1
    tf_fam_sorted = sorted(tf_family_counts.items(), key=lambda x: -x[1])

    # All candidate cards (ranked by discovery score)
    top_cards = []
    for rank, (_, r) in enumerate(result.iterrows(), 1):
        novelty_color = {"Known": "#27ae60", "Partially Known": "#f39c12", "Novel": "#e74c3c"}.get(
            r["novelty_class"], "#95a5a6")
        bg_color = {"Known": "#eafaf1", "Partially Known": "#fef9e7", "Novel": "#fff5f5"}.get(
            r["novelty_class"], "#f5f5f5")
        # Build TF annotation table
        tf_annot_str = str(r.get("tf_annotated", "")) if pd.notna(r.get("tf_annotated")) and r.get("tf_annotated") else ""
        tf_table_rows = []
        if tf_annot_str:
            for entry in tf_annot_str.split("; "):
                # Parse: TF(Change)[TPM:...|ChIP:...]
                if "[" not in entry:
                    continue
                tf_change_part = entry.split("[")[0]  # TF(Change)
                annot_part = entry.split("[")[1].rstrip("]")  # TPM:...|ChIP:...
                tf_name = tf_change_part.split("(")[0] if "(" in tf_change_part else tf_change_part
                change = tf_change_part.split("(")[1].rstrip(")") if "(" in tf_change_part else ""
                tpm_str = ""
                chip_str = ""
                for part in annot_part.split("|"):
                    if part.startswith("TPM:"):
                        tpm_str = part[4:]
                    elif part.startswith("ChIP:"):
                        chip_str = part[5:]
                # Color: green if expressed (any value > 1), red if "no" chip
                tpm_color = "#27ae60" if any(float(v.split("=")[1]) >= 1.0 for v in tpm_str.split(",") if "=" in v and v.split("=")[1].replace(".", "").isdigit()) else "#e74c3c" if tpm_str != "N/A" else "#999"
                chip_color = "#27ae60" if chip_str not in ("no overlap", "no data") else "#e67e22" if chip_str == "no overlap" else "#999"
                change_color = "#e74c3c" if change in ("Create", "Disrupt") else "#f39c12" if change in ("Increase", "Decrease") else "#999"
                tf_table_rows.append(
                    f'<tr><td style="font-weight:bold">{tf_name}</td>'
                    f'<td style="color:{change_color}">{change}</td>'
                    f'<td style="color:{tpm_color}">{tpm_str}</td>'
                    f'<td style="color:{chip_color}">{chip_str}</td></tr>'
                )
        tf_table_html = ""
        if tf_table_rows:
            tf_table_html = (
                '<table style="font-size:11px;border-collapse:collapse;margin:4px 0;width:100%">'
                '<tr style="background:#eee;font-weight:bold"><td style="padding:2px 6px">TF</td>'
                '<td style="padding:2px 6px">Change</td><td style="padding:2px 6px">K562 TPM</td>'
                '<td style="padding:2px 6px">ChIP at variant</td></tr>'
                + "".join(tf_table_rows)
                + '</table>'
            )
        else:
            tf_table_html = f'<span style="font-size:12px;color:#555">TFs: {str(r.get("functional_TFs", ""))}</span><br>'
        alphag_parts = []
        if pd.notna(r.get("alphag_h3k27ac")):
            alphag_parts.append(f"H3K27ac={r['alphag_h3k27ac']:.2f}")
        if pd.notna(r.get("alphag_atac")):
            alphag_parts.append(f"ATAC={r['alphag_atac']:.2f}")
        alphag_tf_sum_card = str(r.get("alphag_tf_summary", "")) if pd.notna(r.get("alphag_tf_summary")) else ""
        if alphag_tf_sum_card:
            alphag_parts.append(f"TF ChIP: {alphag_tf_sum_card}")
        alphag_str = f"AlphaGenome: {', '.join(alphag_parts)}" if alphag_parts else ""
        # Merged ChIP summary
        card_merged_full = str(r.get("merged_chip_tfs", ""))
        card_merged_n = r.get("merged_chip_n", 0)
        card_merged_top5 = "; ".join(card_merged_full.split("; ")[:5])
        # Burden test info
        bp_str = f"{r['min_burden_p']:.2e}" if pd.notna(r.get("min_burden_p")) else "N/A"
        loo_str = f"{r['min_loo_p']:.3f}" if pd.notna(r.get("min_loo_p")) else "N/A"
        mac_str = f"{int(r['max_MAC'])}" if pd.notna(r.get("max_MAC")) else "N/A"
        # Common variant concordance
        comvar_str = str(r.get("comvar_summary", "")) if pd.notna(r.get("comvar_summary")) else "None"
        has_comvar = r.get("comvar_at_footprint") or r.get("comvar_nearby")
        comvar_color = "#8e44ad" if has_comvar else "#999"
        # GTEx eQTL
        gtex_str = str(r.get("gtex_summary", "")) if pd.notna(r.get("gtex_summary")) else "No GTEx eQTL within 500bp"
        has_gtex = r.get("gtex_nearby", False)
        gtex_color = "#2980b9" if r.get("gtex_gene_concordant") else "#5dade2" if has_gtex else "#999"
        # Open Targets
        ot_str = str(r.get("ot_summary", "")) if pd.notna(r.get("ot_summary")) else "No Open Targets variants within 500bp"
        has_ot = r.get("ot_nearby", False)
        ot_color = "#16a085" if r.get("ot_gene_concordant") else "#1abc9c" if has_ot else "#999"
        top_cards.append(f"""<div style="background:{bg_color};border-left:4px solid {novelty_color};padding:12px;margin:8px 0;border-radius:4px">
<span style="background:{novelty_color};color:white;padding:2px 8px;border-radius:3px;font-size:11px;font-weight:bold">#{rank} {r['novelty_class']}</span>
<br><strong style="font-size:15px">{r['rsID']}</strong> &rarr; <strong style="font-size:15px">{r['TargetGene']}</strong>
&nbsp;|&nbsp; Dist={f"{r['distance']/1000:.1f}kb" if pd.notna(r.get('distance')) else 'N/A'} &nbsp;|&nbsp; {r.get('enhancer_class', '')}
&nbsp;|&nbsp; burden_p={bp_str} &nbsp;|&nbsp; LOO_p={loo_str} &nbsp;|&nbsp; MAC={mac_str} &nbsp;|&nbsp; {r['n_traits']} traits &nbsp;|&nbsp;
Discovery Score: <strong style="font-size:14px">{r['discovery_score']:.1f}</strong><br>
{tf_table_html}
{"<span style='font-size:11px;color:#8e44ad'>" + alphag_str + "</span><br>" if alphag_str else ""}
<span style="font-size:11px;color:#16a085">V2G: ABC-Max={r['ABC_max']:.3f}</span><br>
<span style="font-size:11px;color:{comvar_color}"><strong>GWFM credible set:</strong> {comvar_str}</span><br>
<span style="font-size:11px;color:{gtex_color}"><strong>GTEx eQTL:</strong> {gtex_str}</span><br>
<span style="font-size:11px;color:{ot_color}"><strong>Open Targets:</strong> {ot_str}</span><br>
<span style="font-size:11px;color:{'#27ae60' if r.get('crispr_gene_concordant') else '#e67e22' if r.get('crispr_tested') else '#999'}"><strong>CRISPR:</strong> {str(r.get('crispr_summary', '')) if r.get('crispr_tested') else 'Not tested'}</span><br>
<span style="font-size:11px;color:#2980b9">ChIP at variant ({card_merged_n} TFs, C=Clustered E2/3/4=ENCODE): {card_merged_top5}{'...' if card_merged_n > 5 else ''}</span><br>
<span style="font-size:11px;color:{'#27ae60' if r.get('chip_confirmed_n', 0) > 0 else '#999'}"><strong>ChIP-confirmed TFBS:</strong> {r.get('chip_confirmed_tfs', 'No functional TFs')}</span><br>
<span style="font-size:11px;color:#777">{r.get('lit_classification','')}</span>
</div>""")

    # Common variant co-localization table
    coloc_rows = []
    for _, r in result.iterrows():
        if not (r.get("comvar_at_footprint") or r.get("comvar_nearby")):
            continue
        same_gene_icon = "&#10004;" if r.get("comvar_same_gene") else "&#10008;"
        same_tf_icon = "&#10004;" if r.get("comvar_same_tf") else "&#10008;"
        gene_color = "#27ae60" if r.get("comvar_same_gene") else "#e74c3c"
        tf_color = "#27ae60" if r.get("comvar_same_tf") else "#e74c3c"
        max_pip = r.get("comvar_max_pip", 0)
        pip_str = f"{max_pip:.3f}" if pd.notna(max_pip) else ""
        comvar_traits = str(r.get("comvar_traits", "")) if pd.notna(r.get("comvar_traits")) else ""
        coloc_rows.append(f"""<tr>
<td style="font-size:10px">{r['footprint_region']}</td>
<td>{r['rsID']}</td>
<td style="font-size:10px">{str(r.get('functional_TFs', ''))[:40]}</td>
<td>{r['TargetGene']}</td>
<td style="font-size:10px">{str(r.get('comvar_rsids', ''))[:50]}</td>
<td style="font-size:10px;font-weight:bold">{pip_str}</td>
<td style="font-size:10px">{comvar_traits[:30]}</td>
<td style="font-size:10px">{str(r.get('comvar_tfs', ''))[:40]}</td>
<td style="font-size:10px">{str(r.get('comvar_genes', ''))[:30]}</td>
<td style="color:{gene_color};text-align:center;font-size:14px">{same_gene_icon}</td>
<td style="color:{tf_color};text-align:center;font-size:14px">{same_tf_icon}</td>
</tr>""")

    # Build full assessment table rows
    table_rows = []
    for _, r in result.iterrows():
        novelty_color = {"Known": "#27ae60", "Partially Known": "#f39c12", "Novel": "#e74c3c"}.get(
            r["novelty_class"], "#95a5a6")
        tfs_str = str(r.get("functional_TFs", ""))
        tfs_display = tfs_str[:50] + "..." if len(tfs_str) > 50 else tfs_str
        alphag_h3k_str = f"{r['alphag_h3k27ac']:.2f}" if pd.notna(r.get("alphag_h3k27ac")) else ""
        alphag_atac_str = f"{r['alphag_atac']:.2f}" if pd.notna(r.get("alphag_atac")) else ""
        alphag_tf_sum = str(r.get("alphag_tf_summary", "")) if pd.notna(r.get("alphag_tf_summary")) else ""
        alphag_chip_str = alphag_tf_sum.split(";")[0].strip() if alphag_tf_sum else ""
        merged_chip_full = str(r.get("merged_chip_tfs", ""))
        merged_chip_n = r.get("merged_chip_n", 0)
        merged_top3 = "; ".join(merged_chip_full.split("; ")[:3])
        abc_max_str = f"{r['ABC_max']:.3f}" if pd.notna(r.get("ABC_max")) else ""
        bp_str = f"{r['min_burden_p']:.1e}" if pd.notna(r.get("min_burden_p")) else ""
        loo_str = f"{r['min_loo_p']:.3f}" if pd.notna(r.get("min_loo_p")) else ""
        mac_str = f"{int(r['max_MAC'])}" if pd.notna(r.get("max_MAC")) else ""
        crispr_summary = str(r.get("crispr_summary", "")) if pd.notna(r.get("crispr_summary")) else ""
        if r.get("crispr_gene_concordant"):
            crispr_color = "#27ae60"
        elif r.get("crispr_tested"):
            crispr_color = "#e67e22"
        else:
            crispr_color = "#999"
        comvar_loc = str(r.get("comvar_location", "")) if pd.notna(r.get("comvar_location")) else ""
        comvar_rsids_str = str(r.get("comvar_rsids", "")) if pd.notna(r.get("comvar_rsids")) else ""
        comvar_table_val = f"{comvar_loc}: {comvar_rsids_str}" if comvar_loc else ""
        has_comvar_tbl = r.get("comvar_at_footprint") or r.get("comvar_nearby")
        comvar_color = "#8e44ad" if has_comvar_tbl else "#999"
        table_rows.append(f"""<tr>
<td style="background:{novelty_color};color:white;font-weight:bold;text-align:center;padding:3px 6px;border-radius:3px;font-size:10px">{r['novelty_class']}</td>
<td>{r['rsID']}</td>
<td>{r['TargetGene']}</td>
<td style="font-size:9px;text-align:center">{r.get('enhancer_class', '') or ''}</td>
<td style="font-size:10px;text-align:center">{f"{r['distance']/1000:.1f}" if pd.notna(r.get('distance')) else ''}</td>
<td style="font-size:10px">{bp_str}</td>
<td style="font-size:10px">{loo_str}</td>
<td style="font-size:10px;text-align:center">{mac_str}</td>
<td style="text-align:center">{r['n_traits']}</td>
<td style="font-size:10px" title="{tfs_str}">{tfs_display}</td>
<td style="font-size:9px;text-align:center">{merged_chip_n}</td>
<td style="font-size:9px" title="{merged_chip_full}">{merged_top3}{'...' if merged_chip_n > 3 else ''}</td>
<td style="font-size:9px;color:{'#27ae60' if r.get('chip_confirmed_n', 0) > 0 else '#999'}" title="{r.get('chip_confirmed_tfs','')}">{str(r.get('chip_confirmed_tfs',''))[:60]}{'...' if len(str(r.get('chip_confirmed_tfs',''))) > 60 else ''}</td>
<td style="font-size:10px;text-align:center">{abc_max_str}</td>
<td style="font-size:9px;color:{comvar_color}" title="{comvar_table_val}">{comvar_table_val[:40]}{'...' if len(comvar_table_val) > 40 else ''}</td>
<td style="font-size:9px;color:{crispr_color}" title="{crispr_summary}">{crispr_summary}</td>
<td style="font-size:9px;text-align:center">{alphag_h3k_str}</td>
<td style="font-size:9px;text-align:center">{alphag_atac_str}</td>
<td style="font-size:9px" title="{alphag_tf_sum}">{alphag_chip_str}</td>
<td style="font-size:10px" title="{r.get('lit_classification','')}">{str(r.get('lit_classification',''))[:50]}</td>
<td style="font-weight:bold">{r['discovery_score']:.1f}</td>
</tr>""")

    scatter_json = json.dumps(scatter_data)
    tf_fam_names = json.dumps([f[0] for f in tf_fam_sorted])
    tf_fam_vals = json.dumps([f[1] for f in tf_fam_sorted])
    coloc_section = ""
    if coloc_rows:
        coloc_section = f"""
<div class="section">
<h2>Common Variant Co-localization at Rare Variant Footprints</h2>
<p style="color:#555;font-size:13px">Rare variant footprints that also contain GWFM credible set variants (PIP &gt; 0.1).
Co-localization of common and rare variants at the same regulatory element provides independent
genetic evidence that the footprint is functionally important. Common variant TF/gene annotations
are shown only for variants that also passed the comvar pipeline.</p>
<div style="overflow-x:auto">
<table>
<thead><tr>
<th>Footprint</th><th>Rare Variant</th><th>Rare TFs</th><th>Rare Gene</th>
<th>Credible Set Variant(s)</th><th>Max PIP</th><th>Traits</th>
<th>Common TFs</th><th>Common Gene(s)</th>
<th>Same Gene?</th><th>Same TF?</th>
</tr></thead>
<tbody>
{''.join(coloc_rows)}
</tbody>
</table>
</div>
</div>"""

    tf_fam_section = ""
    if tf_fam_sorted:
        tf_fam_section = '<div id="plot-tf-families" style="height:400px"></div>'

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Rare Variant Regulatory Discovery Report — K562</title>
<script src="https://cdn.plot.ly/plotly-2.27.0.min.js"></script>
<style>
body {{ font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; margin: 20px; background: #f5f5f5; }}
h1 {{ color: #2c3e50; border-bottom: 3px solid #8e44ad; padding-bottom: 10px; }}
h2 {{ color: #34495e; margin-top: 30px; }}
.summary-cards {{ display: flex; gap: 12px; margin: 20px 0; flex-wrap: wrap; }}
.card {{ padding: 15px 20px; border-radius: 8px; color: white; min-width: 140px; text-align: center; box-shadow: 0 2px 8px rgba(0,0,0,0.15); }}
.card .count {{ font-size: 32px; font-weight: bold; }}
.card .label {{ font-size: 12px; margin-top: 4px; }}
.desc-box {{ background: #f3eeff; border-left: 4px solid #8e44ad; padding: 15px; margin: 15px 0; border-radius: 4px; font-size: 13px; line-height: 1.6; }}
table {{ border-collapse: collapse; width: 100%; background: white; box-shadow: 0 1px 4px rgba(0,0,0,0.1); }}
th {{ background: #2c3e50; color: white; padding: 6px 8px; font-size: 11px; position: sticky; top: 0; }}
td {{ padding: 5px 8px; border-bottom: 1px solid #ecf0f1; font-size: 11px; }}
tr:hover {{ background: #f0f7ff; }}
.section {{ background: white; padding: 20px; border-radius: 8px; margin: 20px 0; box-shadow: 0 1px 4px rgba(0,0,0,0.1); }}
</style>
</head>
<body>
<div style="display:flex;align-items:center;gap:18px;margin-bottom:8px">
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 220 60" width="220" height="60">
  <g transform="translate(18,30)">
    <path d="M-10,-14 C-4,-8 4,-8 10,-14" stroke="#8e44ad" stroke-width="2.5" fill="none"/>
    <path d="M-10,-7 C-4,-1 4,-1 10,-7" stroke="#8e44ad" stroke-width="2.5" fill="none"/>
    <path d="M-10,0 C-4,6 4,6 10,0" stroke="#6c3483" stroke-width="2.5" fill="none"/>
    <path d="M-10,7 C-4,13 4,13 10,7" stroke="#6c3483" stroke-width="2.5" fill="none"/>
    <circle cx="0" cy="-3.5" r="3" fill="#f1c40f" stroke="#e67e22" stroke-width="1"/>
  </g>
  <text x="18" y="54" text-anchor="middle" font-size="8" font-family="Arial,sans-serif" fill="#555">Variant</text>
  <line x1="34" y1="30" x2="62" y2="30" stroke="#7f8c8d" stroke-width="2" marker-end="url(#arrowG)"/>
  <g transform="translate(82,30)">
    <ellipse cx="0" cy="-2" rx="14" ry="12" fill="#3498db" opacity="0.15"/>
    <text x="0" y="2" text-anchor="middle" font-size="13" font-weight="bold" font-family="Arial,sans-serif" fill="#2980b9">TF</text>
  </g>
  <text x="82" y="54" text-anchor="middle" font-size="8" font-family="Arial,sans-serif" fill="#555">Binding</text>
  <line x1="100" y1="30" x2="128" y2="30" stroke="#7f8c8d" stroke-width="2" marker-end="url(#arrowG)"/>
  <g transform="translate(152,28)">
    <rect x="-16" y="-8" width="28" height="16" rx="3" fill="#27ae60" opacity="0.15"/>
    <line x1="-12" y1="0" x2="10" y2="0" stroke="#27ae60" stroke-width="2.5"/>
    <polygon points="10,-4 18,0 10,4" fill="#27ae60"/>
    <rect x="-10" y="-3" width="6" height="6" rx="1" fill="#27ae60" opacity="0.5"/>
    <rect x="0" y="-3" width="6" height="6" rx="1" fill="#27ae60" opacity="0.5"/>
  </g>
  <text x="152" y="54" text-anchor="middle" font-size="8" font-family="Arial,sans-serif" fill="#555">Gene</text>
  <text x="200" y="22" font-size="11" font-weight="bold" font-family="Arial,sans-serif" fill="#2c3e50">var</text>
  <text x="200" y="34" font-size="11" font-weight="bold" font-family="Arial,sans-serif" fill="#8e44ad">TF</text>
  <text x="200" y="46" font-size="11" font-weight="bold" font-family="Arial,sans-serif" fill="#27ae60">Bridge</text>
  <defs><marker id="arrowG" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#7f8c8d"/></marker></defs>
</svg>
<div>
<h1 style="margin:0">Rare Variant Regulatory Discovery Report</h1>
<p style="color:#555;margin:4px 0 0 0;font-size:13px">Systematic ranking of {len(result)} rare driver variants from burden test leave-one-out analysis.
Combines burden test strength, TF binding changes, common variant co-localization, ChIP-seq evidence,
AlphaGenome predictions, pathway membership, and literature novelty.</p>
</div>
</div>

<div class="summary-cards">
<div class="card" style="background:#3498db"><div class="count">{len(result)}</div><div class="label">Total Variants</div></div>
<div class="card" style="background:#27ae60"><div class="count">{n_known}</div><div class="label">Known</div></div>
<div class="card" style="background:#f39c12"><div class="count">{n_partial}</div><div class="label">Partially Known</div></div>
<div class="card" style="background:#e74c3c"><div class="count">{n_novel}</div><div class="label">Novel</div></div>
<div class="card" style="background:#8e44ad"><div class="count">{n_comvar_fp}</div><div class="label">With Common Vars</div></div>
<div class="card" style="background:#2980b9"><div class="count">{n_gtex}({n_gtex_conc})</div><div class="label">GTEx eQTL (conc.)</div></div>
<div class="card" style="background:#16a085"><div class="count">{n_ot}({n_ot_conc})</div><div class="label">Open Targets (conc.)</div></div>
<div class="card" style="background:#7f8c8d"><div class="count">{mean_score:.1f}</div><div class="label">Mean Score</div></div>
</div>

<div class="desc-box">
<strong>Discovery score (0-17.0):</strong> Burden test signal (0-3) + LOO driver strength (0-1) + TF change type (0-2) +
multi-trait pleiotropy (0-2) + ABC score (0-1) + AlphaGenome H3K27ac/ATAC (0-0.5) +
common variant concordance (0-2) + ChIP evidence (0-1) + CRISPR (0-1.5) + GTEx eQTL (0-1.5) + Open Targets (0-1)<br>
<strong>Novelty:</strong> Known = TF&rarr;Gene in literature; Partially Known = gene in erythroid pathway but TF link uncharacterized;
Novel = neither established<br>
<strong>Common variant concordance:</strong> +1.0 if GWFM credible variant inside the footprint,
+0.5 if nearby (&le;500bp), +0.5 if same target gene, +0.5 if same functional TF<br>
<strong>GTEx eQTL:</strong> +1.0 if gene concordant, +0.25 if nearby only, +0.25 Whole Blood, +0.25 &ge;3 tissues<br>
<strong>Open Targets:</strong> +0.5 if L2G gene concordant, +0.25 if nearby only, +0.5&times;L2G score
</div>

<div id="plot-scatter" style="height:500px"></div>

<div class="section">
<h2>All Candidates (Ranked by Discovery Score)</h2>
<p style="color:#555;font-size:13px">All {len(result)} rare driver variants ranked by evidence strength.</p>
{''.join(top_cards)}
</div>

{coloc_section}

{tf_fam_section}

<h2>Full Assessment Table ({len(result)} variants)</h2>
<div style="overflow-x:auto;max-height:700px;overflow-y:auto">
<table>
<thead><tr>
<th>Novelty</th><th>rsID</th><th>Gene</th><th>Class</th><th>Dist (kb)</th>
<th>burden_p</th><th>LOO_p</th><th>MAC</th><th>#Traits</th>
<th>Functional TFs</th>
<th>#ChIP TFs</th><th>ChIP TFs at Variant (top 3)</th>
<th>ChIP-confirmed TFBS</th>
<th>ABC-Max</th><th>Common Var at FP</th>
<th>CRISPR</th>
<th>AlphaG H3K27ac</th><th>AlphaG ATAC</th><th>AlphaG TF ChIP</th>
<th>Lit. Classification</th><th>Discovery Score</th>
</tr></thead>
<tbody>
{''.join(table_rows)}
</tbody>
</table>
</div>

<div class="section">
<h2>Literature Sources</h2>
<p style="color:#555;font-size:13px">References supporting the curated knowledge base. All PMIDs verified against PubMed.</p>
<table style="font-size:12px">
<thead><tr><th style="width:100px">TF / Gene</th><th>Citation</th><th style="width:120px">PubMed</th></tr></thead>
<tbody>
{refs_html}
</tbody>
</table>
</div>

<script>
var sd = {scatter_json};
var colorMap = {{'Known': '#27ae60', 'Partially Known': '#f39c12', 'Novel': '#e74c3c'}};
var traces = [];
['Known', 'Partially Known', 'Novel'].forEach(function(cls) {{
    var idx = [];
    for (var i = 0; i < sd.novelty.length; i++) {{ if (sd.novelty[i] === cls) idx.push(i); }}
    if (idx.length === 0) return;
    traces.push({{
        x: idx.map(function(i) {{ return sd.neg_log_p[i]; }}),
        y: idx.map(function(i) {{ return sd.score[i]; }}),
        text: idx.map(function(i) {{ return sd.rsID[i]; }}),
        customdata: idx.map(function(i) {{
            return sd.rsID[i] + ' -> ' + sd.gene[i] +
                   '<br>TFs: ' + sd.tfs[i] +
                   '<br>Traits: ' + sd.n_traits[i] +
                   '<br>LOO_p: ' + sd.loo_p[i] +
                   '<br>MAC: ' + sd.mac[i];
        }}),
        mode: 'markers',
        marker: {{
            size: idx.map(function(i) {{ return Math.max(sd.n_traits[i] * 4, 10); }}),
            color: colorMap[cls],
            opacity: 0.8,
            line: {{ width: 1, color: '#333' }}
        }},
        name: cls,
        type: 'scatter',
        hovertemplate: '%{{customdata}}<br>-log10(burden_p)=%{{x:.1f}}<br>Score=%{{y:.1f}}<extra></extra>'
    }});
}});
Plotly.newPlot('plot-scatter', traces, {{
    title: 'Discovery Score vs Burden Test Strength — Colored by Novelty, Sized by #Traits',
    xaxis: {{ title: '-log10(burden_p)' }},
    yaxis: {{ title: 'Discovery Score' }},
    margin: {{ t: 60, b: 50 }},
    plot_bgcolor: 'white',
    hovermode: 'closest'
}}, {{ responsive: true }});

// TF family bar chart
var tfFamDiv = document.getElementById('plot-tf-families');
if (tfFamDiv) {{
    Plotly.newPlot('plot-tf-families', [{{
        x: {tf_fam_names},
        y: {tf_fam_vals},
        type: 'bar',
        marker: {{ color: '#e74c3c' }},
        text: {tf_fam_vals},
        textposition: 'outside'
    }}], {{
        title: 'TF Families Driving Novel Discoveries (Rare Variants)',
        yaxis: {{ title: 'Number of Novel Variants' }},
        xaxis: {{ title: 'TF Family' }},
        margin: {{ t: 60, b: 80 }},
        plot_bgcolor: 'white'
    }}, {{ responsive: true }});
}}
</script>
</body>
</html>"""

    with open(out_path, "w") as fh:
        fh.write(html)
    print(f"Report saved: {out_path}")


def main():
    print("Loading rare variant linkage table...")
    df = pd.read_csv(RAREVAR_LINKAGE)
    print(f"  {len(df)} rows, {df['rsID'].nunique()} unique variants")

    # Aggregate to per-variant summary
    print("Aggregating to per-variant summary...")
    summary = aggregate_rarevar_summary(df)
    print(f"  {len(summary)} variants after aggregation")

    # Load common variant footprint concordance (all credible set variants)
    print("Loading GWFM credible set variants for footprint co-localization...")
    rare_fps = summary["footprint_region"].unique().tolist()
    comvar_lookup = load_comvar_at_footprints(CREDIBLE_SET_DIR, COMVAR_GRN, rare_fps)

    # Load AlphaGenome TF ChIP scores
    print("Loading AlphaGenome TF ChIP scores for rare variants...")
    alphag_tf_data = load_alphag_tf_chip(RAREVAR_ALPHAG_SCORES, summary)
    print(f"  AlphaGenome TF ChIP for {len(alphag_tf_data)} variants")

    # Layer 1: Gene set enrichment
    print("Loading MSigDB gene sets...")
    go_sets = load_gmt(GO_GMT, ERYTHROID_KEYWORDS)
    c2_sets = load_gmt(C2_GMT, ERYTHROID_KEYWORDS)
    print(f"  GO erythroid sets: {len(go_sets)}, C2 erythroid sets: {len(c2_sets)}")

    pathway_results = {}
    for gene in summary["TargetGene"].unique():
        pathway_results[gene] = check_pathway_membership(gene, go_sets, c2_sets)

    # Layer 2: K562 ChIP-seq
    print("Loading K562 ChIP-seq peaks (this may take a moment)...")
    chip_peaks = load_chip_peaks(CHIP_BED)
    print(f"  {len(chip_peaks)} TFs with ChIP-seq data")

    print("Loading gene TSS coordinates...")
    gene_tss = load_gene_tss(GENE_INFO)

    # ENCODE narrowPeak (all phases)
    encode2_peaks = {}
    if os.path.isdir(ENCODE2_DIR):
        print("Loading ENCODE2 narrowPeak data...")
        encode2_peaks = load_encode4_narrowpeak(ENCODE2_DIR)
        print(f"  {len(encode2_peaks)} ENCODE2 TFs loaded")
    encode3_peaks = {}
    if os.path.isdir(ENCODE3_DIR):
        print("Loading ENCODE3 narrowPeak data...")
        encode3_peaks = load_encode4_narrowpeak(ENCODE3_DIR)
        print(f"  {len(encode3_peaks)} ENCODE3 TFs loaded")
    encode4_peaks = {}
    if os.path.isdir(ENCODE4_DIR):
        print("Loading ENCODE4 narrowPeak data...")
        encode4_peaks = load_encode4_narrowpeak(ENCODE4_DIR)
        print(f"  {len(encode4_peaks)} ENCODE4 TFs loaded")

    # CRISPR perturbation data
    crispr_df = pd.DataFrame()
    if os.path.isfile(CRISPR_DATA):
        print("Loading CRISPR perturbation benchmark data...")
        crispr_df = load_crispr_data(CRISPR_DATA)
        print(f"  {len(crispr_df)} enhancer-gene pairs")

    # GTEx eQTL co-localization
    gtex_lookup = {}
    if os.path.isfile(GTEX_EQTL):
        print("Loading GTEx eQTL variants for footprint co-localization...")
        gtex_lookup = load_gtex_at_footprints(GTEX_EQTL, rare_fps)

    # Open Targets co-localization
    ot_lookup = {}
    if os.path.isfile(OPENTARGETS_GWAS):
        print("Loading Open Targets variants for footprint co-localization...")
        ot_lookup = load_opentargets_at_footprints(OPENTARGETS_GWAS, rare_fps)

    # Load TF expression data
    tf_expr = {}
    if os.path.isfile(TF_EXPR):
        print("Loading TF expression data...")
        expr_df = pd.read_csv(TF_EXPR)
        tf_expr = dict(zip(expr_df["TF"], expr_df["K562_rna_tpm"]))
        print(f"  {len(tf_expr)} TFs with expression data")

    # Evaluate each variant
    print("Evaluating biology for each variant...")
    records = []
    for _, row in summary.iterrows():
        record = evaluate_rarevar(row, pathway_results, chip_peaks, gene_tss,
                                  encode4_peaks, crispr_df, comvar_lookup, alphag_tf_data,
                                  encode2_peaks=encode2_peaks,
                                  encode3_peaks=encode3_peaks,
                                  gtex_lookup=gtex_lookup, ot_lookup=ot_lookup,
                                  tf_expr=tf_expr)
        records.append(record)

    result = pd.DataFrame(records)
    result["discovery_score"] = result.apply(compute_rarevar_discovery_score, axis=1)
    result["tf_family"] = result["functional_TFs"].apply(get_tf_family)

    # Sort by discovery score descending
    result = result.sort_values("discovery_score", ascending=False).reset_index(drop=True)

    # Save CSV
    result.to_csv(OUT_CSV, index=False)
    print(f"\nSaved assessment: {OUT_CSV} ({len(result)} variants)")

    # Generate HTML report
    generate_rarevar_report(result, OUT_HTML)

    # Copy report to reports/ folder
    os.makedirs("reports", exist_ok=True)
    import shutil
    shutil.copy2(OUT_HTML, "reports/K562_rarevar_discovery_report.html")

    # Summary
    print("\n-- Novelty Summary --")
    for cls in ["Known", "Partially Known", "Novel"]:
        n = len(result[result["novelty_class"] == cls])
        print(f"  {cls:20s}: {n:3d}")

    n_at = result["comvar_at_footprint"].sum()
    n_nearby = result["comvar_nearby"].sum()
    print(f"\n-- Common Variant Co-localization --")
    print(f"  At footprint: {n_at}, Nearby (<=500bp): {n_nearby}, Total: {n_at + n_nearby}/{len(result)}")
    print(f"  Same target gene: {result['comvar_same_gene'].sum()}")
    print(f"  Same functional TF: {result['comvar_same_tf'].sum()}")

    if "gtex_nearby" in result.columns:
        n_gtex = result["gtex_nearby"].sum()
        n_gtex_conc = result["gtex_gene_concordant"].sum()
        print(f"\n-- GTEx eQTL Co-localization --")
        print(f"  With eQTL nearby: {n_gtex}/{len(result)}")
        print(f"  Gene concordant: {n_gtex_conc}")

    if "ot_nearby" in result.columns:
        n_ot = result["ot_nearby"].sum()
        n_ot_conc = result["ot_gene_concordant"].sum()
        print(f"\n-- Open Targets Co-localization --")
        print(f"  With OT variant nearby: {n_ot}/{len(result)}")
        print(f"  L2G gene concordant: {n_ot_conc}")

    print(f"\n-- Discovery Score --")
    print(f"  Mean: {result['discovery_score'].mean():.1f}")
    print(f"  Range: {result['discovery_score'].min():.1f} - {result['discovery_score'].max():.1f}")
    top3 = result.nlargest(3, "discovery_score")
    for _, r in top3.iterrows():
        print(f"  Top: {r['rsID']} -> {r['TargetGene']} ({r['novelty_class']}, score={r['discovery_score']:.1f})")


if __name__ == "__main__":
    main()
