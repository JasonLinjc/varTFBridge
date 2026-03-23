#!/usr/bin/env python3
"""Evaluate variant-TF-Gene-Trait links against known biology.

Combines three evidence layers:
  1. Gene set enrichment — MSigDB GO/curated pathways for erythroid/hematopoietic membership
  2. K562 ChIP-seq co-localization — TF binding near variant and near target gene TSS
  3. Curated literature knowledge base — known erythroid TF-gene regulatory relationships

Classifies each link as Known / Partially Known / Novel and scores discovery priority.
Evaluates ALL tiered variants (Gold + Silver), not just Gold.
"""

import os

import pandas as pd

# ── Paths ────────────────────────────────────────────────────────────────────
RELIABLE_LINKS = "results/comvar_gtex_footprint_annot/K562_comvar_reliable_links.csv"
LINKAGE_TABLE = "results/K562_comvar2grn.csv"
GO_GMT = "data/GSEA_MSigDB/c5.go.v2025.1.Hs.symbols.gmt"
C2_GMT = "data/GSEA_MSigDB/c2.all.v2025.1.Hs.symbols.gmt"
CHIP_BED = "data/TF_ChIP/encRegTfbsClusteredWithCells.K562.hg38.bed"
ENCODE2_DIR = "data/TF_ChIP/K562_narrowPeak/ENCODE2"
ENCODE3_DIR = "data/TF_ChIP/K562_narrowPeak/ENCODE3"
ENCODE4_DIR = "data/TF_ChIP/K562_narrowPeak/ENCODE4"
CRISPR_DATA = "data/CRISPR/EPCrisprBenchmark_ensemble_data_GRCh38.tsv.gz"
GENE_INFO = "data/gene_expr/Ensembl_v65.Gencode_v10.ENSG.gene_info.txt"
TF_EXPR = "data/gene_expr/TF_K562_GM12878_expression.csv"
OUT_DIR = "results/comvar_gtex_footprint_annot"

# ── Erythroid keyword patterns for GMT filtering ─────────────────────────────
ERYTHROID_KEYWORDS = [
    "ERYTHRO", "HEMATOPOIETIC", "MYELOID", "RED_BLOOD", "HEMOGLOBIN",
    "IRON_HOMEOSTASIS", "IRON_ION", "HEME_BIOSYNTHETIC", "HEME_METABOLIC",
    "MEGAKARYOCYTE", "PLATELET", "RETICULOCYTE", "GLOBIN",
]

# ── Literature references (verified PMIDs) ───────────────────────────────────
LITERATURE_REFS = {
    "GATA1": [
        {
            "authors": "Cantor AB, Orkin SH",
            "year": 2002,
            "title": "Transcriptional regulation of erythropoiesis: an affair involving multiple partners",
            "journal": "Oncogene",
            "pmid": "12032775",
        },
        {
            "authors": "Fujiwara T, O'Geen H, Keles S, et al.",
            "year": 2009,
            "title": "Discovering hematopoietic mechanisms through genome-wide analysis of GATA factor chromatin occupancy",
            "journal": "Mol Cell",
            "pmid": "19941826",
        },
    ],
    "GATA1::TAL1": [
        {
            "authors": "Cheng Y, Wu W, Kumar SA, et al.",
            "year": 2009,
            "title": "Erythroid GATA1 function revealed by genome-wide analysis of transcription factor occupancy, histone modifications, and mRNA expression",
            "journal": "Genome Res",
            "pmid": "19887574",
        },
        {
            "authors": "Wadman IA, Osada H, Grutz GG, et al.",
            "year": 1997,
            "title": "The LIM-only protein Lmo2 is a bridging molecule assembling an erythroid, DNA-binding complex which includes the TAL1, E47, GATA-1 and Ldb1 proteins",
            "journal": "EMBO J",
            "pmid": "9214632",
        },
    ],
    "KLF1": [
        {
            "authors": "Tallack MR, Whitington T, Yuen WS, et al.",
            "year": 2010,
            "title": "A global role for KLF1 in erythropoiesis revealed by ChIP-seq in primary erythroid cells",
            "journal": "Genome Res",
            "pmid": "20508144",
        },
        {
            "authors": "Siatecka M, Bieker JJ",
            "year": 2011,
            "title": "The multifunctional role of EKLF/KLF1 during erythropoiesis",
            "journal": "Blood",
            "pmid": "21613252",
        },
    ],
    "GATA2": [
        {
            "authors": "Bresnick EH, Katsumura KR, Lee HY, et al.",
            "year": 2012,
            "title": "Master regulatory GATA transcription factors: mechanistic principles and emerging links to hematologic malignancies",
            "journal": "Nucleic Acids Res",
            "pmid": "22492510",
        },
        {
            "authors": "Grass JA, Boyer ME, Pal S, et al.",
            "year": 2003,
            "title": "GATA-1-dependent transcriptional repression of GATA-2 via disruption of positive autoregulation and domain-wide chromatin remodeling",
            "journal": "Proc Natl Acad Sci USA",
            "pmid": "12857952",
        },
    ],
    "TAL1": [
        {
            "authors": "Kassouf MT, Hughes JR, Taylor S, et al.",
            "year": 2010,
            "title": "Genome-wide identification of TAL1's functional targets: insights into its mechanisms of action in primary erythroid cells",
            "journal": "Genome Res",
            "pmid": "20566737",
        },
    ],
    "NFE2": [
        {
            "authors": "Andrews NC, Erdjument-Bromage H, Davidson MB, et al.",
            "year": 1993,
            "title": "Erythroid transcription factor NF-E2 is a haematopoietic-specific basic-leucine zipper protein",
            "journal": "Nature",
            "pmid": "8469283",
        },
    ],
    "CTCF": [
        {
            "authors": "Splinter E, Heath H, Kooren J, et al.",
            "year": 2006,
            "title": "CTCF mediates long-range chromatin looping and local histone modification in the beta-globin locus",
            "journal": "Genes Dev",
            "pmid": "16951251",
        },
    ],
    "ID2": [
        {
            "authors": "Ji M, Li H, Suh HC, et al.",
            "year": 2008,
            "title": "Id2 intrinsically regulates lymphoid and erythroid development via interaction with different target proteins",
            "journal": "Blood",
            "pmid": "18523151",
        },
    ],
    "EGLN1": [
        {
            "authors": "Percy MJ, Zhao Q, Flores A, et al.",
            "year": 2006,
            "title": "A family with erythrocytosis establishes a role for prolyl hydroxylase domain protein 2 in oxygen homeostasis",
            "journal": "Proc Natl Acad Sci USA",
            "pmid": "16407130",
        },
        {
            "authors": "Haase VH",
            "year": 2013,
            "title": "Regulation of erythropoiesis by hypoxia-inducible factors",
            "journal": "Blood Rev",
            "pmid": "23291219",
        },
    ],
    "FTH1": [
        {
            "authors": "Muckenthaler MU, Rivella S, Hentze MW, Galy B",
            "year": 2017,
            "title": "A Red Carpet for Iron Metabolism",
            "journal": "Cell",
            "pmid": "28129536",
        },
    ],
    "CCND3": [
        {
            "authors": "Sankaran VG, Ludwig LS, Sicinska E, et al.",
            "year": 2012,
            "title": "Cyclin D3 coordinates the cell cycle during differentiation to regulate erythrocyte size and number",
            "journal": "Genes Dev",
            "pmid": "22929040",
        },
    ],
    "SP1": [
        {
            "authors": "Gillemans N, Tewari R, Lindeboom F, et al.",
            "year": 1998,
            "title": "Altered DNA-binding specificity mutants of EKLF and Sp1 show that EKLF is an activator of the beta-globin locus control region in vivo",
            "journal": "Genes Dev",
            "pmid": "9744863",
        },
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

# ── PubMed literature search results (verified 2026-03-16) ───────────────────
# Only rsIDs with >= 1 PubMed publication are listed; all others have 0 papers.
RSID_PUBMED = {
    "rs112233623": (1, "Reduced cyclin D3 expression in erythroid cells protects against malaria (Nature 2026)", True),
    "rs1991401": (3, "miRNA biogenesis pathway variants; liver fibrosis, breast cancer (2011-2014)", False),
    "rs2293607": (5, "Telomere shortening (TERC); alcohol use disorder, cancer (2022)", False),
    "rs4807542": (6, "GPX4 (glutathione peroxidase 4); oxidative stress, cancer (2012)", False),
    "rs2310998": (2, "IL-40 intergenic variant; rheumatoid arthritis, AML (2023)", False),
    "rs2278744": (2, "MDM2 polymorphism; cervical cancer (2014)", False),
    "rs2602431": (1, "CHK2 TagSNP; esophageal cancer in Kazakh/Han (2012)", False),
    "rs61955196": (1, "ABCB9 polymorphism; schizophrenia (2022)", False),
    "rs60700976": (1, "H3F3B/NSD2 interaction; schizophrenia (2020)", False),
    "rs2232015": (1, "PRMT6 candidate gene; oligozoospermia (2013)", False),
    "rs1968445": (1, "CDKN2D (p19); ovarian cancer prognosis (2013)", False),
}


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
                break  # one hit per TF is enough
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
    df = pd.read_csv(path, sep="\t")
    return df


def annotate_crispr(chrom, pos, target_gene, crispr_df):
    """Check if variant falls within a CRISPR-tested enhancer region.

    Returns dict with:
      - crispr_tested: bool (variant in any tested enhancer)
      - crispr_gene_concordant: bool (tested enhancer targets same gene, significant)
      - crispr_hits: list of dicts with details
    """
    overlaps = crispr_df[
        (crispr_df["chrom"] == chrom)
        & (crispr_df["chromStart"] <= pos)
        & (crispr_df["chromEnd"] >= pos)
    ]
    if len(overlaps) == 0:
        return {
            "crispr_tested": False,
            "crispr_gene_concordant": False,
            "crispr_summary": "",
            "crispr_best_pval": None,
            "crispr_best_effect": None,
        }
    # Find gene-concordant significant hits
    conc_sig = overlaps[
        (overlaps["measuredGeneSymbol"] == target_gene) & overlaps["Significant"]
    ]
    # Best concordant hit
    if len(conc_sig) > 0:
        best = conc_sig.sort_values("pValueAdjusted").iloc[0]
        summary = (
            f"{target_gene}(ES={best['EffectSize']:.3f},"
            f"p={best['pValueAdjusted']:.1e},{best['Dataset']})"
        )
        return {
            "crispr_tested": True,
            "crispr_gene_concordant": True,
            "crispr_summary": summary,
            "crispr_best_pval": best["pValueAdjusted"],
            "crispr_best_effect": best["EffectSize"],
        }
    # Gene concordant but not significant
    conc = overlaps[overlaps["measuredGeneSymbol"] == target_gene]
    if len(conc) > 0:
        best = conc.sort_values("pValueAdjusted").iloc[0]
        summary = (
            f"{target_gene}(ES={best['EffectSize']:.3f},"
            f"p={best['pValueAdjusted']:.1e},NS,{best['Dataset']})"
        )
        return {
            "crispr_tested": True,
            "crispr_gene_concordant": False,
            "crispr_summary": summary,
            "crispr_best_pval": best["pValueAdjusted"],
            "crispr_best_effect": best["EffectSize"],
        }
    # Tested but different genes only
    n_genes = overlaps["measuredGeneSymbol"].nunique()
    sig_genes = overlaps[overlaps["Significant"]]["measuredGeneSymbol"].unique()
    parts = []
    if len(sig_genes) > 0:
        parts.append(f"sig:{';'.join(sig_genes[:3])}")
    parts.append(f"{n_genes} genes tested, not {target_gene}")
    return {
        "crispr_tested": True,
        "crispr_gene_concordant": False,
        "crispr_summary": ", ".join(parts),
        "crispr_best_pval": None,
        "crispr_best_effect": None,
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


def compute_discovery_score(row):
    """Compute discovery score (0-14.5) based on evidence strength."""
    score = 0.0
    # PIP (0-3)
    score += min(row["max_PIP"], 1.0) * 3.0
    # TF change type (0-2)
    tf_str = str(row.get("functional_TFs", ""))
    if "Disrupt" in tf_str or "Create" in tf_str:
        score += 2.0
    elif "Increase" in tf_str or "Decrease" in tf_str:
        score += 1.0
    # Multi-trait pleiotropy (0-2)
    score += min(row["n_traits"] / 10, 1.0) * 2.0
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
    # External concordance (0-0.5)
    if row.get("external_concordance"):
        score += 0.5
    # ChIP overlap evidence (0-1)
    chip_confirmed = row.get("chip_confirmed_n", 0)
    merged_n = row.get("merged_chip_n", 0)
    if chip_confirmed > 0:
        score += 0.5  # functional TF confirmed by ChIP at variant
    if merged_n >= 10:
        score += 0.5  # regulatory hotspot (many TFs bound)
    # eQTL evidence (0-3)
    # GTEx concordant eQTL (0-1.5): 0.5 for concordant, +0.5 if ≥3 tissues, +0.5 if Whole_Blood
    if row.get("gtex_gene_concordant"):
        score += 0.5
        gtex_tissues = row.get("gtex_n_tissues", 0)
        if pd.notna(gtex_tissues) and gtex_tissues >= 3:
            score += 0.5
        if row.get("gtex_whole_blood"):
            score += 0.5
    # Open Targets L2G (0-1): scaled by score, concordance bonus
    ot_l2g = row.get("ot_l2g_score")
    if pd.notna(ot_l2g):
        score += min(float(ot_l2g), 1.0) * 0.5
        if row.get("ot_gene_concordant"):
            score += 0.5
    # CRISPR perturbation evidence (0-1.5)
    if row.get("crispr_gene_concordant"):
        score += 1.5  # strong functional validation
    elif row.get("crispr_tested"):
        score += 0.25  # tested but not concordant
    return round(min(score, 14.5), 2)


def evaluate_variant(row, pathway_results, chip_peaks, gene_tss, alphag_data,
                     encode4_peaks=None, encode2_peaks=None, encode3_peaks=None,
                     crispr_df=None, alphag_tf_data=None, tf_expr=None):
    """Evaluate a single variant across all evidence layers."""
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

    # Layer 2d: Cross-reference functional TFs with ChIP at exact variant position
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

    # AlphaGenome evidence (H3K27ac, ATAC, TF ChIP)
    alphag_h3k27ac = None
    alphag_atac = None
    if rsid in alphag_data:
        alphag_h3k27ac = alphag_data[rsid]["h3k27ac"]
        alphag_atac = alphag_data[rsid]["atac"]

    # AlphaGenome TF-specific ChIP scores (only variant-altered TFs)
    alphag_tf_summary = ""
    if alphag_tf_data and rsid in alphag_tf_data:
        tf_entries = alphag_tf_data[rsid]  # (motif_tf, alphag_tf, change, quantile)
        parts = [f"{alphag_tf}({change},Q={q:.2f})" for motif_tf, alphag_tf, change, q in tf_entries]
        alphag_tf_summary = "; ".join(parts)

    # CRISPR perturbation evidence
    if crispr_df is not None and len(crispr_df) > 0:
        crispr_result = annotate_crispr(chrom, pos, gene, crispr_df)
    else:
        crispr_result = {
            "crispr_tested": False, "crispr_gene_concordant": False,
            "crispr_summary": "", "crispr_best_pval": None,
            "crispr_best_effect": None,
        }

    record = {
        "rsID": rsid,
        "Chromosome": chrom,
        "Position": pos,
        "TargetGene": gene,
        "tier": row["tier"],
        "freq": row.get("freq"),
        "distance": row.get("distance"),
        "variant_class": row.get("variant_class", ""),
        "max_PIP": row["max_PIP"],
        "n_traits": row["n_traits"],
        "GWFM_traits": row["GWFM_traits"],
        "functional_TFs": row["functional_TFs"],
        "n_functional_TFs": row["n_functional_TFs"],
        "ABC_max": row["ABC_max"],
        "ABC_FP_max": row.get("ABC_FP_max"),
        "gtex_gene_concordant": row["gtex_gene_concordant"],
        "gtex_n_tissues": row.get("gtex_n_tissues", 0),
        "gtex_tissues": row.get("gtex_tissues", ""),
        "gtex_genes": row.get("gtex_genes", ""),
        "gtex_whole_blood": "Whole_Blood" in str(row.get("gtex_tissues", "")),
        "ot_gene_concordant": row["ot_gene_concordant"],
        "ot_l2g_gene": row.get("ot_l2g_gene"),
        "ot_l2g_score": row.get("ot_l2g_score"),
        "external_concordance": row["external_concordance"],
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
        "alphag_h3k27ac": alphag_h3k27ac,
        "alphag_atac": alphag_atac,
        "alphag_tf_summary": alphag_tf_summary,
        "merged_chip_tfs": "; ".join(f"{tf}(C={c},E2={e2},E3={e3},E4={e4})" for tf, c, e2, e3, e4 in merged_chip_entries),
        "merged_chip_n": merged_chip_n,
        "clustered_chip_n_tfs": clustered_n,
        "encode4_chip_n_tfs": encode4_n,
        "chip_confirmed_tfs": chip_confirmed_str,
        "chip_confirmed_n": chip_confirmed_n,
        "tf_annotated": tf_annotated,
        "crispr_tested": crispr_result["crispr_tested"],
        "crispr_gene_concordant": crispr_result["crispr_gene_concordant"],
        "crispr_summary": crispr_result["crispr_summary"],
        "crispr_best_pval": crispr_result["crispr_best_pval"],
        "crispr_best_effect": crispr_result["crispr_best_effect"],
    }
    ref_pmids = get_relevant_refs(record)
    record["lit_pmids"] = "; ".join(sorted(ref_pmids)) if ref_pmids else ""
    # PubMed rsID-level literature
    pm = RSID_PUBMED.get(rsid)
    record["pubmed_n_papers"] = pm[0] if pm else 0
    record["pubmed_context"] = pm[1] if pm else ""
    record["pubmed_erythroid_relevant"] = pm[2] if pm else False
    return record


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
    return "Other"


def generate_discovery_report(result, out_path):
    """Generate interactive Plotly HTML5 report for all-tier discovery analysis."""
    novelty_counts = result["novelty_class"].value_counts()
    n_known = novelty_counts.get("Known", 0)
    n_partial = novelty_counts.get("Partially Known", 0)
    n_novel = novelty_counts.get("Novel", 0)
    n_gold = len(result[result["tier"] == "Tier 1 (Gold)"])
    n_silver = len(result[result["tier"] == "Tier 2 (Silver)"])
    refs_html = build_references_html()

    # Build scatter plot data
    scatter_data = {"rsID": [], "gene": [], "pip": [], "score": [],
                    "novelty": [], "n_traits": [], "tier": [], "tfs": []}
    for _, r in result.iterrows():
        scatter_data["rsID"].append(r["rsID"])
        scatter_data["gene"].append(r["TargetGene"])
        scatter_data["pip"].append(r["max_PIP"])
        scatter_data["score"].append(r["discovery_score"])
        scatter_data["novelty"].append(r["novelty_class"])
        scatter_data["n_traits"].append(r["n_traits"])
        scatter_data["tier"].append(r["tier"])
        scatter_data["tfs"].append(str(r.get("functional_TFs", ""))[:50])

    # TF family distribution for novel variants
    novel_result = result[result["novelty_class"] == "Novel"]
    tf_family_counts = {}
    for _, r in novel_result.iterrows():
        families = get_tf_family(r.get("functional_TFs", ""))
        for fam in families.split("; "):
            if fam:
                tf_family_counts[fam] = tf_family_counts.get(fam, 0) + 1
    tf_fam_sorted = sorted(tf_family_counts.items(), key=lambda x: -x[1])

    # Top 30 discovery candidates (all novelty classes)
    top20 = result.nlargest(30, "discovery_score")
    top20_cards = []
    for rank, (_, r) in enumerate(top20.iterrows(), 1):
        novelty_color = {"Known": "#27ae60", "Partially Known": "#f39c12", "Novel": "#e74c3c"}.get(
            r["novelty_class"], "#95a5a6")
        bg_color = {"Known": "#eafaf1", "Partially Known": "#fef9e7", "Novel": "#fff5f5"}.get(
            r["novelty_class"], "#f5f5f5")
        # Build TF annotation table
        tf_annot_str = str(r.get("tf_annotated", "")) if pd.notna(r.get("tf_annotated")) and r.get("tf_annotated") else ""
        tf_table_rows = []
        if tf_annot_str:
            for entry in tf_annot_str.split("; "):
                if "[" not in entry:
                    continue
                tf_change_part = entry.split("[")[0]
                annot_part = entry.split("[")[1].rstrip("]")
                tf_name = tf_change_part.split("(")[0] if "(" in tf_change_part else tf_change_part
                change = tf_change_part.split("(")[1].rstrip(")") if "(" in tf_change_part else ""
                tpm_str = ""
                chip_str = ""
                for part in annot_part.split("|"):
                    if part.startswith("TPM:"):
                        tpm_str = part[4:]
                    elif part.startswith("ChIP:"):
                        chip_str = part[5:]
                tpm_color = "#27ae60" if any(float(v.split("=")[1]) >= 1.0 for v in tpm_str.split(",") if "=" in v and v.split("=")[1].replace(".", "").isdigit()) else "#e74c3c" if tpm_str != "N/A" else "#999"
                chip_color = "#27ae60" if chip_str not in ("no overlap", "no data") else "#e67e22" if chip_str == "no overlap" else "#999"
                change_color = "#e74c3c" if change in ("Create", "Disrupt") else "#f39c12" if change in ("Increase", "Decrease") else "#999"
                tf_table_rows.append(
                    f'<tr><td style="font-weight:bold">{tf_name}</td>'
                    f'<td style="color:{change_color}">{change}</td>'
                    f'<td style="color:{tpm_color}">{tpm_str}</td>'
                    f'<td style="color:{chip_color}">{chip_str}</td></tr>'
                )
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
        # Pre-compute V2G evidence for card
        card_abc = f"ABC-Max={r['ABC_max']:.3f}" if pd.notna(r.get("ABC_max")) else "ABC-Max=N/A"
        card_gtex_genes = str(r.get("gtex_genes", "")) if pd.notna(r.get("gtex_genes")) else ""
        if card_gtex_genes:
            card_gtex_n = int(r.get("gtex_n_tissues", 0))
            card_wb = ", incl. Whole Blood" if r.get("gtex_whole_blood") else ""
            card_gtex = f"GTEx eQTL: <strong>{card_gtex_genes}</strong> ({card_gtex_n} tissues{card_wb})"
        else:
            card_gtex = "GTEx eQTL: N/A"
        card_ot_gene = str(r.get("ot_l2g_gene", "")) if pd.notna(r.get("ot_l2g_gene")) else ""
        if card_ot_gene:
            card_ot_score = f"{r['ot_l2g_score']:.2f}" if pd.notna(r.get("ot_l2g_score")) else "?"
            card_ot = f"OT L2G: <strong>{card_ot_gene}</strong> (score={card_ot_score})"
        else:
            card_ot = "OT L2G: N/A"
        top20_cards.append(f"""<div style="background:{bg_color};border-left:4px solid {novelty_color};padding:12px;margin:8px 0;border-radius:4px">
<span style="background:{novelty_color};color:white;padding:2px 8px;border-radius:3px;font-size:11px;font-weight:bold">#{rank} {r['novelty_class']}</span>
&nbsp;<span style="background:#34495e;color:white;padding:2px 6px;border-radius:3px;font-size:10px">{r['tier']}</span>
<br><strong style="font-size:15px">{r['rsID']}</strong> &rarr; <strong style="font-size:15px">{r['TargetGene']}</strong>
&nbsp;|&nbsp; Dist={f"{r['distance']/1000:.1f}kb" if pd.notna(r.get('distance')) else 'N/A'} &nbsp;|&nbsp; MAF={min(r['freq'], 1-r['freq']):.1%} &nbsp;|&nbsp; PIP={r['max_PIP']:.3f} &nbsp;|&nbsp; {r['n_traits']} traits &nbsp;|&nbsp;
Discovery Score: <strong style="font-size:14px">{r['discovery_score']:.1f}</strong><br>
{tf_table_html}
{"<span style='font-size:11px;color:#8e44ad'>" + alphag_str + "</span><br>" if alphag_str else ""}
<span style="font-size:11px;color:#16a085">V2G: {card_abc} | {card_gtex} | {card_ot}</span><br>
<span style="font-size:11px;color:{'#27ae60' if r.get('crispr_gene_concordant') else '#e67e22' if r.get('crispr_tested') else '#999'}"><strong>CRISPR:</strong> {str(r.get('crispr_summary', '')) if r.get('crispr_tested') else 'Not tested'}</span><br>
<span style="font-size:11px;color:#2980b9">ChIP at variant ({card_merged_n} TFs, C=Clustered E2/3/4=ENCODE): {card_merged_top5}{'...' if card_merged_n > 5 else ''}</span><br>
<span style="font-size:11px;color:{'#27ae60' if r.get('chip_confirmed_n', 0) > 0 else '#999'}"><strong>ChIP-confirmed TFBS:</strong> {r.get('chip_confirmed_tfs', 'No functional TFs')}</span><br>
<span style="font-size:11px;color:#777">{r.get('lit_classification','')}</span>
</div>""")

    # Build table rows
    table_rows = []
    for _, r in result.iterrows():
        novelty_color = {
            "Known": "#27ae60", "Partially Known": "#f39c12", "Novel": "#e74c3c"
        }.get(r["novelty_class"], "#95a5a6")
        tier_color = {"Tier 1 (Gold)": "#f1c40f", "Tier 2 (Silver)": "#bdc3c7"}.get(
            r["tier"], "#95a5a6")
        tfs_str = str(r.get("functional_TFs", ""))
        tfs_display = tfs_str[:50] + "..." if len(tfs_str) > 50 else tfs_str
        alphag_h3k_str = f"{r['alphag_h3k27ac']:.2f}" if pd.notna(r.get("alphag_h3k27ac")) else ""
        alphag_atac_str = f"{r['alphag_atac']:.2f}" if pd.notna(r.get("alphag_atac")) else ""
        alphag_tf_sum = str(r.get("alphag_tf_summary", "")) if pd.notna(r.get("alphag_tf_summary")) else ""
        if alphag_tf_sum:
            top_tf = alphag_tf_sum.split(";")[0].strip()
            alphag_chip_str = top_tf
        else:
            alphag_chip_str = ""
        merged_chip_full = str(r.get("merged_chip_tfs", ""))
        merged_chip_n = r.get("merged_chip_n", 0)
        merged_top3 = "; ".join(merged_chip_full.split("; ")[:3])
        # Pre-compute V2G evidence cell values (avoid backslash in f-string)
        abc_max_str = f"{r['ABC_max']:.3f}" if pd.notna(r.get("ABC_max")) else ""
        gtex_genes_str = str(r.get("gtex_genes", "")) if pd.notna(r.get("gtex_genes")) else ""
        if gtex_genes_str:
            wb_tag = '<span style="color:#c0392b;font-weight:bold" title="Whole Blood eQTL"> WB</span>' if r.get("gtex_whole_blood") else ""
            concordant = r.get("gtex_gene_concordant")
            gtex_color = "#27ae60" if concordant else "#e74c3c"
            gtex_val = f"{gtex_genes_str}{wb_tag}"
        else:
            gtex_color = "#999"
            gtex_val = ""
        gtex_tissues_n = int(r.get("gtex_n_tissues", 0)) if r.get("gtex_n_tissues", 0) > 0 else ""
        ot_l2g_gene_str = str(r.get("ot_l2g_gene", "")) if pd.notna(r.get("ot_l2g_gene")) else ""
        if ot_l2g_gene_str:
            ot_concordant = r.get("ot_gene_concordant")
            ot_color = "#27ae60" if ot_concordant else "#e74c3c"
            ot_val = ot_l2g_gene_str
        else:
            ot_color = "#999"
            ot_val = ""
        ot_score_str = f"{r['ot_l2g_score']:.2f}" if pd.notna(r.get("ot_l2g_score")) else ""
        # CRISPR cell
        crispr_summary = str(r.get("crispr_summary", "")) if pd.notna(r.get("crispr_summary")) else ""
        if r.get("crispr_gene_concordant"):
            crispr_color = "#27ae60"
            crispr_val = crispr_summary
        elif r.get("crispr_tested"):
            crispr_color = "#e67e22"
            crispr_val = crispr_summary
        else:
            crispr_color = "#999"
            crispr_val = ""
        table_rows.append(f"""<tr>
<td style="background:{novelty_color};color:white;font-weight:bold;text-align:center;padding:3px 6px;border-radius:3px;font-size:10px">{r['novelty_class']}</td>
<td style="background:{tier_color};text-align:center;font-size:10px;padding:3px 4px;border-radius:3px">{r['tier'].split('(')[1].rstrip(')')}</td>
<td>{r['rsID']}</td>
<td>{r['TargetGene']}</td>
<td style="font-size:9px;text-align:center">{r.get('variant_class', '') or ''}</td>
<td style="font-size:10px;text-align:center">{f"{r['distance']/1000:.1f}" if pd.notna(r.get('distance')) else ''}</td>
<td>{f"{min(r['freq'], 1-r['freq']):.1%}" if pd.notna(r.get('freq')) else ''}</td>
<td>{r['max_PIP']:.3f}</td>
<td>{r['n_traits']}</td>
<td style="font-size:10px" title="{tfs_str}">{tfs_display}</td>
<td style="font-size:9px;text-align:center">{merged_chip_n}</td>
<td style="font-size:9px" title="{merged_chip_full}">{merged_top3}{'...' if merged_chip_n > 3 else ''}</td>
<td style="font-size:9px;color:{'#27ae60' if r.get('chip_confirmed_n', 0) > 0 else '#999'}" title="{r.get('chip_confirmed_tfs','')}">{str(r.get('chip_confirmed_tfs',''))[:60]}{'...' if len(str(r.get('chip_confirmed_tfs',''))) > 60 else ''}</td>
<td style="font-size:10px;text-align:center">{abc_max_str}</td>
<td style="font-size:10px;color:{gtex_color}" title="{gtex_genes_str}">{gtex_val}</td>
<td style="font-size:10px;text-align:center">{gtex_tissues_n}</td>
<td style="font-size:10px;color:{ot_color}">{ot_val}</td>
<td style="font-size:10px;text-align:center">{ot_score_str}</td>
<td style="font-size:9px;color:{crispr_color}" title="{crispr_summary}">{crispr_val}</td>
<td style="font-size:9px;text-align:center">{alphag_h3k_str}</td>
<td style="font-size:9px;text-align:center">{alphag_atac_str}</td>
<td style="font-size:9px" title="{alphag_tf_sum}">{alphag_chip_str}</td>
<td style="font-size:10px" title="{r.get('lit_classification','')}">{str(r.get('lit_classification',''))[:50]}</td>
<td style="font-size:10px" title="{r.get('pubmed_context','')}">{int(r.get('pubmed_n_papers',0)) if r.get('pubmed_n_papers',0) > 0 else ''}</td>
<td style="font-weight:bold">{r['discovery_score']:.1f}</td>
</tr>""")

    import json
    scatter_json = json.dumps(scatter_data)
    tf_fam_names = json.dumps([f[0] for f in tf_fam_sorted])
    tf_fam_vals = json.dumps([f[1] for f in tf_fam_sorted])

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Novel Regulatory Discovery Report — K562 Common Variants</title>
<script src="https://cdn.plot.ly/plotly-2.27.0.min.js"></script>
<style>
body {{ font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; margin: 20px; background: #f5f5f5; }}
h1 {{ color: #2c3e50; border-bottom: 3px solid #e74c3c; padding-bottom: 10px; }}
h2 {{ color: #34495e; margin-top: 30px; }}
.summary-cards {{ display: flex; gap: 12px; margin: 20px 0; flex-wrap: wrap; }}
.card {{ padding: 15px 20px; border-radius: 8px; color: white; min-width: 140px; text-align: center; box-shadow: 0 2px 8px rgba(0,0,0,0.15); }}
.card .count {{ font-size: 32px; font-weight: bold; }}
.card .label {{ font-size: 12px; margin-top: 4px; }}
.desc-box {{ background: #eef6ff; border-left: 4px solid #3498db; padding: 15px; margin: 15px 0; border-radius: 4px; font-size: 13px; line-height: 1.6; }}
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
  <!-- Variant node: DNA double helix snippet -->
  <g transform="translate(18,30)">
    <path d="M-10,-14 C-4,-8 4,-8 10,-14" stroke="#e74c3c" stroke-width="2.5" fill="none"/>
    <path d="M-10,-7 C-4,-1 4,-1 10,-7" stroke="#e74c3c" stroke-width="2.5" fill="none"/>
    <path d="M-10,0 C-4,6 4,6 10,0" stroke="#c0392b" stroke-width="2.5" fill="none"/>
    <path d="M-10,7 C-4,13 4,13 10,7" stroke="#c0392b" stroke-width="2.5" fill="none"/>
    <!-- SNP marker -->
    <circle cx="0" cy="-3.5" r="3" fill="#f1c40f" stroke="#e67e22" stroke-width="1"/>
  </g>
  <text x="18" y="54" text-anchor="middle" font-size="8" font-family="Arial,sans-serif" fill="#555">Variant</text>
  <!-- Bridge arrow 1 -->
  <line x1="34" y1="30" x2="62" y2="30" stroke="#7f8c8d" stroke-width="2" marker-end="url(#arrowG)"/>
  <!-- TF node: protein/zinc-finger shape -->
  <g transform="translate(82,30)">
    <ellipse cx="0" cy="-2" rx="14" ry="12" fill="#3498db" opacity="0.15"/>
    <text x="0" y="2" text-anchor="middle" font-size="13" font-weight="bold" font-family="Arial,sans-serif" fill="#2980b9">TF</text>
  </g>
  <text x="82" y="54" text-anchor="middle" font-size="8" font-family="Arial,sans-serif" fill="#555">Binding</text>
  <!-- Bridge arrow 2 -->
  <line x1="100" y1="30" x2="128" y2="30" stroke="#7f8c8d" stroke-width="2" marker-end="url(#arrowG)"/>
  <!-- Gene node: gene arrow -->
  <g transform="translate(152,28)">
    <rect x="-16" y="-8" width="28" height="16" rx="3" fill="#27ae60" opacity="0.15"/>
    <line x1="-12" y1="0" x2="10" y2="0" stroke="#27ae60" stroke-width="2.5"/>
    <polygon points="10,-4 18,0 10,4" fill="#27ae60"/>
    <!-- exon blocks -->
    <rect x="-10" y="-3" width="6" height="6" rx="1" fill="#27ae60" opacity="0.5"/>
    <rect x="0" y="-3" width="6" height="6" rx="1" fill="#27ae60" opacity="0.5"/>
  </g>
  <text x="152" y="54" text-anchor="middle" font-size="8" font-family="Arial,sans-serif" fill="#555">Gene</text>
  <!-- Bridge label -->
  <text x="200" y="22" font-size="11" font-weight="bold" font-family="Arial,sans-serif" fill="#2c3e50">var</text>
  <text x="200" y="34" font-size="11" font-weight="bold" font-family="Arial,sans-serif" fill="#e74c3c">TF</text>
  <text x="200" y="46" font-size="11" font-weight="bold" font-family="Arial,sans-serif" fill="#27ae60">Bridge</text>
  <defs><marker id="arrowG" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#7f8c8d"/></marker></defs>
</svg>
<div>
<h1 style="margin:0">Novel Regulatory Mechanism Discovery Report</h1>
<p style="color:#555;margin:4px 0 0 0;font-size:13px">Systematic ranking of {len(result)} tiered variants (Gold + Silver) for discovering
new erythroid regulatory mechanisms. Combines GWAS strength, TF binding changes, pathway membership,
K562 ChIP-seq evidence, AlphaGenome predictions, and literature novelty.</p>
</div>
</div>

<div class="summary-cards">
<div class="card" style="background:#f1c40f;color:#333"><div class="count">{n_gold}</div><div class="label">Gold Tier</div></div>
<div class="card" style="background:#95a5a6"><div class="count">{n_silver}</div><div class="label">Silver Tier</div></div>
<div class="card" style="background:#27ae60"><div class="count">{n_known}</div><div class="label">Known</div></div>
<div class="card" style="background:#f39c12"><div class="count">{n_partial}</div><div class="label">Partially Known</div></div>
<div class="card" style="background:#e74c3c"><div class="count">{n_novel}</div><div class="label">Novel</div></div>
<div class="card" style="background:#3498db"><div class="count">{len(result)}</div><div class="label">Total</div></div>
</div>

<div class="desc-box">
<strong>Discovery score (0-14.5):</strong> PIP (0-3) + TF change type (0-2) + multi-trait pleiotropy (0-2) +
ABC score (0-1) + AlphaGenome H3K27ac/ATAC (0-0.5) + external concordance (0-0.5) + ENCODE4 evidence (0-1) + eQTL (0-3) + CRISPR (0-1.5)<br>
<strong>Novelty:</strong> Known = TF&rarr;Gene in literature; Partially Known = gene in erythroid pathway but TF link uncharacterized;
Novel = neither established
</div>

<div id="plot-scatter" style="height:500px"></div>

<div class="section">
<h2>Top 30 Candidates</h2>
<p style="color:#555;font-size:13px">Highest-scoring Novel and Partially Known variants — strongest candidates for experimental follow-up</p>
{''.join(top20_cards)}
</div>

<div class="section">
<h2>Biological Hypotheses for Top Discovery Targets</h2>
<p style="color:#555;font-size:13px">Detailed mechanistic hypotheses for the two highest-scoring novel variants, integrating
all available computational evidence with published literature.</p>

<!-- ── TARGET 1: EP400 ─────────────────────────────────────────────────── -->
<div style="background:#fff5f5;border:2px solid #e74c3c;border-radius:8px;padding:20px;margin:20px 0">
<h3 style="color:#c0392b;margin-top:0">Target 1: rs57565032 &rarr; EP400 &nbsp;
<span style="background:#e74c3c;color:white;padding:3px 10px;border-radius:4px;font-size:12px">Novel &middot; Score 12.2</span>
<span style="background:#f1c40f;color:#333;padding:3px 10px;border-radius:4px;font-size:12px">Gold</span></h3>

<table style="font-size:12px;margin:12px 0;background:white">
<tr><th style="text-align:left;width:160px;background:#ecf0f1;color:#333">Evidence</th><th style="text-align:left;background:#ecf0f1;color:#333">Detail</th></tr>
<tr><td><strong>Variant</strong></td><td>chr12:131949845 T&gt;G (MAF=4.7%), within FOODIE footprint, <strong>in EP400 promoter</strong> (distance 222 bp, ABC=1.0)</td></tr>
<tr><td><strong>GWAS signal</strong></td><td>PIP=1.0 across 6 erythroid traits: MCH, MCV, MSCV, RBCDW, RBC, IRF</td></tr>
<tr><td><strong>TF disruption</strong></td><td>CTCF <strong>Disrupt</strong> (p=5.7e-5&rarr;NaN) &middot; RARG <strong>Disrupt</strong> (p=5.0e-5&rarr;NaN) &middot; ZNF460 Increase</td></tr>
<tr><td><strong>AlphaGenome</strong></td><td>H3K27ac quantile=<strong>0.987</strong> (strong enhancer effect) &middot; RAD21 ChIP quantile=<strong>&minus;0.999</strong> (cohesin loss)</td></tr>
<tr><td><strong>K562 ChIP-seq</strong></td><td>TF ChIP at variant &check; &middot; TF ChIP near gene &check;</td></tr>
<tr><td><strong>ENCODE ChIP-seq</strong></td><td><strong>Clustered peaks</strong>: Full details auto-populated in the table below (hover for all TFs).<br>
<strong>ENCODE narrowPeak</strong>: <strong>CTCF</strong> (signal=199) &check; &middot; <strong>RAD21</strong> (signal=281) &check; &middot; <strong>SMC3</strong> (signal=28) &check; &middot; <strong>STAG1</strong> &check;
&mdash; the entire cohesin complex confirmed at the variant.
Also: <strong>EP400 itself</strong> (signal=161) has a ChIP peak here, confirming autoregulatory binding.
65+ TFs with peaks at this position including GABPA, CREB1, CREM, NRF1, SOX6, RUNX1, E2F1, SMAD4.</td></tr>
<tr><td><strong>Open Targets</strong></td><td>45 studies, gene concordant (L2G=0.75) &middot; traits: IRF, MCH, MCV, RBC, RBCDW</td></tr>
<tr><td><strong>PubMed (rsID)</strong></td><td>Zero papers &mdash; completely unstudied</td></tr>
</table>

<h4 style="color:#2c3e50">What is known about EP400</h4>
<p style="font-size:12px;line-height:1.7">EP400 (p400/mDomino) is the catalytic ATPase of the <strong>TIP60/NuA4 chromatin remodeling complex</strong>.
It exchanges canonical histones H2A&rarr;H2A.Z and H3.1&rarr;H3.3 at enhancers and promoters during gene activation
(Pradhan et al. 2016, <em>Mol Cell</em>). The TIP60/EP400 complex structure was solved <strong>from K562 cells</strong> (Nature 2024),
confirming the complex is active in erythroid cells.</p>
<ul style="font-size:12px;line-height:1.7">
<li><strong>EP400 knockout mice are embryonic lethal at E11.5 with severe anemia</strong> &mdash; all globin genes downregulated,
primitive erythropoiesis abolished (Ueda et al. 2007)</li>
<li><strong>Conditional adult KO is lethal within 2 weeks</strong> &mdash; complete loss of all bone marrow cells including
erythroid lineage and HSPCs, abolished colony-forming activity (Fujii et al. 2010, <em>J Biol Chem</em> 285:28111)</li>
<li>Required for E2F1/MYC target gene activation and G2/M cell cycle progression</li>
<li>Maintains ROS homeostasis &mdash; depletion increases intracellular ROS and DNA damage
(Chan et al. 2010, <em>PLoS Genet</em>)</li>
</ul>

<h4 style="color:#c0392b">Hypothesis 1A: CTCF/cohesin boundary disruption deregulates EP400 promoter chromatin architecture</h4>
<p style="font-size:12px;line-height:1.7">The variant simultaneously disrupts CTCF binding (FIMO: ref p=5.7e-5 &rarr; alt NaN) and
AlphaGenome predicts near-complete loss of RAD21/cohesin binding (quantile=&minus;0.999). ENCODE narrowPeak
data confirms the <strong>entire cohesin complex</strong> is present at this exact position: CTCF (signal=199),
RAD21 (signal=281), SMC3, and STAG1. CTCF+cohesin together form chromatin loop boundaries.
We hypothesize that rs57565032 <strong>disrupts an insulator/boundary element at the EP400 promoter</strong>,
altering the local 3D chromatin domain. This would change which enhancers can contact the EP400 promoter,
either reducing or redirecting its regulatory inputs. The strong H3K27ac effect (quantile=0.987) indicates
the variant substantially shifts the enhancer landscape.</p>
<p style="font-size:12px;line-height:1.7">Notably, <strong>EP400 itself has a ChIP-seq peak at the variant</strong> (signal=161), suggesting an
autoregulatory feedback loop where EP400 binds its own promoter. Disruption of CTCF/cohesin at this
site could break this autoregulation, amplifying the downstream effect.</p>
<p style="font-size:12px;color:#555"><strong>Testable prediction:</strong> 4C-seq or Micro-C in K562 cells with ref vs alt allele would show altered
chromatin loop structure at the EP400 locus. CTCF ChIP-qPCR would show allele-specific binding loss.</p>

<h4 style="color:#c0392b">Hypothesis 1B: Loss of RARG binding removes retinoic acid-dependent EP400 activation during erythroid differentiation</h4>
<p style="font-size:12px;line-height:1.7">RARG (retinoic acid receptor gamma) binding is completely abolished (p=5.0e-5 &rarr; NaN).
Retinoic acid signaling is required for definitive erythropoiesis, and RAR acts by recruiting coactivator
complexes to remodel chromatin at target promoters. We hypothesize that the <strong>RARG site at the EP400
promoter provides retinoic acid-responsive transcriptional activation</strong> during erythroid differentiation.
The alt allele abolishes this, reducing EP400 expression specifically during RA-dependent stages.</p>
<p style="font-size:12px;line-height:1.7">Since EP400 itself deposits H2A.Z and H3.3 at enhancers, reduced EP400 would create a
<strong>feed-forward chromatin silencing cascade</strong>: less EP400 &rarr; less H2A.Z/H3.3 deposition &rarr;
reduced enhancer activity genome-wide &rarr; impaired activation of erythroid genes including globins.</p>
<p style="font-size:12px;color:#555"><strong>Testable prediction:</strong> K562 cells treated with ATRA would show allele-specific EP400 induction.
CRISPR base-editing of rs57565032 T&rarr;G would reduce EP400 mRNA and impair hemoglobin production.</p>

<h4 style="color:#c0392b">Hypothesis 1C: EP400 dosage modulates erythroid cell size and hemoglobin content via global chromatin remodeling</h4>
<p style="font-size:12px;line-height:1.7">The 6 associated traits (MCH, MCV, MSCV, RBCDW, RBC, IRF) all relate to
<strong>red cell size, hemoglobin content, and reticulocyte maturation</strong>. EP400 controls histone variant exchange
at thousands of enhancers genome-wide. We hypothesize that subtle quantitative changes in EP400 expression
(not complete loss, but the ~5&ndash;15% reduction expected from a regulatory variant in heterozygous carriers) globally reduce
enhancer activity during terminal erythroid differentiation:</p>
<ul style="font-size:12px;line-height:1.7">
<li>Smaller cells with less hemoglobin (MCV&darr;, MCH&darr;) due to reduced transcription of iron transport and globin genes</li>
<li>Increased RBC distribution width (RBCDW&uarr;) due to more heterogeneous differentiation timing</li>
<li>Altered reticulocyte fraction (IRF) due to delayed enucleation/maturation</li>
</ul>
<p style="font-size:12px;line-height:1.7"><strong>Significance for the field:</strong> EP400 would be the <strong>first chromatin remodeling ATPase identified
as a common-variant erythroid trait gene through GWAS fine-mapping</strong>. The mechanism &mdash; a promoter-proximal
CTCF/cohesin boundary + RARG site controlling a master chromatin remodeler &mdash; provides a clear mechanistic
chain from variant to phenotype.</p>

<h4 style="color:#2c3e50">Key references</h4>
<ul style="font-size:11px;color:#555;line-height:1.6">
<li>Ueda et al. (2007) &mdash; p400/mDomino in embryonic hematopoiesis. Embryonic lethal with anemia.</li>
<li>Fujii et al. (2010) <em>J Biol Chem</em> 285:28111 &mdash; Adult conditional KO: lethal, BM aplasia.</li>
<li>Pradhan et al. (2016) <em>Mol Cell</em> &mdash; EP400 deposits H3.3 at promoters/enhancers.</li>
<li>Chan et al. (2010) <em>PLoS Genet</em> &mdash; p400 controls ROS homeostasis.</li>
<li>TIP60/EP400 cryo-EM from K562 (Nature 2024)</li>
</ul>
</div>

<!-- ── TARGET 2: OSER1 ────────────────────────────────────────────────── -->
<div style="background:#fff5f5;border:2px solid #e74c3c;border-radius:8px;padding:20px;margin:20px 0">
<h3 style="color:#c0392b;margin-top:0">Target 2: rs41307187 &rarr; OSER1 &nbsp;
<span style="background:#e74c3c;color:white;padding:3px 10px;border-radius:4px;font-size:12px">Novel &middot; Score 11.1</span>
<span style="background:#f1c40f;color:#333;padding:3px 10px;border-radius:4px;font-size:12px">Gold</span></h3>

<table style="font-size:12px;margin:12px 0;background:white">
<tr><th style="text-align:left;width:160px;background:#ecf0f1;color:#333">Evidence</th><th style="text-align:left;background:#ecf0f1;color:#333">Detail</th></tr>
<tr><td><strong>Variant</strong></td><td>chr20:44210534 C&gt;T (MAF=24.5%), within FOODIE footprint, <strong>in OSER1 promoter</strong> (distance 116 bp, ABC=1.0)</td></tr>
<tr><td><strong>GWAS signal</strong></td><td>PIP=0.954 for RBCDW; also HLDRC, HLSRP, MSCV, RC, RP (6 traits total)</td></tr>
<tr><td><strong>TF disruption</strong></td><td><strong>All 6 GATA family members disrupted</strong>: GATA1::TAL1, GATA2, GATA3, GATA4, GATA5, GATA6 (all p_alt=NaN) + TRPS1 Disrupt</td></tr>
<tr><td><strong>AlphaGenome</strong></td><td>H3K27ac quantile=<strong>&minus;0.986</strong> &middot; ATAC quantile=<strong>&minus;0.988</strong> (strong chromatin closing) &middot; GATA2 ChIP quantile=<strong>&minus;0.999</strong></td></tr>
<tr><td><strong>K562 ChIP-seq</strong></td><td>TF ChIP at variant &check;</td></tr>
<tr><td><strong>ENCODE ChIP-seq</strong></td><td><strong>Clustered peaks</strong>: GATAD2A(426) &mdash; <strong>no GATA1, GATA2, or TAL1</strong> in the clustered dataset,
consistent with K562 potentially carrying the GATA-disrupting allele (chr20 has LOH in K562; Zhou et al. 2019 <em>Genome Res</em>), though K562 genotype at this position has not been directly confirmed.<br>
<strong>ENCODE2 narrowPeak</strong>: <strong>TAL1</strong> (signal=16.5, weak) &check; &middot;
<strong>GATA1</strong> &cross; &middot; <strong>GATA2</strong> &cross; &mdash; no narrowPeak within &plusmn;20 kb.<br>
Also bound: <strong>KLF1</strong> (signal=51) &middot; <strong>NRF1</strong> (signal=14,414) &middot; <strong>RUNX1</strong> &middot; <strong>SMAD1/4/5</strong> &middot;
<strong>E2F1/3/6/7</strong> &middot; <strong>ZBTB7A</strong> (LRF) &middot; <strong>GABPA</strong> (signal=663) &middot;
80+ TFs total at this position.</td></tr>
<tr><td><strong>Open Targets</strong></td><td>11 studies, gene concordant (L2G=0.85) &middot; traits: MCV, reticulocyte volume, platelet count</td></tr>
<tr><td><strong>PubMed (rsID)</strong></td><td>Zero papers &mdash; completely unstudied</td></tr>
</table>

<h4 style="color:#2c3e50">What is known about OSER1</h4>
<p style="font-size:12px;line-height:1.7">OSER1 (Oxidative Stress Responsive Serine Rich 1), also known as <strong>Perit1</strong>
(peroxide-inducible transcript 1) and <strong>HSPC207</strong> (hematopoietic stem/progenitor cell protein 207),
encodes a conserved ROS-defense protein:</p>
<ul style="font-size:12px;line-height:1.7">
<li><strong>Direct FOXO transcriptional target</strong> that reduces oxidative stress and extends lifespan across multiple
species (Song et al. 2024, <em>Nature Communications</em>)</li>
<li>Overexpression increases resistance to oxidative stress, starvation, and heat shock</li>
<li>Knockdown increases ROS production, causes mitochondrial fragmentation, decreases ATP production</li>
<li>Human OSER1 SNPs associated with longevity</li>
<li>Originally catalogued as <strong>HSPC207</strong> in a hematopoietic stem/progenitor cell cDNA library &mdash;
but its erythroid role has <strong>never been investigated</strong></li>
</ul>

<h4 style="color:#2c3e50">TRPS1 &mdash; the co-disrupted GATA repressor</h4>
<p style="font-size:12px;line-height:1.7">TRPS1 is an atypical GATA factor that <strong>represses</strong> (not activates) GATA-dependent transcription by
recruiting CHD4/NuRD chromatin remodeling complex. Critically, <strong>TRPS1 locus variants are GWAS-associated
with hematocrit, RBC count, hemoglobin, and reticulocyte count</strong> (Astle et al. 2016, <em>Cell</em>),
confirming its role in erythroid biology.</p>

<h4 style="color:#c0392b">Hypothesis 2A: GATA1::TAL1 disruption impairs oxidative stress defense during terminal
erythropoiesis &mdash; a second GATA1::TAL1 locus paralleling rs112233623&rarr;CCND3</h4>
<p style="font-size:12px;line-height:1.7">This is the most compelling parallel in the dataset. The known variant rs112233623 disrupts
the <strong>E-box/TAL1 half-site</strong> (position 15 of the MA0140.3 composite motif, C&rarr;T, prob 0.97&rarr;0.00)
to reduce CCND3 (cyclin D3). Here, rs41307187 disrupts the <strong>GATA core half-site</strong> (position 3, A&rarr;G
via RC of T&rarr;C, prob 1.00&rarr;0.00) of the same composite motif at a different target &mdash; OSER1.
The two variants target <strong>opposite halves</strong> of the GATA1::TAL1 heterodimer recognition sequence.</p>
<p style="font-size:12px;line-height:1.7"><strong>Important ChIP-seq observation:</strong> ENCODE narrowPeak data shows <strong>TAL1 has a ChIP peak
at the variant</strong> (signal=16.5), but <strong>GATA1 and GATA2 have no peaks within &plusmn;20 kb</strong>.
This is consistent with the biology of the GATA1::TAL1 heterodimer: at some composite sites, TAL1
acts as the primary DNA-contact factor while GATA1 is tethered indirectly via protein&ndash;protein
interaction rather than direct DNA binding (Kassouf et al. 2010, <em>Genome Res</em>; Wadman et al. 1997,
<em>EMBO J</em>). The variant abolishing the composite GATA1::TAL1 motif would thus primarily disrupt
TAL1&rsquo;s DNA contact, secondarily releasing the GATA1 tethered partner. The absence of independent
GATA1/2 ChIP peaks confirms that GATA binding here is TAL1-dependent.</p>
<p style="font-size:12px;line-height:1.7">During terminal erythroid differentiation, cells accumulate hemoglobin and face extreme
oxidative stress. FOXO3 is activated (via AKT downregulation as EpoR decreases) and transcribes
antioxidant genes including OSER1 (Marinkovic et al. 2007, <em>JCI</em>). We hypothesize that
<strong>GATA1::TAL1 provides an additional, erythroid-specific transcriptional input to OSER1</strong> on top of
FOXO3, ensuring sufficient antioxidant capacity during the hemoglobin-loading stage. The alt allele
(T, MAF=24.5%) abolishes this entire GATA binding platform, reducing OSER1 expression, leading to:</p>
<ul style="font-size:12px;line-height:1.7">
<li>Higher intracellular ROS during late erythropoiesis</li>
<li>More heterogeneous cell maturation (explaining RBCDW association, PIP=0.954)</li>
<li>Altered reticulocyte fraction and cell size (MSCV, HLSRP, HLDRC)</li>
</ul>
<p style="font-size:12px;line-height:1.7">The AlphaGenome prediction of strong chromatin closing (H3K27ac Q=&minus;0.986, ATAC Q=&minus;0.988) plus
near-complete GATA2 ChIP loss (Q=&minus;0.999) confirms that this variant converts an active GATA-bound
promoter element into a closed, inaccessible state.</p>
<p style="font-size:12px;color:#555"><strong>Testable prediction:</strong> OSER1 mRNA would show allele-specific expression in heterozygous erythroid
cells (lower from the T allele). K562 cells with CRISPR-edited C&rarr;T would have higher ROS, more
mitochondrial fragmentation, and impaired hemoglobin production.</p>

<h4 style="color:#2c3e50">Additional TFs at the OSER1 promoter (ENCODE narrowPeak)</h4>
<p style="font-size:12px;line-height:1.7">The OSER1 variant site is bound by 80+ TFs in K562, revealing a densely occupied regulatory element.
Key erythroid TFs beyond TAL1 include: <strong>KLF1</strong> (erythroid master regulator, signal=51),
<strong>ZBTB7A/LRF</strong> (fetal-to-adult globin switching, signal=35),
<strong>RUNX1</strong> (hematopoietic master regulator), <strong>SMAD1/4/5</strong> (BMP signaling in erythropoiesis),
and <strong>NRF1</strong> (signal=14,414 &mdash; the strongest peak at this site, consistent with NRF1&rsquo;s role as a
mitochondrial biogenesis master regulator). The presence of NRF1 further supports the mitochondrial
quality control hypothesis (2C below). <strong>GABPA</strong> (signal=663), <strong>E2F1/3/6/7</strong>,
and <strong>CBFA2T3/ETO2</strong> (known TAL1 complex co-factor) are also present.</p>

<h4 style="color:#c0392b">Hypothesis 2B: Simultaneous loss of GATA activation and TRPS1 repression creates deregulated OSER1 expression</h4>
<p style="font-size:12px;line-height:1.7">The variant abolishes binding for both activating GATAs (GATA1::TAL1, GATA2) and the repressive
GATA-family member TRPS1 (which recruits NuRD to dampen GATA-target expression). Wild-type OSER1 is
under <strong>dual GATA regulation</strong>: GATA1/2 activate it during erythropoiesis, while TRPS1 fine-tunes
the level. The alt allele removes both &mdash; losing activation reduces baseline expression, but also
losing the TRPS1 &ldquo;brake&rdquo; makes any residual expression unregulated.</p>
<p style="font-size:12px;line-height:1.7">This <strong>loss of regulatory precision</strong> would increase cell-to-cell variability in OSER1 expression,
directly explaining the RBCDW association: some cells have adequate antioxidant defense, others do not,
producing a wider cell size distribution.</p>
<p style="font-size:12px;color:#555"><strong>Testable prediction:</strong> Single-cell RNA-seq in heterozygous primary erythroid cells would show
higher OSER1 expression variance (not just mean shift) from the alt allele.</p>

<h4 style="color:#c0392b">Hypothesis 2C: OSER1 links the FOXO3&ndash;GATA1 axis to mitochondrial quality control during enucleation</h4>
<p style="font-size:12px;line-height:1.7">Terminal erythroid differentiation requires mitochondrial clearance (mitophagy) during enucleation.
FOXO3 drives this process, and OSER1 is a direct FOXO effector that maintains mitochondrial integrity.
We hypothesize that <strong>GATA1::TAL1 co-activates OSER1 alongside FOXO3 to coordinate ROS management
with mitophagy timing</strong>. In carriers of the alt allele, impaired OSER1 expression causes premature
mitochondrial fragmentation, producing:</p>
<ul style="font-size:12px;line-height:1.7">
<li>Reticulocytes with retained mitochondrial fragments (explaining IRF/reticulocyte volume associations)</li>
<li>Cells with suboptimal hemoglobin loading (explaining MCH/MCV effects)</li>
<li>A mixed population of normally and abnormally matured cells (explaining RBCDW)</li>
</ul>
<p style="font-size:12px;color:#555"><strong>Testable prediction:</strong> Flow cytometry for MitoTracker + Hoechst in differentiating erythroid
cells would show earlier mitochondrial depolarization in alt/alt cells.</p>

<h4 style="color:#2c3e50">Key references</h4>
<ul style="font-size:11px;color:#555;line-height:1.6">
<li>Song et al. (2024) <em>Nat Commun</em> &mdash; FOXO-regulated OSER1 reduces oxidative stress, extends lifespan.</li>
<li>Marinkovic et al. (2007) <em>JCI</em> &mdash; FOXO3 required for oxidative stress regulation in erythropoiesis.</li>
<li>Tothova et al. (2007) <em>Cell</em> &mdash; FoxOs as critical mediators of HSC resistance to oxidative stress.</li>
<li>Astle et al. (2016) <em>Cell</em> &mdash; TRPS1 GWAS associations with RBC count, hematocrit, hemoglobin, reticulocytes.</li>
<li>Malik et al. (2001) <em>PNAS</em> &mdash; TRPS1 as atypical GATA repressor via Ikaros-related domain.</li>
</ul>
</div>

<!-- ── COMBINED NARRATIVE ─────────────────────────────────────────────── -->
<div style="background:#eef6ff;border:2px solid #3498db;border-radius:8px;padding:20px;margin:20px 0">
<h3 style="color:#2980b9;margin-top:0">Combined Narrative: Two Chromatin-Level Mechanisms for Erythroid Cell Quality</h3>
<p style="font-size:12px;line-height:1.7">These two targets together reveal how common noncoding variants control
erythroid cell quality through two distinct chromatin-level mechanisms:</p>
<ol style="font-size:12px;line-height:1.8">
<li><strong>rs57565032&rarr;EP400:</strong> A promoter variant disrupts a CTCF/cohesin boundary and RARG binding
site, reducing expression of the master chromatin remodeling ATPase. This globally diminishes enhancer
activity during differentiation, affecting cell size and hemoglobin content.
<em>The variant modulates the chromatin remodeling machinery itself.</em></li>
<li><strong>rs41307187&rarr;OSER1:</strong> A promoter variant abolishes the entire GATA binding platform
(including the erythroid master regulator GATA1::TAL1), silencing a FOXO-regulated oxidative stress
defense gene. This impairs ROS management during the most oxidatively stressful phase of erythropoiesis.
<em>The variant disables a specific antioxidant effector during hemoglobin loading.</em></li>
</ol>
<p style="font-size:12px;line-height:1.7">Both are Gold-tier, promoter-proximal, PIP&asymp;1.0, zero prior publications,
with orthogonal computational validation (AlphaGenome chromatin + ChIP-seq + ABC enhancer&ndash;gene link).
The OSER1 story further parallels the published rs112233623&rarr;GATA1::TAL1&rarr;CCND3 mechanism.</p>
</div>

<!-- ── K562 LIMITATIONS ─────────────────────────────────────────────── -->
<div style="background:#fff3cd;border:2px solid #ffc107;border-radius:8px;padding:20px;margin:20px 0">
<h3 style="color:#856404;margin-top:0">&#9888; Important Caveat: K562 as a Model for Erythroid GWAS Variants</h3>
<p style="font-size:12px;line-height:1.7">All ChIP-seq evidence in this report comes from K562, a <strong>BCR-ABL+ chronic myelogenous
leukemia cell line</strong>. While K562 is widely used for erythroid studies, several features make it
an imperfect model for interpreting GWAS variant effects on normal erythropoiesis:</p>
<ul style="font-size:12px;line-height:1.7">
<li><strong>Aneuploidy and LOH:</strong> K562 has extensive chromosomal rearrangements, copy number changes, and
loss of heterozygosity. The genotype at any variant position may not represent normal diploid variation.
K562 may be homozygous for the risk or protective allele at specific loci, making it impossible to
observe allele-specific effects.</li>
<li><strong>Constitutive BCR-ABL signaling:</strong> BCR-ABL activates JAK/STAT, PI3K/AKT, and RAS/MAPK pathways
constitutively, which alters TF activity and chromatin state. For example, AKT phosphorylation keeps
FOXO3 cytoplasmic, so FOXO-dependent transcription (including OSER1) is suppressed.</li>
<li><strong>Blocked differentiation:</strong> K562 does not terminally differentiate or enucleate. TF binding
patterns during late erythropoiesis (polychromatic/orthochromatic stages) cannot be captured.</li>
<li><strong>Aberrant epigenome:</strong> Cancer-associated epigenetic changes may create or eliminate TF binding
sites independently of the variant genotype.</li>
</ul>
<p style="font-size:12px;line-height:1.7"><strong>Consequence for interpretation:</strong> The presence of a TF ChIP peak at a variant in K562 is
supportive evidence, but its <strong>absence does not prove the variant disrupts binding</strong> &mdash; the binding
may simply be absent due to K562&rsquo;s aberrant state. K562 genotype at each variant should be
confirmed from WGS data before drawing allele-specific conclusions. Validation in primary CD34+
erythroid cells or HUDEP-2 is essential.</p>
</div>

<!-- ── EXPERIMENTAL STRATEGY ──────────────────────────────────────────── -->
<div style="background:#f9f9f9;border:2px solid #7f8c8d;border-radius:8px;padding:20px;margin:20px 0">
<h3 style="color:#2c3e50;margin-top:0">Experimental Validation Strategy</h3>

<h4 style="color:#2c3e50">Cell model suitability</h4>
<table style="font-size:12px;margin:8px 0;background:white">
<tr><th style="text-align:left;width:200px;background:#ecf0f1;color:#333">Requirement</th>
<th style="text-align:center;background:#ecf0f1;color:#333">K562</th>
<th style="text-align:center;background:#ecf0f1;color:#333">HUDEP-2</th>
<th style="text-align:center;background:#ecf0f1;color:#333">Primary CD34+</th></tr>
<tr><td>GATA1/TAL1 expression</td><td style="text-align:center">&check;</td><td style="text-align:center">&check;</td><td style="text-align:center">&check;</td></tr>
<tr><td>CTCF/cohesin active</td><td style="text-align:center">&check;</td><td style="text-align:center">&check;</td><td style="text-align:center">&check;</td></tr>
<tr><td>EP400/TIP60 complex active</td><td style="text-align:center"><strong>&check;</strong> (cryo-EM)</td><td style="text-align:center">&check;</td><td style="text-align:center">&check;</td></tr>
<tr><td>FOXO3 nuclear activity</td><td style="text-align:center">&cross; (BCR-ABL&rarr;AKT)</td><td style="text-align:center">&check;</td><td style="text-align:center">&check;</td></tr>
<tr><td>Terminal differentiation</td><td style="text-align:center">&cross; (no enucleation)</td><td style="text-align:center">&check;</td><td style="text-align:center">&check;</td></tr>
<tr><td>Mitophagy / ROS peak</td><td style="text-align:center">&cross;</td><td style="text-align:center">&check;</td><td style="text-align:center">&check;</td></tr>
<tr><td>CRISPR editing feasibility</td><td style="text-align:center"><strong>&check;</strong></td><td style="text-align:center">&check;</td><td style="text-align:center">Limited</td></tr>
<tr><td>Pipeline data match</td><td style="text-align:center"><strong>&check;</strong> (all K562)</td><td style="text-align:center">Partial</td><td style="text-align:center">Partial</td></tr>
</table>

<h4 style="color:#2c3e50">Phase 1 &mdash; K562 (both targets, initial validation)</h4>
<ul style="font-size:12px;line-height:1.7">
<li><strong>EMSA</strong> with K562 nuclear extract &mdash; confirm allele-specific CTCF/RARG binding (EP400) and GATA1::TAL1 binding (OSER1)</li>
<li><strong>Luciferase reporter assay</strong> &mdash; ref vs alt enhancer activity for both promoter elements</li>
<li><strong>CRISPRi</strong> at both enhancers &mdash; measure EP400 and OSER1 mRNA changes, confirm regulatory link</li>
<li><strong>CRISPR base editing</strong> &mdash; introduce exact SNPs (T&rarr;G for EP400, C&rarr;T for OSER1); measure expression and hemoglobin</li>
</ul>

<h4 style="color:#2c3e50">Phase 2 &mdash; HUDEP-2 or primary CD34+ (OSER1, full mechanism)</h4>
<ul style="font-size:12px;line-height:1.7">
<li><strong>HUDEP-2</strong> with CRISPR base-edited OSER1 variant &mdash; differentiate, measure ROS (CellROX), mitochondrial
membrane potential (TMRE), enucleation rate, cell size distribution</li>
<li><strong>Primary CD34+ HSPCs</strong> from genotyped donors (rs41307187 CC vs CT vs TT) &mdash; ex vivo erythroid differentiation
(EPO + SCF + IL-3), measure OSER1 expression trajectory and ROS across differentiation stages</li>
<li>Allele-specific expression by <strong>single-cell RNA-seq</strong> in heterozygous donors</li>
</ul>

<h4 style="color:#2c3e50">Phase 3 &mdash; Chromatin architecture (EP400)</h4>
<ul style="font-size:12px;line-height:1.7">
<li><strong>4C-seq / Micro-C</strong> in K562 with ref vs alt allele at rs57565032 &mdash; test CTCF/cohesin boundary disruption hypothesis</li>
<li><strong>ATAC-seq + H2A.Z ChIP-seq</strong> after EP400 CRISPRi &mdash; quantify global enhancer activity reduction</li>
<li><strong>ATRA treatment</strong> (retinoic acid) in K562 with ref vs alt &mdash; test RARG-dependent activation hypothesis</li>
</ul>
</div>
</div>

<div id="plot-tf-families" style="height:400px"></div>

<h2>Full Assessment Table ({len(result)} variants)</h2>
<div style="overflow-x:auto;max-height:700px;overflow-y:auto">
<table>
<thead><tr>
<th>Novelty</th><th>Tier</th><th>rsID</th><th>Gene</th><th>Class</th><th>Dist (kb)</th><th>MAF</th><th>PIP</th><th>#Traits</th>
<th>Functional TFs</th>
<th>#ChIP TFs</th><th>ChIP TFs at Variant (top 3)</th>
<th>ChIP-confirmed TFBS</th>
<th>ABC-Max</th><th>GTEx eQTL Gene</th><th>#Tissues</th><th>OT L2G Gene</th><th>OT Score</th>
<th>CRISPR</th>
<th>AlphaG H3K27ac</th><th>AlphaG ATAC</th><th>AlphaG TF ChIP</th>
<th>Lit. Classification</th><th>PubMed</th><th>Discovery Score</th>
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
    traces.push({{
        x: idx.map(function(i) {{ return sd.pip[i]; }}),
        y: idx.map(function(i) {{ return sd.score[i]; }}),
        text: idx.map(function(i) {{ return sd.rsID[i] + ' -> ' + sd.gene[i] + '<br>Tier: ' + sd.tier[i] + '<br>TFs: ' + sd.tfs[i] + '<br>Traits: ' + sd.n_traits[i]; }}),
        mode: 'markers',
        marker: {{
            size: idx.map(function(i) {{ return Math.max(sd.n_traits[i] * 3, 6); }}),
            color: colorMap[cls],
            opacity: 0.75,
            line: {{ width: 1, color: '#333' }}
        }},
        name: cls,
        type: 'scatter',
        hovertemplate: '%{{text}}<br>PIP=%{{x:.3f}}<br>Score=%{{y:.1f}}<extra></extra>'
    }});
}});
Plotly.newPlot('plot-scatter', traces, {{
    title: 'Discovery Score vs GWAS PIP — Colored by Novelty, Sized by #Traits',
    xaxis: {{ title: 'Max PIP', range: [0, 1.05] }},
    yaxis: {{ title: 'Discovery Score' }},
    margin: {{ t: 60, b: 50 }},
    plot_bgcolor: 'white',
    hovermode: 'closest'
}}, {{ responsive: true }});

// TF family bar chart
Plotly.newPlot('plot-tf-families', [{{
    x: {tf_fam_names},
    y: {tf_fam_vals},
    type: 'bar',
    marker: {{ color: '#e74c3c' }},
    text: {tf_fam_vals},
    textposition: 'outside'
}}], {{
    title: 'TF Families Driving Novel Discoveries',
    yaxis: {{ title: 'Number of Novel Variants' }},
    xaxis: {{ title: 'TF Family' }},
    margin: {{ t: 60, b: 80 }},
    plot_bgcolor: 'white'
}}, {{ responsive: true }});
</script>
</body>
</html>"""

    with open(out_path, "w") as fh:
        fh.write(html)
    print(f"Report saved: {out_path}")


def main():
    print("Loading tiered variants...")
    df = pd.read_csv(RELIABLE_LINKS)
    tiered = df[df["tier"].isin(["Tier 1 (Gold)", "Tier 2 (Silver)"])].copy()
    print(f"  {len(tiered)} tiered variants (Gold: {(tiered['tier'] == 'Tier 1 (Gold)').sum()}, "
          f"Silver: {(tiered['tier'] == 'Tier 2 (Silver)').sum()})")

    # ── Merge ABC distance to target gene ────────────────────────────────────
    abc_fp_max = "results/var2gene_results/K562_comvar_ABC-FP-Max.csv"
    if os.path.isfile(abc_fp_max):
        abc_df = pd.read_csv(abc_fp_max, usecols=["rsID", "TargetGene", "distance", "class"])
        abc_df = abc_df.rename(columns={"class": "variant_class"})
        tiered = tiered.merge(abc_df[["rsID", "TargetGene", "distance", "variant_class"]],
                              on=["rsID", "TargetGene"], how="left")
        print(f"  Variant-gene distances loaded ({tiered['distance'].notna().sum()}/{len(tiered)})")

    # ── Load AlphaGenome data from linkage table ─────────────────────────────
    print("Loading AlphaGenome evidence...")
    linkage = pd.read_csv(LINKAGE_TABLE)
    alphag_data = {}  # rsID -> {"h3k27ac": quantile, "atac": quantile}
    for rsid, grp in linkage.groupby("rsID"):
        h3k27ac_q = grp["alphag_H3K27ac_quantile"].max()
        atac_q = grp["alphag_ATAC_quantile"].max()
        alphag_data[rsid] = {
            "h3k27ac": h3k27ac_q if pd.notna(h3k27ac_q) else None,
            "atac": atac_q if pd.notna(atac_q) else None,
        }
    print(f"  AlphaGenome data for {sum(1 for v in alphag_data.values() if v['h3k27ac'] is not None)} variants")

    # ── Load AlphaGenome TF ChIP scores (only for variant-altered TFs) ──────
    alphag_tf_chip = "results/K562_comvar_pip70_alphag_tf_chip.csv"
    alphag_tf_data = {}  # rsID -> list of (motif_TF, alphag_TF, quantile)
    if os.path.isfile(alphag_tf_chip):
        tf_chip_df = pd.read_csv(alphag_tf_chip)
        # Only keep rows where TF_motif is populated (functional TF altered by variant)
        tf_chip_df = tf_chip_df[tf_chip_df["TF_motif"].notna() & (tf_chip_df["TF_motif"] != "")]
        for rsid, grp in tf_chip_df.groupby("rsID"):
            entries = []
            for _, r in grp.iterrows():
                motif_tf = r.get("TF_motif")
                alphag_tf = r.get("TF_alphag")
                change = r.get("TF_change", "")
                q = r.get("alphag_TF_chip_quantile")
                if pd.notna(alphag_tf) and pd.notna(q):
                    entries.append((motif_tf, alphag_tf, change, q))
            if entries:
                entries.sort(key=lambda x: abs(x[3]), reverse=True)
                alphag_tf_data[rsid] = entries
        print(f"  AlphaGenome TF ChIP scores for {len(alphag_tf_data)} variants (functional TFs only)")

    # ── Layer 1: Gene set enrichment ─────────────────────────────────────────
    print("Loading MSigDB gene sets...")
    go_sets = load_gmt(GO_GMT, ERYTHROID_KEYWORDS)
    c2_sets = load_gmt(C2_GMT, ERYTHROID_KEYWORDS)
    print(f"  GO erythroid sets: {len(go_sets)}, C2 erythroid sets: {len(c2_sets)}")

    pathway_results = {}
    for gene in tiered["TargetGene"].unique():
        pathway_results[gene] = check_pathway_membership(gene, go_sets, c2_sets)

    # ── Layer 2: K562 ChIP-seq co-localization ───────────────────────────────
    print("Loading K562 ChIP-seq peaks (this may take a moment)...")
    chip_peaks = load_chip_peaks(CHIP_BED)
    print(f"  {len(chip_peaks)} TFs with ChIP-seq data")

    print("Loading gene TSS coordinates...")
    gene_tss = load_gene_tss(GENE_INFO)

    # ── Layer 2b: ENCODE narrowPeak (all phases) ────────────────────────────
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

    # ── Load CRISPR perturbation data ────────────────────────────────────────
    crispr_df = pd.DataFrame()
    if os.path.isfile(CRISPR_DATA):
        print("Loading CRISPR perturbation benchmark data...")
        crispr_df = load_crispr_data(CRISPR_DATA)
        print(f"  {len(crispr_df)} enhancer-gene pairs, "
              f"{crispr_df['Significant'].sum()} significant")
    else:
        print("  CRISPR data not found, skipping")

    # ── Load TF expression data ───────────────────────────────────────────────
    tf_expr_dict = {}
    if os.path.isfile(TF_EXPR):
        print("Loading TF expression data...")
        tf_expr_df = pd.read_csv(TF_EXPR)
        for _, r in tf_expr_df.iterrows():
            tf_expr_dict[r["TF"]] = r["K562_rna_tpm"]
        print(f"  {len(tf_expr_dict)} TFs with expression data")

    # ── Evaluate each variant ────────────────────────────────────────────────
    print("Evaluating biology for each variant...")
    records = []
    for _, row in tiered.iterrows():
        record = evaluate_variant(row, pathway_results, chip_peaks, gene_tss, alphag_data,
                                  encode4_peaks=encode4_peaks,
                                  encode2_peaks=encode2_peaks,
                                  encode3_peaks=encode3_peaks,
                                  crispr_df=crispr_df,
                                  alphag_tf_data=alphag_tf_data,
                                  tf_expr=tf_expr_dict)
        records.append(record)

    result = pd.DataFrame(records)
    result["discovery_score"] = result.apply(compute_discovery_score, axis=1)
    result["tf_family"] = result["functional_TFs"].apply(get_tf_family)

    # Sort by discovery score descending
    novelty_order = {"Novel": 0, "Partially Known": 1, "Known": 2}
    result["_sort"] = result["novelty_class"].map(novelty_order)
    result = result.sort_values(
        ["_sort", "discovery_score"], ascending=[True, False]
    ).drop(columns=["_sort"])

    # ── Save outputs ─────────────────────────────────────────────────────────
    os.makedirs(OUT_DIR, exist_ok=True)

    # All-tiers assessment
    out_all = os.path.join(OUT_DIR, "K562_all_tiers_biology_assessment.csv")
    result.to_csv(out_all, index=False)
    print(f"\nSaved all-tiers assessment: {out_all} ({len(result)} variants)")

    # Gold-tier only (backward compatible)
    gold_only = result[result["tier"] == "Tier 1 (Gold)"].copy()
    out_gold = os.path.join(OUT_DIR, "K562_gold_tier_biology_assessment.csv")
    gold_only.to_csv(out_gold, index=False)
    print(f"Saved Gold-tier assessment: {out_gold} ({len(gold_only)} variants)")

    # Discovery report
    out_html = os.path.join(OUT_DIR, "K562_novel_discovery_report.html")
    generate_discovery_report(result, out_html)

    # Also keep the old gold-tier report
    out_gold_html = os.path.join(OUT_DIR, "K562_gold_tier_biology_report.html")
    gold_for_report = gold_only.rename(columns={"discovery_score": "experimental_priority"})
    generate_gold_report(gold_for_report, out_gold_html)

    # Copy reports to reports/ folder
    os.makedirs("reports", exist_ok=True)
    import shutil
    shutil.copy2(out_html, "reports/K562_novel_discovery_report.html")
    shutil.copy2(out_gold_html, "reports/K562_gold_tier_biology_report.html")

    # ── Summary ──────────────────────────────────────────────────────────────
    print("\n── Novelty Summary (All Tiers) ──")
    for cls in ["Known", "Partially Known", "Novel"]:
        n = len(result[result["novelty_class"] == cls])
        g = len(result[(result["novelty_class"] == cls) & (result["tier"] == "Tier 1 (Gold)")])
        s = len(result[(result["novelty_class"] == cls) & (result["tier"] == "Tier 2 (Silver)")])
        print(f"  {cls:20s}: {n:3d} total ({g} Gold, {s} Silver)")

    print("\n── ChIP-seq Evidence ──")
    clust_any = (result["clustered_chip_n_tfs"] > 0).sum()
    enc4_any = (result["encode4_chip_n_tfs"] > 0).sum()
    print(f"  Clustered ChIP at variant (exact): {clust_any}/{len(result)}")
    print(f"  ENCODE4 narrowPeak at variant (exact): {enc4_any}/{len(result)}")
    print(f"  Median clustered TFs per variant: {result['clustered_chip_n_tfs'].median():.0f}")
    print(f"  Median ENCODE4 TFs per variant: {result['encode4_chip_n_tfs'].median():.0f}")
    confirmed_any = (result["chip_confirmed_n"] > 0).sum()
    print(f"  Variants with ChIP-confirmed TFBS: {confirmed_any}/{len(result)}")

    crispr_tested = result["crispr_tested"].sum()
    crispr_conc = result["crispr_gene_concordant"].sum()
    print(f"\n── CRISPR Perturbation Evidence ──")
    print(f"  Variants in CRISPR-tested enhancers: {crispr_tested}/{len(result)}")
    print(f"  Gene-concordant significant: {crispr_conc}/{len(result)}")

    print("\n── Top 10 Novel Discovery Candidates ──")
    top = result[result["novelty_class"] != "Known"].nlargest(10, "discovery_score")
    for rank, (_, r) in enumerate(top.iterrows(), 1):
        print(
            f"  {rank:2d}. {r['rsID']:20s} -> {str(r['TargetGene']):10s} | "
            f"{r['tier'].split('(')[1].rstrip(')'):<6s} | "
            f"PIP={r['max_PIP']:.3f} | {r['n_traits']} traits | "
            f"Score={r['discovery_score']:.1f} | {r['novelty_class']}"
        )

    print("\nDone.")


def generate_gold_report(result, out_path):
    """Generate the backward-compatible Gold-tier-only report."""
    novelty_counts = result["novelty_class"].value_counts()
    n_known = novelty_counts.get("Known", 0)
    n_partial = novelty_counts.get("Partially Known", 0)
    n_novel = novelty_counts.get("Novel", 0)
    refs_html = build_references_html()

    table_rows = []
    for _, r in result.iterrows():
        novelty_color = {
            "Known": "#27ae60", "Partially Known": "#f39c12", "Novel": "#e74c3c"
        }.get(r["novelty_class"], "#95a5a6")
        tfs_str = str(r.get("functional_TFs", ""))
        tfs_display = tfs_str[:60] + "..." if len(tfs_str) > 60 else tfs_str
        pathways_str = str(r.get("pathway_hits", ""))
        pathways_display = pathways_str[:80] + "..." if len(pathways_str) > 80 else pathways_str
        priority = r.get("experimental_priority", "")
        priority_display = f"{priority:.1f}" if pd.notna(priority) else ""
        # Pre-compute V2G cell values
        g_abc_max = f"{r['ABC_max']:.3f}" if pd.notna(r.get("ABC_max")) else ""
        g_gtex_genes = str(r.get("gtex_genes", "")) if pd.notna(r.get("gtex_genes")) else ""
        if g_gtex_genes:
            g_gtex_color = "#27ae60" if r.get("gtex_gene_concordant") else "#e74c3c"
            g_wb_tag = ' <span style="color:#c0392b;font-weight:bold" title="Whole Blood eQTL">WB</span>' if r.get("gtex_whole_blood") else ""
            g_gtex_val = f"{g_gtex_genes}{g_wb_tag}"
        else:
            g_gtex_color = "#999"
            g_gtex_val = ""
        g_gtex_tissues_n = int(r.get("gtex_n_tissues", 0)) if r.get("gtex_n_tissues", 0) > 0 else ""
        g_ot_gene = str(r.get("ot_l2g_gene", "")) if pd.notna(r.get("ot_l2g_gene")) else ""
        g_ot_color = "#27ae60" if r.get("ot_gene_concordant") else "#e74c3c" if g_ot_gene else "#999"
        g_ot_score_str = f"{r['ot_l2g_score']:.2f}" if pd.notna(r.get("ot_l2g_score")) else ""
        table_rows.append(f"""<tr>
<td style="background:{novelty_color};color:white;font-weight:bold;text-align:center;padding:4px 8px;border-radius:4px">{r['novelty_class']}</td>
<td>{r['rsID']}</td><td>{r['TargetGene']}</td><td style="font-size:9px;text-align:center">{r.get('variant_class', '') or ''}</td><td style="font-size:10px;text-align:center">{f"{r['distance']/1000:.1f}" if pd.notna(r.get('distance')) else ''}</td><td>{f"{min(r['freq'], 1-r['freq']):.1%}" if pd.notna(r.get('freq')) else ''}</td><td>{r['max_PIP']:.3f}</td><td>{r['n_traits']}</td>
<td style="font-size:10px" title="{r.get('GWFM_traits','')}">{str(r.get('GWFM_traits',''))[:40]}</td>
<td style="font-size:10px" title="{tfs_str}">{tfs_display}</td>
<td style="font-size:10px;text-align:center">{g_abc_max}</td>
<td style="font-size:10px;color:{g_gtex_color}" title="{g_gtex_genes}">{g_gtex_val}</td>
<td style="font-size:10px;text-align:center">{g_gtex_tissues_n}</td>
<td style="font-size:10px;color:{g_ot_color}">{g_ot_gene}</td>
<td style="font-size:10px;text-align:center">{g_ot_score_str}</td>
<td style="font-size:10px" title="{r.get('lit_classification','')}">{r.get('lit_classification','')}</td>
<td style="font-size:10px" title="{pathways_str}">{pathways_display}</td>
<td style="font-weight:bold">{priority_display}</td></tr>""")

    html = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>Gold-Tier Biology Assessment — K562 Common Variants</title>
<script src="https://cdn.plot.ly/plotly-2.27.0.min.js"></script>
<style>
body {{ font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; margin: 20px; background: #f5f5f5; }}
h1 {{ color: #2c3e50; border-bottom: 3px solid #3498db; padding-bottom: 10px; }}
h2 {{ color: #34495e; margin-top: 30px; }}
.summary-cards {{ display: flex; gap: 15px; margin: 20px 0; flex-wrap: wrap; }}
.card {{ padding: 20px; border-radius: 8px; color: white; min-width: 180px; text-align: center; box-shadow: 0 2px 8px rgba(0,0,0,0.15); }}
.card .count {{ font-size: 36px; font-weight: bold; }}
.card .label {{ font-size: 14px; margin-top: 5px; }}
.desc-box {{ background: #eef6ff; border-left: 4px solid #3498db; padding: 15px; margin: 15px 0; border-radius: 4px; font-size: 14px; line-height: 1.6; }}
table {{ border-collapse: collapse; width: 100%; background: white; box-shadow: 0 1px 4px rgba(0,0,0,0.1); }}
th {{ background: #2c3e50; color: white; padding: 8px 10px; font-size: 12px; position: sticky; top: 0; }}
td {{ padding: 6px 10px; border-bottom: 1px solid #ecf0f1; font-size: 11px; }}
tr:hover {{ background: #f0f7ff; }}
.section {{ background: white; padding: 20px; border-radius: 8px; margin: 20px 0; box-shadow: 0 1px 4px rgba(0,0,0,0.1); }}
</style></head><body>
<div style="display:flex;align-items:center;gap:18px;margin-bottom:8px">
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 220 60" width="220" height="60">
  <g transform="translate(18,30)">
    <path d="M-10,-14 C-4,-8 4,-8 10,-14" stroke="#e74c3c" stroke-width="2.5" fill="none"/>
    <path d="M-10,-7 C-4,-1 4,-1 10,-7" stroke="#e74c3c" stroke-width="2.5" fill="none"/>
    <path d="M-10,0 C-4,6 4,6 10,0" stroke="#c0392b" stroke-width="2.5" fill="none"/>
    <path d="M-10,7 C-4,13 4,13 10,7" stroke="#c0392b" stroke-width="2.5" fill="none"/>
    <circle cx="0" cy="-3.5" r="3" fill="#f1c40f" stroke="#e67e22" stroke-width="1"/>
  </g>
  <text x="18" y="54" text-anchor="middle" font-size="8" font-family="Arial,sans-serif" fill="#555">Variant</text>
  <line x1="34" y1="30" x2="62" y2="30" stroke="#7f8c8d" stroke-width="2" marker-end="url(#arrowG2)"/>
  <g transform="translate(82,30)">
    <ellipse cx="0" cy="-2" rx="14" ry="12" fill="#3498db" opacity="0.15"/>
    <text x="0" y="2" text-anchor="middle" font-size="13" font-weight="bold" font-family="Arial,sans-serif" fill="#2980b9">TF</text>
  </g>
  <text x="82" y="54" text-anchor="middle" font-size="8" font-family="Arial,sans-serif" fill="#555">Binding</text>
  <line x1="100" y1="30" x2="128" y2="30" stroke="#7f8c8d" stroke-width="2" marker-end="url(#arrowG2)"/>
  <g transform="translate(152,28)">
    <rect x="-16" y="-8" width="28" height="16" rx="3" fill="#27ae60" opacity="0.15"/>
    <line x1="-12" y1="0" x2="10" y2="0" stroke="#27ae60" stroke-width="2.5"/>
    <polygon points="10,-4 18,0 10,4" fill="#27ae60"/>
    <rect x="-10" y="-3" width="6" height="6" rx="1" fill="#27ae60" opacity="0.5"/>
    <rect x="0" y="-3" width="6" height="6" rx="1" fill="#27ae60" opacity="0.5"/>
  </g>
  <text x="152" y="54" text-anchor="middle" font-size="8" font-family="Arial,sans-serif" fill="#555">Gene</text>
  <text x="200" y="22" font-size="11" font-weight="bold" font-family="Arial,sans-serif" fill="#2c3e50">var</text>
  <text x="200" y="34" font-size="11" font-weight="bold" font-family="Arial,sans-serif" fill="#e74c3c">TF</text>
  <text x="200" y="46" font-size="11" font-weight="bold" font-family="Arial,sans-serif" fill="#27ae60">Bridge</text>
  <defs><marker id="arrowG2" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#7f8c8d"/></marker></defs>
</svg>
<div>
<h1 style="margin:0">Gold-Tier TF-Gene-Trait Biology Assessment</h1>
<p style="color:#555;margin:4px 0 0 0;font-size:13px">Systematic evaluation of {len(result)} Gold-tier variant&rarr;TF&rarr;gene&rarr;trait links
against known erythroid biology, K562 ChIP-seq evidence, and pathway databases.</p>
</div>
</div>
<div class="summary-cards">
<div class="card" style="background:#27ae60"><div class="count">{n_known}</div><div class="label">Known</div></div>
<div class="card" style="background:#f39c12"><div class="count">{n_partial}</div><div class="label">Partially Known</div></div>
<div class="card" style="background:#e74c3c"><div class="count">{n_novel}</div><div class="label">Novel</div></div>
<div class="card" style="background:#3498db"><div class="count">{len(result)}</div><div class="label">Total Gold</div></div>
</div>
<div class="desc-box">
<strong>Evidence layers:</strong><br>
1. <strong>Gene set enrichment</strong> — MSigDB GO Biological Process & curated pathways (erythroid/hematopoietic keywords)<br>
2. <strong>K562 ChIP-seq</strong> — ENCODE TF peaks within &plusmn;5kb of variant and &plusmn;100kb of target gene TSS<br>
3. <strong>Curated literature KB</strong> — Known erythroid TF&rarr;gene regulatory relationships from review literature<br><br>
<strong>Novelty classification:</strong>
Known = TF&rarr;Gene in literature KB;
Partially Known = gene in erythroid pathway but TF link uncharacterized;
Novel = neither TF&rarr;Gene nor gene role well-established
</div>
<div id="plot-novelty" style="height:400px"></div>
<h2>Full Assessment Table</h2>
<div style="overflow-x:auto;max-height:600px;overflow-y:auto">
<table><thead><tr>
<th>Novelty</th><th>rsID</th><th>Target Gene</th><th>Class</th><th>Dist (kb)</th><th>MAF</th><th>Max PIP</th><th>#Traits</th>
<th>GWFM Traits</th><th>Functional TFs</th>
<th>ABC-Max</th><th>GTEx eQTL Gene</th><th>#Tissues</th><th>OT L2G Gene</th><th>OT Score</th>
<th>Lit. Classification</th><th>Pathway Hits</th><th>Priority</th>
</tr></thead><tbody>{''.join(table_rows)}</tbody></table></div>
<div class="section">
<h2>Literature Sources</h2>
<p style="color:#555;font-size:13px">References supporting the curated knowledge base. All PMIDs verified against PubMed.</p>
<table style="font-size:12px">
<thead><tr><th style="width:100px">TF / Gene</th><th>Citation</th><th style="width:120px">PubMed</th></tr></thead>
<tbody>{refs_html}</tbody></table></div>
<script>
Plotly.newPlot('plot-novelty', [{{
    x: ['Known', 'Partially Known', 'Novel'],
    y: [{n_known}, {n_partial}, {n_novel}],
    type: 'bar',
    marker: {{ color: ['#27ae60', '#f39c12', '#e74c3c'] }},
    text: [{n_known}, {n_partial}, {n_novel}],
    textposition: 'outside'
}}], {{
    title: 'Novelty Classification of Gold-Tier TF-Gene-Trait Links',
    yaxis: {{ title: 'Number of Variants' }},
    margin: {{ t: 60, b: 50 }},
    plot_bgcolor: 'white'
}}, {{ responsive: true }});
</script></body></html>"""

    with open(out_path, "w") as fh:
        fh.write(html)
    print(f"Gold-tier report saved: {out_path}")


if __name__ == "__main__":
    main()
