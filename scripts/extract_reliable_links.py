#!/usr/bin/env python3
"""Extract credible variant-TF-gene resource from varTFBridge results.

Credible list: variants passing three hard filters are flagged as credible:
  1. AlphaGenome epigenomic |quantile| > 0.95 for ANY marker
     (10 histone marks + ATAC + DNase, DIFF_LOG2_SUM scorer)
  2. TF expressed in K562 (RNA-seq TPM >= 1)
  3. TFBS altered (Disrupt/Create/Increase/Decrease)

Outputs a combined common + rare table with a `credible` boolean column.
"""

import os

import pandas as pd

# ── Inputs ────────────────────────────────────────────────────────────────────
COMVAR_GRN = "results/K562_comvar2grn.csv"
RAREVAR_GRN = "results/K562_rarevar2grn.csv"
ALPHAG_TF_CHIP = "results/K562_comvar_pip70_alphag_tf_chip.csv"
ALPHAG_COMVAR_SCORES = "results/alphag_scores/K562_comvar_alphag_scores.tsv"
ALPHAG_RAREVAR_SCORES = "results/alphag_scores/K562_rarevar_alphag_scores.tsv"
OUT_DIR = "results"

# ── Thresholds ────────────────────────────────────────────────────────────────
TPM_THRESHOLD = 1.0
ABC_THRESHOLD = 0.015
ALPHAG_TF_CHIP_THRESHOLD = 0.9   # |quantile| > 0.9
ALPHAG_EPI_THRESHOLD = 0.95      # |quantile| > 0.95 for any epigenomic marker

# Epigenomic assay types in AlphaGenome
EPIGENOMIC_ASSAYS = {"Histone ChIP-seq", "ATAC-seq", "DNase-seq"}


def _tf_components(tf_name):
    """Split a TF name on '::' to get individual components (handles dimers)."""
    return tf_name.split("::") if "::" in tf_name else [tf_name]


def _any_component_in_panel(tf_name, panel):
    """Check if any component of a (possibly dimer) TF is in the panel."""
    return any(comp in panel for comp in _tf_components(tf_name))


def compute_max_epigenomic_quantile(alphag_scores_tsv):
    """Compute max |epigenomic quantile| per variant from raw AlphaGenome scores.

    Filters to K562 biosample, epigenomic assays (Histone ChIP-seq, ATAC-seq,
    DNase-seq), and DIFF_LOG2_SUM scorer. Returns {rsID: max_abs_quantile}.
    """
    if not os.path.exists(alphag_scores_tsv):
        print(f"  WARNING: {alphag_scores_tsv} not found, skipping epigenomic filter")
        return {}

    print(f"  Loading {alphag_scores_tsv}...")
    df = pd.read_csv(alphag_scores_tsv, sep="\t", low_memory=False)
    # Filter to K562, epigenomic assays, DIFF_LOG2_SUM
    mask = (
        (df["biosample_name"] == "K562")
        & df["Assay title"].isin(EPIGENOMIC_ASSAYS)
        & df["variant_scorer"].str.contains("DIFF_LOG2_SUM", na=False)
    )
    epi = df.loc[mask, ["rsID", "quantile_score"]].copy()
    print(f"    {len(epi)} epigenomic rows for {epi['rsID'].nunique()} variants")

    result = epi.groupby("rsID")["quantile_score"].apply(lambda x: x.abs().max())
    return result.to_dict()


def compute_tf_chip_quantiles(alphag_scores_tsv):
    """Compute TF ChIP-seq quantile per (variant, TF) from raw AlphaGenome scores.

    Returns dict: {rsID: {TF_name: quantile_score}}.
    """
    if not os.path.exists(alphag_scores_tsv):
        return {}

    print(f"  Loading TF ChIP scores from {alphag_scores_tsv}...")
    df = pd.read_csv(alphag_scores_tsv, sep="\t", low_memory=False)
    mask = (
        (df["biosample_name"] == "K562")
        & (df["Assay title"] == "TF ChIP-seq")
        & df["variant_scorer"].str.contains("DIFF_LOG2_SUM", na=False)
    )
    chip = df.loc[mask, ["rsID", "transcription_factor", "quantile_score"]].copy()
    print(f"    {len(chip)} TF ChIP rows for {chip['rsID'].nunique()} variants, "
          f"{chip['transcription_factor'].nunique()} TFs")

    result = {}
    for rsid, grp in chip.groupby("rsID"):
        result[rsid] = dict(zip(grp["transcription_factor"], grp["quantile_score"]))
    return result


def lookup_tf_chip_for_variant(tf_name, rsid, tf_chip_lookup):
    """Look up AlphaGenome TF ChIP quantile for a (possibly dimer) TF at a variant.

    For dimers like GATA1::TAL1, returns scores for each component separately.
    Returns a string like "GATA1(Q=-0.85);TAL1(Q=0.92)" or "" if no data.
    """
    scores = tf_chip_lookup.get(rsid, {})
    if not scores:
        return ""
    parts = []
    for comp in _tf_components(tf_name):
        if comp in scores:
            parts.append(f"{comp}(Q={scores[comp]:.4f})")
    return ";".join(parts)


def find_coregulator_tfs(rsid, functional_tf_names, tf_chip_lookup, threshold=0.9, top_n=5):  # noqa: ARG001
    """Deprecated — co-regulator annotation removed (AlphaGenome TF ChIP scores
    are too correlated across TFs at strongly affected loci to be discriminative).
    """
    return ""


def check_tf_chip_direction(tf_name, tf_change, rsid, tf_chip_lookup):
    """Check if AlphaGenome TF ChIP direction is concordant with motif change.

    Create/Increase expect positive Q; Disrupt/Decrease expect negative Q.
    For dimers, concordant if ANY component matches the expected direction.

    Returns 'concordant', 'discordant', or 'no_data'.
    """
    scores = tf_chip_lookup.get(rsid, {})
    if not scores:
        return "no_data"
    component_scores = []
    for comp in _tf_components(tf_name):
        if comp in scores:
            component_scores.append(scores[comp])
    if not component_scores:
        return "no_data"

    expect_positive = tf_change in ("Create", "Increase")
    if expect_positive:
        return "concordant" if any(q > 0 for q in component_scores) else "discordant"
    else:
        return "concordant" if any(q < 0 for q in component_scores) else "discordant"


def classify_common_variants(grn, alphag_chip, epi_quantiles, tf_chip_lookup):
    """Classify common variants and flag credible ones.

    Parameters
    ----------
    grn : DataFrame
        Common variant linkage table (one row per rsID-trait-TF combination).
    alphag_chip : DataFrame
        AlphaGenome TF ChIP scores for PIP > 0.7 variants.
    epi_quantiles : dict
        {rsID: max_abs_epigenomic_quantile} from raw AlphaGenome scores.
    tf_chip_lookup : dict
        {rsID: {TF: quantile}} from raw AlphaGenome TF ChIP scores.

    Returns
    -------
    DataFrame
        Per-variant table with evidence columns and `credible` flag.
    """
    # AlphaGenome TF panel
    alphag_tfs = set(alphag_chip["TF_alphag"].dropna().unique())

    # Build per-variant TF ChIP concordance lookup
    chip_concordant_rsids = set()
    for rsid, vdf in alphag_chip.groupby("rsID"):
        for _, cr in vdf.iterrows():
            if (
                pd.notna(cr["alphag_TF_chip_quantile"])
                and abs(cr["alphag_TF_chip_quantile"]) > ALPHAG_TF_CHIP_THRESHOLD
                and pd.notna(cr["TF_motif"])
                and cr["TF_motif"] == cr["TF_alphag"]
            ):
                chip_concordant_rsids.add(rsid)
                break

    records = []
    for rsid, vdf in grn.groupby("rsID"):
        max_pip = vdf["PIP"].max()
        max_abc = vdf["ABC.Score"].max()
        target_gene = vdf["TargetGene"].iloc[0]
        n_traits = vdf["trait"].nunique()
        traits = ";".join(sorted(vdf["trait"].unique()))
        freq = vdf["freq"].iloc[0]
        chrom = vdf["Chromosome"].iloc[0]
        pos = vdf["Start"].iloc[0]
        a1 = vdf["A1"].iloc[0]
        a2 = vdf["A2"].iloc[0]
        distance = vdf["distance"].iloc[0]
        enhancer_class = vdf["enhancer_class"].iloc[0]

        # ── TF evidence ──────────────────────────────────────────────────
        has_dc_expressed = False
        has_func_expressed = False
        dc_tf_in_alphag = False
        functional_tfs = []
        best_tf = None
        best_tf_change = None
        best_tf_tpm = 0

        for _, row in vdf.iterrows():
            tpm = row["TF_K562_rna_tpm"] if pd.notna(row["TF_K562_rna_tpm"]) else 0
            tc = row["TF_change"]
            tf = row["TF"]

            if tc in ("Disrupt", "Create", "Increase", "Decrease"):
                functional_tfs.append(f"{tf}({tc})")
                if tpm >= TPM_THRESHOLD:
                    has_func_expressed = True
                    if tc in ("Disrupt", "Create"):
                        has_dc_expressed = True
                        if _any_component_in_panel(tf, alphag_tfs):
                            dc_tf_in_alphag = True
                        if best_tf is None or tpm > best_tf_tpm:
                            best_tf = tf
                            best_tf_change = tc
                            best_tf_tpm = tpm

        if best_tf is None:
            for _, row in vdf.iterrows():
                tpm = row["TF_K562_rna_tpm"] if pd.notna(row["TF_K562_rna_tpm"]) else 0
                tc = row["TF_change"]
                if tc in ("Disrupt", "Create", "Increase", "Decrease") and tpm >= TPM_THRESHOLD:
                    best_tf = row["TF"]
                    best_tf_change = tc
                    best_tf_tpm = tpm
                    break

        # ── AlphaGenome ──────────────────────────────────────────────────
        h3k27ac_q = vdf["alphag_H3K27ac_quantile"].abs().max()
        atac_q = vdf["alphag_ATAC_quantile"].abs().max()
        tf_chip_concordant = rsid in chip_concordant_rsids
        max_epi_q = epi_quantiles.get(rsid, 0.0)

        # TF ChIP score for best TF (split dimers)
        best_tf_chip = lookup_tf_chip_for_variant(best_tf, rsid, tf_chip_lookup) if best_tf else ""
        tf_chip_direction = check_tf_chip_direction(best_tf, best_tf_change, rsid, tf_chip_lookup) if best_tf else "no_data"

        # Co-regulators: TFs with high AlphaGenome ChIP |Q| but motif not altered
        all_tf_names = list({row["TF"] for _, row in vdf.iterrows()})
        coregulators = find_coregulator_tfs(rsid, all_tf_names, tf_chip_lookup)

        # ── Credible filter ──────────────────────────────────────────────
        tfbs_altered = best_tf_change in ("Disrupt", "Create", "Increase", "Decrease")
        tf_expressed = has_dc_expressed or has_func_expressed
        epi_concordant = max_epi_q > ALPHAG_EPI_THRESHOLD
        credible = tfbs_altered and tf_expressed and epi_concordant

        records.append({
            "rsID": rsid,
            "variant_type": "common",
            "Chromosome": chrom,
            "Position": int(pos),
            "A1": a1,
            "A2": a2,
            "freq": round(freq, 6),
            "TargetGene": target_gene,
            "distance": int(distance) if pd.notna(distance) else None,
            "enhancer_class": enhancer_class,
            "max_PIP": round(max_pip, 4),
            "n_traits": n_traits,
            "GWFM_traits": traits,
            "best_TF": best_tf,
            "best_TF_change": best_tf_change,
            "n_functional_TFs": len(set(functional_tfs)),
            "functional_TFs": ";".join(sorted(set(functional_tfs))),
            "has_dc_expressed": has_dc_expressed,
            "has_func_expressed": has_func_expressed,
            "ABC_max": round(max_abc, 4) if pd.notna(max_abc) else None,
            "alphag_H3K27ac_quantile": round(h3k27ac_q, 4),
            "alphag_ATAC_quantile": round(atac_q, 4),
            "alphag_tf_chip_concordant": tf_chip_concordant,
            "dc_tf_in_alphag_panel": dc_tf_in_alphag,
            "alphag_best_tf_chip": best_tf_chip,
            "tf_chip_direction": tf_chip_direction,
            "alphag_coregulators": coregulators,
            "max_epigenomic_quantile": round(max_epi_q, 4),
            "credible": credible,
        })

    return pd.DataFrame(records)


def classify_rare_variants(rgrn, alphag_tfs, epi_quantiles, tf_chip_lookup):
    """Classify rare variants and flag credible ones.

    Parameters
    ----------
    rgrn : DataFrame
        Rare variant linkage table.
    alphag_tfs : set
        Set of TF names in AlphaGenome's panel.
    epi_quantiles : dict
        {rsID: max_abs_epigenomic_quantile} from raw AlphaGenome scores.
    tf_chip_lookup : dict
        {rsID: {TF: quantile}} from raw AlphaGenome TF ChIP scores.

    Returns
    -------
    DataFrame
        Per-variant table with evidence columns and `credible` flag.
    """
    records = []
    for rsid, vdf in rgrn.groupby("rsID"):
        max_abc = vdf["ABC.Score"].max()
        target_gene = vdf["TargetGene"].iloc[0]
        n_traits = vdf["trait"].nunique()
        traits = ";".join(sorted(vdf["trait"].unique()))
        chrom = vdf["Chromosome"].iloc[0]
        pos = vdf["Position"].iloc[0]
        ref = vdf["REF"].iloc[0]
        alt = vdf["ALT"].iloc[0]
        distance = vdf["distance"].iloc[0]
        enhancer_class = vdf["enhancer_class"].iloc[0]

        # ── TF evidence ──────────────────────────────────────────────────
        has_dc_expressed = False
        has_func_expressed = False
        dc_tf_in_alphag = False
        functional_tfs = []
        best_tf = None
        best_tf_change = None
        best_tf_tpm = 0

        for _, row in vdf.iterrows():
            tpm = row["TF_K562_rna_tpm"] if pd.notna(row["TF_K562_rna_tpm"]) else 0
            tc = row["TF_change"]
            tf = row["TF"]

            if tc in ("Disrupt", "Create", "Increase", "Decrease"):
                functional_tfs.append(f"{tf}({tc})")
                if tpm >= TPM_THRESHOLD:
                    has_func_expressed = True
                    if tc in ("Disrupt", "Create"):
                        has_dc_expressed = True
                        if _any_component_in_panel(tf, alphag_tfs):
                            dc_tf_in_alphag = True
                        if best_tf is None or tpm > best_tf_tpm:
                            best_tf = tf
                            best_tf_change = tc
                            best_tf_tpm = tpm

        if best_tf is None:
            for _, row in vdf.iterrows():
                tpm = row["TF_K562_rna_tpm"] if pd.notna(row["TF_K562_rna_tpm"]) else 0
                tc = row["TF_change"]
                if tc in ("Disrupt", "Create", "Increase", "Decrease") and tpm >= TPM_THRESHOLD:
                    best_tf = row["TF"]
                    best_tf_change = tc
                    best_tf_tpm = tpm
                    break

        # ── AlphaGenome ──────────────────────────────────────────────────
        h3k27ac_q = vdf["alphag_H3K27ac_quantile"].abs().max()
        atac_q = vdf["alphag_ATAC_quantile"].abs().max()
        max_epi_q = epi_quantiles.get(rsid, 0.0)

        # TF ChIP score for best TF (split dimers)
        best_tf_chip = lookup_tf_chip_for_variant(best_tf, rsid, tf_chip_lookup) if best_tf else ""
        tf_chip_direction = check_tf_chip_direction(best_tf, best_tf_change, rsid, tf_chip_lookup) if best_tf else "no_data"

        # Co-regulators: TFs with high AlphaGenome ChIP |Q| but motif not altered
        all_tf_names = list({row["TF"] for _, row in vdf.iterrows()})
        coregulators = find_coregulator_tfs(rsid, all_tf_names, tf_chip_lookup)

        # ── Credible filter ──────────────────────────────────────────────
        tfbs_altered = best_tf_change in ("Disrupt", "Create", "Increase", "Decrease")
        tf_expressed = has_dc_expressed or has_func_expressed
        epi_concordant = max_epi_q > ALPHAG_EPI_THRESHOLD
        credible = tfbs_altered and tf_expressed and epi_concordant

        records.append({
            "rsID": rsid,
            "variant_type": "rare",
            "Chromosome": chrom,
            "Position": int(pos),
            "A1": ref,
            "A2": alt,
            "freq": None,
            "TargetGene": target_gene,
            "distance": int(distance) if pd.notna(distance) else None,
            "enhancer_class": enhancer_class,
            "max_PIP": None,
            "n_traits": n_traits,
            "GWFM_traits": traits,
            "best_TF": best_tf,
            "best_TF_change": best_tf_change,
            "n_functional_TFs": len(set(functional_tfs)),
            "functional_TFs": ";".join(sorted(set(functional_tfs))),
            "has_dc_expressed": has_dc_expressed,
            "has_func_expressed": has_func_expressed,
            "ABC_max": round(max_abc, 4) if pd.notna(max_abc) else None,
            "alphag_H3K27ac_quantile": round(h3k27ac_q, 4),
            "alphag_ATAC_quantile": round(atac_q, 4),
            "alphag_tf_chip_concordant": False,
            "dc_tf_in_alphag_panel": dc_tf_in_alphag,
            "alphag_best_tf_chip": best_tf_chip,
            "tf_chip_direction": tf_chip_direction,
            "alphag_coregulators": coregulators,
            "max_epigenomic_quantile": round(max_epi_q, 4),
            "credible": credible,
        })

    return pd.DataFrame(records)


def main():
    print("Loading data...")
    comvar_grn = pd.read_csv(COMVAR_GRN)
    rarevar_grn = pd.read_csv(RAREVAR_GRN)
    alphag_chip = pd.read_csv(ALPHAG_TF_CHIP)

    # AlphaGenome TF panel
    alphag_tfs = set(alphag_chip["TF_alphag"].dropna().unique())
    print(f"AlphaGenome TF panel: {len(alphag_tfs)} TFs")

    # ── Compute max epigenomic quantile from raw AlphaGenome scores ───────
    print("\nComputing max epigenomic quantiles...")
    epi_q_com = compute_max_epigenomic_quantile(ALPHAG_COMVAR_SCORES)
    epi_q_rare = compute_max_epigenomic_quantile(ALPHAG_RAREVAR_SCORES)

    # ── Compute per-variant TF ChIP quantiles ─────────────────────────────
    print("\nComputing TF ChIP quantiles...")
    tf_chip_com = compute_tf_chip_quantiles(ALPHAG_COMVAR_SCORES)
    tf_chip_rare = compute_tf_chip_quantiles(ALPHAG_RAREVAR_SCORES)

    # ── Filter to manuscript-final sets ──────────────────────────────────────
    # Common: ABC > 0.015 per variant (209 variants)
    comvar_abc = comvar_grn.groupby("rsID")["ABC.Score"].max()
    comvar_pass = set(comvar_abc[comvar_abc > ABC_THRESHOLD].index)
    comvar_grn = comvar_grn[comvar_grn["rsID"].isin(comvar_pass)].copy()

    # Rare: ABC > 0.015 per variant (18 variants)
    rarevar_abc = rarevar_grn.groupby("rsID")["ABC.Score"].max()
    rarevar_pass = set(rarevar_abc[rarevar_abc > ABC_THRESHOLD].index)
    rarevar_grn = rarevar_grn[rarevar_grn["rsID"].isin(rarevar_pass)].copy()

    print(f"\nCommon variants (ABC > {ABC_THRESHOLD}): {comvar_grn['rsID'].nunique()}")
    print(f"Rare variants (ABC > {ABC_THRESHOLD}): {rarevar_grn['rsID'].nunique()}")

    # ── Classify common variants ─────────────────────────────────────────────
    print("\nClassifying common variants...")
    comvar_result = classify_common_variants(comvar_grn, alphag_chip, epi_q_com, tf_chip_com)

    # ── Classify rare variants ───────────────────────────────────────────────
    print("Classifying rare variants...")
    rarevar_result = classify_rare_variants(rarevar_grn, alphag_tfs, epi_q_rare, tf_chip_rare)

    # ── Combine ──────────────────────────────────────────────────────────────
    combined = pd.concat([comvar_result, rarevar_result], ignore_index=True)
    combined = combined.sort_values(
        ["variant_type", "credible", "max_epigenomic_quantile", "max_PIP"],
        ascending=[True, False, False, False],
        na_position="last",
    )

    # ── Save ─────────────────────────────────────────────────────────────────
    os.makedirs(OUT_DIR, exist_ok=True)
    out_path = os.path.join(OUT_DIR, "K562_varTFBridge_credible_resource.csv")
    combined.to_csv(out_path, index=False)
    print(f"\nSaved: {out_path} ({len(combined)} variants)")

    # ── Summary ──────────────────────────────────────────────────────────────
    n_credible = combined["credible"].sum()
    n_com_cred = combined[(combined["variant_type"] == "common") & combined["credible"]].shape[0]
    n_rare_cred = combined[(combined["variant_type"] == "rare") & combined["credible"]].shape[0]
    n_genes = combined[combined["credible"]]["TargetGene"].nunique()
    n_tfs = combined[combined["credible"]]["best_TF"].nunique()

    print("\n" + "=" * 60)
    print("CREDIBLE RESOURCE SUMMARY")
    print("=" * 60)
    print(f"  Total variants: {len(combined)}")
    print(f"  Credible:       {n_credible} ({n_com_cred} common + {n_rare_cred} rare)")
    print(f"  Target genes:   {n_genes}")
    print(f"  Unique TFs:     {n_tfs}")
    print(f"\n  Filters applied:")
    print(f"    1. AlphaGenome |epigenomic quantile| > {ALPHAG_EPI_THRESHOLD}")
    print(f"       (12 markers: 10 histone + ATAC + DNase)")
    print(f"    2. TF expressed in K562 (TPM >= {TPM_THRESHOLD})")
    print(f"    3. TFBS altered (Disrupt/Create/Increase/Decrease)")

    # ── Credible variant details ─────────────────────────────────────────────
    cred = combined[combined["credible"]]
    if len(cred) > 0:
        print(f"\n{'=' * 60}")
        print(f"CREDIBLE VARIANTS — {len(cred)}")
        print(f"{'=' * 60}")
        for _, r in cred.head(30).iterrows():
            vtype_tag = "COM" if r["variant_type"] == "common" else "RAR"
            pip_str = f"PIP={r['max_PIP']:.2f}" if pd.notna(r["max_PIP"]) else "rare"
            print(
                f"  [{vtype_tag}] {str(r['rsID'])[:30]:30s} -> "
                f"{str(r['TargetGene']):10s} | {pip_str:10s} | "
                f"TF={str(r['best_TF'])}({r['best_TF_change']}) | "
                f"epiQ={r['max_epigenomic_quantile']:.3f}"
            )
        if len(cred) > 30:
            print(f"  ... and {len(cred) - 30} more")

    print("\nDone.")


if __name__ == "__main__":
    main()
