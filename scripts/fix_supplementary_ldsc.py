#!/usr/bin/env python3
"""Fix missing FOODIE_Raw values in Supplementary Data 6 (S-LDSC enrichment table).

19 of 29 traits were missing all FOODIE_Raw columns due to a data-assembly bug.
The source LDSC file has data for all 29 traits.
"""

import pandas as pd
import sys

# Paths
SUPP_CSV = "results/Supplementary_Table_LDSC_enrichment.csv"
LDSC_RAW = "LDSC_20260202/ldsc_results/LDSC_blood_trait_results_rmMHC_20260204_results.csv"
OUT_PATHS = [
    "results/Supplementary_Table_LDSC_enrichment.csv",
    "manuscript/submission/Supplementary/Supplementary_Data_6.csv",
]

# Mapping: supplementary trait name -> LDSC trait code
TRAIT_MAP = {
    "MCHC": "mchc",
    "MCH": "mch",
    "RBCDW": "rdw_cv",
    "MCV": "mcv",
    "MRV": "mrv",
    "MSCV": "mscv",
    "IRF": "irf",
    "RP": "ret_p",
    "HLSRP": "hlr_p",
    "RBC": "rbc",
    "RC": "ret",
    "HLDRC": "hlr",
    "HC": "hgb",
    "HP": "hct",
    "Neutrophill": "neut",
    "EP": "eo_p",
    "BP": "baso_p",
    "Eosinophill": "eo",
    "MP": "mono_p",
    "NP": "neut_p",
    "WBC": "wbc",
    "Basophill": "baso",
    "Monocyte": "mono",
    "LP": "lymph_p",
    "Lymphocyte": "lymph",
    "Platelet_crit": "pct",
    "Platelet_count": "plt",
    "PDW": "pdw",
    "MPV": "mpv",
}

# Column mapping: supplementary column -> LDSC source column
COL_MAP = {
    "FOODIE_Raw_FP_Prop_SNPs": "Prop._SNPs",
    "FOODIE_Raw_FP_Enrichment": "Enrichment",
    "FOODIE_Raw_FP_Enrichment_SE": "Enrichment_std_error",
    "FOODIE_Raw_FP_Prop_h2": "Prop._h2",
    "FOODIE_Raw_FP_Prop_h2_SE": "Prop._h2_std_error",
    "FOODIE_Raw_FP_Enrichment_P": "Enrichment_p",
}


def main():
    # Read supplementary table
    supp = pd.read_csv(SUPP_CSV)
    print(f"Loaded supplementary table: {len(supp)} traits")

    # Read LDSC source, filter to FOODIE raw annotation
    ldsc = pd.read_csv(LDSC_RAW)
    ldsc_raw = ldsc[ldsc["Annotation"] == "K562.foodie_old.raw.all"].copy()
    print(f"LDSC source FOODIE_Raw rows: {len(ldsc_raw)}")

    # Build lookup: LDSC trait code -> row
    ldsc_lookup = ldsc_raw.set_index("Trait")

    # Count missing before fix
    missing_before = supp["FOODIE_Raw_FP_Enrichment"].isna().sum()
    print(f"Traits missing FOODIE_Raw before fix: {missing_before}")

    # Sanity check: verify existing values match source
    mismatches = []
    for _, row in supp.iterrows():
        trait = row["Trait"]
        ldsc_code = TRAIT_MAP.get(trait)
        if ldsc_code is None:
            print(f"WARNING: No mapping for trait '{trait}'")
            continue
        if ldsc_code not in ldsc_lookup.index:
            print(f"WARNING: Trait '{ldsc_code}' not in LDSC source")
            continue
        if pd.notna(row["FOODIE_Raw_FP_Enrichment"]):
            src_val = ldsc_lookup.loc[ldsc_code, "Enrichment"]
            if abs(row["FOODIE_Raw_FP_Enrichment"] - src_val) > 1e-6:
                mismatches.append((trait, row["FOODIE_Raw_FP_Enrichment"], src_val))

    if mismatches:
        print(f"ERROR: {len(mismatches)} value mismatches with source:")
        for trait, existing, source in mismatches:
            print(f"  {trait}: existing={existing}, source={source}")
        sys.exit(1)
    else:
        print("Sanity check passed: all existing values match source")

    # Fill missing values
    filled = 0
    for idx, row in supp.iterrows():
        if pd.notna(row["FOODIE_Raw_FP_Enrichment"]):
            continue
        trait = row["Trait"]
        ldsc_code = TRAIT_MAP[trait]
        src_row = ldsc_lookup.loc[ldsc_code]
        for supp_col, ldsc_col in COL_MAP.items():
            supp.at[idx, supp_col] = src_row[ldsc_col]
        filled += 1

    print(f"Filled FOODIE_Raw for {filled} traits")

    # Verify no missing values remain
    missing_after = supp["FOODIE_Raw_FP_Enrichment"].isna().sum()
    print(f"Traits missing FOODIE_Raw after fix: {missing_after}")
    assert missing_after == 0, "Still have missing values!"

    # Save
    for path in OUT_PATHS:
        supp.to_csv(path, index=False)
        print(f"Saved: {path}")

    print("\nDone. Spot-check values:")
    for trait in ["RBCDW", "HC", "LP", "Platelet_crit"]:
        row = supp[supp["Trait"] == trait].iloc[0]
        print(f"  {trait}: Enrichment={row['FOODIE_Raw_FP_Enrichment']:.4f}, "
              f"Prop_h2={row['FOODIE_Raw_FP_Prop_h2']:.6f}, "
              f"P={row['FOODIE_Raw_FP_Enrichment_P']:.6e}")


if __name__ == "__main__":
    main()
