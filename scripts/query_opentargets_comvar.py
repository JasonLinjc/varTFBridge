#!/usr/bin/env python3
"""Query Open Targets GWAS credible sets for 250 common variants.

For each variant in the linkage table, queries the Open Targets GraphQL API
to retrieve GWAS credible set associations, study info, and L2G predictions.

Output:
  results/opentargets/K562_comvar_opentargets_gwas.csv
  results/opentargets/K562_comvar_opentargets_info.csv
"""

import argparse
import json
import os
import time

import pandas as pd
import pyfaidx
import requests
from requests.adapters import HTTPAdapter, Retry
from tqdm import tqdm

# ── GraphQL query ────────────────────────────────────────────────────────────

GWAS_QUERY = """
query GWASCredibleSetsQuery($variantId: String!, $size: Int!, $index: Int!) {
  variant(variantId: $variantId) {
    id
    referenceAllele
    alternateAllele
    gwasCredibleSets: credibleSets(studyTypes: [gwas], page: { size: $size, index: $index }) {
      count
      rows {
        studyLocusId
        pValueMantissa
        pValueExponent
        beta
        finemappingMethod
        confidence
        variant {
          id
          chromosome
          position
          referenceAllele
          alternateAllele
        }
        study {
          traitFromSource
          id
          diseases {
            name
            id
            therapeuticAreas {
              name
              id
            }
          }
        }
        locus(variantIds: [$variantId]) {
          rows {
            posteriorProbability
          }
        }
        locusSize: locus {
          count
        }
        l2GPredictions(page: { size: 1, index: 0 }) {
          rows {
            target {
              id
              approvedSymbol
            }
            score
          }
        }
      }
    }
  }
}
"""

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"


# ── API query function ───────────────────────────────────────────────────────

def make_session():
    """Create requests session with retry strategy."""
    session = requests.Session()
    retry = Retry(
        total=5,
        backoff_factor=1,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["POST"],
    )
    session.mount("https://", HTTPAdapter(max_retries=retry))
    return session


def query_opentargets(session, variant_id):
    """Query Open Targets for GWAS credible sets.

    Returns:
        (flag, DataFrame or None)
        flag:  1 = found in GWAS credible set
               0 = variant found but no GWAS credible sets
              -1 = variant not found
              -2 = request error
    """
    variables = {"variantId": variant_id, "size": 500, "index": 0}
    try:
        resp = session.post(
            OT_URL,
            json={"query": GWAS_QUERY, "variables": variables},
            timeout=15,
        )
        resp.raise_for_status()
        data = resp.json()

        variant = data.get("data", {}).get("variant")
        if variant is None:
            return -1, None

        rows = variant.get("gwasCredibleSets", {}).get("rows", [])
        if len(rows) == 0:
            return 0, None

        frames = []
        for row in rows:
            df = pd.json_normalize(row)
            frames.append(df)
        result = pd.concat(frames, ignore_index=True)
        return 1, result

    except requests.exceptions.RequestException as e:
        print(f"  Request failed for {variant_id}: {e}")
        return -2, None


# ── REF/ALT determination ────────────────────────────────────────────────────

def determine_ref_alt(ref_genome, chrom, start_0based, a1, a2):
    """Determine REF/ALT from reference genome.

    Args:
        ref_genome: pyfaidx.Fasta object
        chrom: chromosome (e.g., 'chr6')
        start_0based: 0-based start position
        a1, a2: GWFM alleles

    Returns:
        (ref, alt) tuple
    """
    # Fetch reference base(s) — use length of longer allele
    ref_len = max(len(a1), len(a2))
    ref_seq = str(ref_genome[chrom][start_0based:start_0based + ref_len]).upper()

    if ref_seq == a1.upper():
        return a1, a2
    elif ref_seq == a2.upper():
        return a2, a1
    else:
        # Fallback: try A1 as REF
        return a1, a2


# ── Main ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--project-root', default='.', help='Project root directory')
    parser.add_argument('--linkage-table', default=None,
                        help='Input linkage table (default: results/K562_comvar2grn.csv)')
    parser.add_argument('--ref-genome', default=None,
                        help='Reference genome FASTA (default: data/reference/hg38.fa)')
    parser.add_argument('--out-dir', default=None,
                        help='Output directory (default: results/opentargets)')
    parser.add_argument('--delay', type=float, default=0.5,
                        help='Delay between API requests in seconds (default: 0.5)')
    args = parser.parse_args()

    root = args.project_root
    linkage_path = args.linkage_table or os.path.join(root, 'results', 'K562_comvar2grn.csv')
    ref_path = args.ref_genome or os.path.join(root, 'data', 'reference', 'hg38.fa')
    out_dir = args.out_dir or os.path.join(root, 'results', 'opentargets')
    os.makedirs(out_dir, exist_ok=True)

    # ── Load variants ────────────────────────────────────────────────────────
    print('Loading linkage table...')
    linkage = pd.read_csv(linkage_path)
    var_cols = ['rsID', 'Chromosome', 'Start', 'End', 'A1', 'A2']
    unique_vars = linkage[var_cols].drop_duplicates().reset_index(drop=True)
    print(f'  {len(unique_vars)} unique variants')

    # ── Determine REF/ALT from reference genome ─────────────────────────────
    print('Determining REF/ALT from reference genome...')
    ref_genome = pyfaidx.Fasta(ref_path)

    variant_ids = []
    for _, row in unique_vars.iterrows():
        chrom = row['Chromosome']
        start = int(row['Start'])
        ref, alt = determine_ref_alt(ref_genome, chrom, start, row['A1'], row['A2'])
        chrom_num = chrom.replace('chr', '')
        pos_1based = start + 1
        ot_id = f"{chrom_num}_{pos_1based}_{ref}_{alt}"
        variant_ids.append(ot_id)

    unique_vars['ot_variant_id'] = variant_ids
    print(f'  Example: {unique_vars.iloc[0]["rsID"]} -> {unique_vars.iloc[0]["ot_variant_id"]}')

    # ── Query Open Targets ───────────────────────────────────────────────────
    print(f'\nQuerying Open Targets API ({len(unique_vars)} variants, ~{args.delay}s delay)...')
    session = make_session()

    gwas_results = []
    query_info = []

    for _, row in tqdm(unique_vars.iterrows(), total=len(unique_vars)):
        ot_id = row['ot_variant_id']
        rsid = row['rsID']

        flag, result_df = query_opentargets(session, ot_id)

        query_info.append({
            'rsID': rsid,
            'Chromosome': row['Chromosome'],
            'Start': int(row['Start']),
            'A1': row['A1'],
            'A2': row['A2'],
            'ot_variant_id': ot_id,
            'flag': flag,
        })

        if flag == 1 and result_df is not None:
            result_df['query_variant_id'] = ot_id
            result_df['rsID'] = rsid
            gwas_results.append(result_df)

        time.sleep(args.delay)

    # ── Save results ─────────────────────────────────────────────────────────
    print('\nSaving results...')

    # Query info
    info_df = pd.DataFrame(query_info)
    info_path = os.path.join(out_dir, 'K562_comvar_opentargets_info.csv')
    info_df.to_csv(info_path, index=False)
    print(f'  Query info: {info_path}')

    # GWAS results
    if gwas_results:
        gwas_df = pd.concat(gwas_results, ignore_index=True)
        gwas_path = os.path.join(out_dir, 'K562_comvar_opentargets_gwas.csv')
        gwas_df.to_csv(gwas_path, index=False)
        print(f'  GWAS results: {gwas_path} ({len(gwas_df):,} rows)')
    else:
        print('  No GWAS credible set results found.')

    # ── Summary ──────────────────────────────────────────────────────────────
    print('\n=== Summary ===')
    flag_counts = info_df['flag'].value_counts().sort_index()
    flag_labels = {1: 'GWAS credible set', 0: 'No GWAS CS', -1: 'Not found', -2: 'Request error'}
    for flag_val, count in flag_counts.items():
        label = flag_labels.get(flag_val, f'flag={flag_val}')
        print(f'  {label:25s}: {count:>4} / {len(unique_vars)}')

    if gwas_results:
        print(f'\nGWAS results: {len(gwas_df):,} rows for {gwas_df["rsID"].nunique()} variants')
        # Top studies
        if 'study.traitFromSource' in gwas_df.columns:
            top_traits = gwas_df['study.traitFromSource'].value_counts().head(10)
            print('\nTop 10 traits:')
            for trait, count in top_traits.items():
                print(f'  {trait:50s} {count:>4}')

    # Spot check rs112233623
    rs_info = info_df[info_df['rsID'] == 'rs112233623']
    if len(rs_info) > 0:
        r = rs_info.iloc[0]
        print(f'\nSpot check rs112233623:')
        print(f'  OT variant ID: {r["ot_variant_id"]}')
        print(f'  Flag: {r["flag"]} ({flag_labels.get(r["flag"], "?")})')


if __name__ == '__main__':
    main()
