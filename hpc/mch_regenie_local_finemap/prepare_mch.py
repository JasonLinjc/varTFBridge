#!/usr/bin/env python3
"""Select all MCH association/credible-set regions and harmonize native hg38 LD."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
import pandas as pd

from prepare import RAW_COLS, sha256, validate_raw, variant_keys

PILOT = Path('/__vartfbridge__/work/mch_regenie_strand_harmonized_20260912')
SOURCE = PILOT / 'source/MCH.site_all_site_all_var_result.2025-08-06.txt'
SOURCE_SHA = 'e3be2092646164384585251fb0261051c7ec97f97860f4b2870f553f4a6df78e'
LD_PATTERN = '/__vartfbridge__/shared/databases/GWAS/hg38/UKB_Random25K_Euro/UKB_Random25K_Euro_Unrelated_chr{chrom}_GEL'
FREQUENCIES = Path('/__vartfbridge__/work/blood29_susie_finemap_full_hg38_20260907/frequencies')
FIELDS = ['rsid', 'chromosome', 'position', 'allele1', 'allele2', 'maf', 'beta', 'se',
          'p', 'n', 'z', 'effect_allele_frequency', 'source_n', 'source_allele1',
          'source_allele0', 'source_beta', 'info', 'ld_a1_frequency', 'ld_minor_allele_count']
MANIFEST = ['task_id', 'trait', 'locus_id', 'chrom', 'start', 'end', 'lead_variant',
            'lead_position', 'lead_p', 'lead_log10p', 'n_variants_raw']


def merge_regions(seeds, flank=500000):
    result = []
    for chrom, pos in sorted(set(seeds)):
        start, end = max(1, pos-flank), pos+flank
        if result and result[-1][0] == chrom and start <= result[-1][2]:
            result[-1][2] = max(result[-1][2], end)
        else:
            result.append([chrom, start, end])
    return result


def in_regions(positions, regions):
    hit = np.zeros(len(positions), dtype=bool)
    for start, end in regions:
        hit |= (positions >= start) & (positions <= end)
    return hit


def select(root):
    if (root / 'regions.tsv').exists():
        raise FileExistsError('Region selection already exists')
    if sha256(SOURCE) != SOURCE_SHA:
        raise ValueError('Original MCH source checksum mismatch')
    qc = Counter()
    seeds = []
    for raw in pd.read_csv(SOURCE, sep='\t', usecols=RAW_COLS, dtype=str, chunksize=250000):
        valid = validate_raw(raw)
        sig = raw.loc[valid & pd.to_numeric(raw.p_regenie, errors='coerce').lt(5e-8)]
        seeds.extend(zip(sig.CHROM.astype(int), sig.GENPOS.astype(int)))
        qc['raw_rows'] += len(raw)
        qc['invalid_source_rows'] += int((~valid).sum())
        qc['significant_source_rows'] += len(sig)
    members = set()
    with (PILOT / 'results/MCH_hg38.lcs').open() as handle:
        next(handle)
        for line in handle:
            fields = line.split()
            if len(fields) >= 8:
                members.update(fields[7].split(','))
    for post in pd.read_csv(PILOT / 'results/MCH_hg38.snpRes', sep=r'\s+',
                            usecols=['Name', 'Chrom', 'Position'], chunksize=250000):
        chosen = post.loc[post.Name.isin(members) & post.Position.gt(0)]
        seeds.extend(zip(chosen.Chrom.astype(int), chosen.Position.astype(int)))
        qc['gctb_credible_set_members_with_coordinates'] += len(chosen)
    regions = pd.DataFrame(merge_regions(seeds), columns=['chrom', 'start', 'end'])
    regions['locus_id'] = ['MCH_chr%d_%d_%d' % tuple(r) for r in regions[['chrom','start','end']].to_numpy()]
    regions.to_csv(root / 'regions.tsv', sep='\t', index=False)
    # One second source pass, not 22 simultaneous full-file scans. Retain all
    # eligible source variants in selected regions, not only significant hits.
    bychr = {int(c): list(zip(d.start, d.end)) for c, d in regions.groupby('chrom')}
    seen = set()
    for raw in pd.read_csv(SOURCE, sep='\t', usecols=RAW_COLS, dtype=str, chunksize=250000):
        frame = raw.loc[validate_raw(raw)].copy()
        for chrom, sub in frame.groupby('CHROM'):
            c = int(chrom)
            keep = sub.loc[in_regions(sub.GENPOS.astype(int).to_numpy(), bychr.get(c, []))]
            if len(keep):
                keep.to_csv(root / f'raw/chr{c}.tsv', sep='\t', index=False,
                            mode='a' if c in seen else 'x', header=c not in seen)
                seen.add(c)
                qc['source_rows_in_selected_regions'] += len(keep)
    qc['regions'] = len(regions)
    report = dict(source=str(SOURCE), source_sha256=SOURCE_SHA, counts=dict(qc), flank=500000,
                  selection='Union of all valid source P<5e-8 variants and all coordinate-resolved GCTB credible-set members, each +/-500kb; overlapping windows merged without truncation',
                  comparison='Same REGENIE source; native hg38 UKB25K LD differs from GCTB UKB10K LD',
                  gctb_credible_set_sha256=sha256(PILOT / 'results/MCH_hg38.lcs'))
    (root / 'qc/selection.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2), flush=True)


def align_to_native(raw, ref):
    """Both allele pairs are hg38-forward; swap effects, never guess strand."""
    same = raw.ALLELE1.str.upper().to_numpy() == ref.a1.to_numpy()
    swapped = raw.ALLELE1.str.upper().to_numpy() == ref.a2.to_numpy()
    if not (same | swapped).all():
        raise ValueError('Native allele matching failed')
    beta = pd.to_numeric(raw.BETA).to_numpy()
    freq = pd.to_numeric(raw.A1FREQ).to_numpy()
    return np.where(same, beta, -beta), np.where(same, freq, 1-freq)


def chromosome(root, chrom):
    regions = pd.read_csv(root / 'regions.tsv', sep='\t')
    regions = regions.loc[regions.chrom.eq(chrom)]
    target = root / f'qc/chr{chrom}.json'
    if target.exists():
        raise FileExistsError(target)
    if regions.empty:
        target.write_text(json.dumps(dict(chrom=chrom, regions=0)))
        pd.DataFrame(columns=MANIFEST).to_csv(root / f'manifests/chr{chrom}.tsv', sep='\t', index=False)
        return
    prefix = Path(LD_PATTERN.format(chrom=chrom))
    intervals = list(zip(regions.start, regions.end))
    qc = Counter()
    pieces = []
    for bim in pd.read_csv(str(prefix)+'.bim', sep=r'\s+', names=['chrom','rsid','cm','pos','a1','a2'], chunksize=500000):
        pieces.append(bim.loc[in_regions(bim.pos.to_numpy(), intervals)].copy())
    ref = pd.concat(pieces, ignore_index=True)
    ref['key'] = variant_keys(ref.chrom, ref.pos, ref.a1, ref.a2)
    bad = ref.key.duplicated(keep=False) | ref.rsid.duplicated(keep=False)
    qc['ambiguous_ld_reference_rows'] = int(bad.sum())
    ref = ref.loc[~bad].copy()
    freq_parts = []
    for f in pd.read_csv(FREQUENCIES / f'chr{chrom}.frq', sep=r'\s+', chunksize=500000):
        freq_parts.append(f.loc[f.SNP.isin(ref.rsid)].copy())
    freqs = pd.concat(freq_parts, ignore_index=True)
    ref = ref.merge(freqs, left_on='rsid', right_on='SNP', how='left', validate='one_to_one')
    same, swap = (ref.a1 == ref.A1) & (ref.a2 == ref.A2), (ref.a1 == ref.A2) & (ref.a2 == ref.A1)
    ref['frequency'] = np.where(same, pd.to_numeric(ref.MAF, errors='coerce'), 1-pd.to_numeric(ref.MAF, errors='coerce'))
    good = (same | swap) & np.isfinite(ref.frequency) & ref.frequency.gt(0) & ref.frequency.lt(1)
    qc['missing_invalid_or_monomorphic_ld_frequency'] = int((~good).sum())
    ref = ref.loc[good].set_index('key')
    raw = pd.read_csv(root / f'raw/chr{chrom}.tsv', sep='\t', dtype=str)
    raw['key'] = variant_keys(raw.CHROM, raw.GENPOS, raw.ALLELE0, raw.ALLELE1)
    dup = raw.key.duplicated(keep=False)
    qc['duplicate_source_key_rows_excluded'] = int(dup.sum())
    qc['not_in_unique_native_ld'] = int((~raw.key.isin(ref.index)).sum())
    raw = raw.loc[~dup & raw.key.isin(ref.index)].reset_index(drop=True)
    matched = ref.loc[raw.key].reset_index(drop=True)
    beta, freq = align_to_native(raw, matched)
    compatible = np.abs(freq-matched.frequency.to_numpy()) <= .1
    qc['allele_frequency_difference_gt_0_1_excluded'] = int((~compatible).sum())
    data = pd.DataFrame(dict(rsid=matched.rsid, chromosome=chrom, position=matched.pos,
         allele1=matched.a1, allele2=matched.a2, maf=np.minimum(freq,1-freq), beta=beta,
         se=pd.to_numeric(raw.SE), p=pd.to_numeric(raw.p_regenie), n=pd.to_numeric(raw.N),
         z=beta/pd.to_numeric(raw.SE), effect_allele_frequency=freq, source_n=raw.N,
         source_allele1=raw.ALLELE1, source_allele0=raw.ALLELE0, source_beta=raw.BETA,
         info=raw.INFO, ld_a1_frequency=matched.frequency,
         ld_minor_allele_count=np.minimum(matched.frequency,1-matched.frequency)*matched.NCHROBS))
    data = data.loc[compatible, FIELDS].sort_values(['position','rsid']).reset_index(drop=True)
    qc['matched_variants'] = len(data)
    qc['ld_minor_allele_count_lt_20_retained_for_review'] = int((data.ld_minor_allele_count<20).sum())
    manifests = []
    for region in regions.itertuples(index=False):
        part = data.loc[data.position.between(region.start, region.end)]
        loc = root / 'loci' / region.locus_id
        loc.mkdir(exist_ok=False)
        part.to_csv(loc / 'summary.raw.tsv', sep='\t', index=False)
        (loc / 'variants.extract').write_text(''.join(s+'\n' for s in part.rsid))
        lead = part.loc[part.z.abs().idxmax()] if len(part) else None
        manifests.append([len(manifests), 'MCH', region.locus_id, chrom, region.start, region.end,
                          lead.rsid if lead is not None else 'NA', int(lead.position) if lead is not None else 0,
                          float(lead.p) if lead is not None else 1.,
                          -np.log10(max(float(lead.p),1e-300)) if lead is not None else 0., len(part)])
    pd.DataFrame(manifests, columns=MANIFEST).to_csv(root / f'manifests/chr{chrom}.tsv', sep='\t', index=False)
    report = dict(chrom=chrom, counts=dict(qc), ld_prefix=str(prefix),
                  ld_metadata={s: dict(bytes=Path(str(prefix)+s).stat().st_size,
                                      mtime_ns=Path(str(prefix)+s).stat().st_mtime_ns) for s in ['.bed','.bim','.fam']},
                  bim_sha256=sha256(str(prefix)+'.bim'), fam_sha256=sha256(str(prefix)+'.fam'),
                  frequency_sha256=sha256(FREQUENCIES / f'chr{chrom}.frq'),
                  n_min=float(data.n.min()) if len(data) else None,
                  n_max=float(data.n.max()) if len(data) else None,
                  policy='Exact native hg38 position/allele matching; only allele-order swaps negate beta. No strand guessing, no GWAS MAF/INFO cutoff or MHC removal. Native reference availability and frequency discrepancy QC reported explicitly.')
    target.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['select','chromosome'])
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--chrom', type=int)
    args = parser.parse_args()
    select(args.root) if args.stage == 'select' else chromosome(args.root, args.chrom)
