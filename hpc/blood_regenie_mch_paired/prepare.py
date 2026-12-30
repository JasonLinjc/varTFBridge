#!/usr/bin/env python3
"""Reconstruct one REGENIE input and audit coordinate-only paired references.

No MAF/INFO threshold, strand-ambiguous exclusion, indel exclusion, or MHC
exclusion is applied. Unresolvable reference mappings and invalid numerical
records are counted explicitly. This is not a claimed replay of old .ma files.
"""

import argparse
from collections import Counter
import hashlib
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd

from harmonization import load_chain, orient_reference, recode_effect_alleles, reverse_complement

HG19 = Path('/__vartfbridge__/shared/databases/GCTB/hg19/eigen')
HG38 = Path('/__vartfbridge__/work/GCTB/hg38_13M_eigen_coordinate_view_20260902')
ANNOT = Path('/__vartfbridge__/shared/databases/GCTB/hg19/annot_bolt_clean.txt')
GENES = Path('/__vartfbridge__/shared/databases/GCTB/gene_map_hg38_hg19.txt')
REF_COLS = ['Chrom', 'ID', 'Index', 'GenPos', 'PhysPos', 'A1', 'A2', 'A1Freq', 'N', 'Block']
RAW_COLS = ['CHROM', 'GENPOS', 'ID', 'ALLELE0', 'ALLELE1', 'A1FREQ', 'INFO', 'N', 'TEST', 'BETA', 'SE', 'p_regenie', 'LOG10P']


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def variant_keys(chrom, pos, a, b):
    """Exact position and unordered literal alleles; no strand guessing."""
    aa, bb = a.str.upper(), b.str.upper()
    low = aa.where(aa <= bb, bb)
    high = bb.where(aa <= bb, aa)
    return chrom.astype(str) + ':' + pos.astype(str) + ':' + low + ':' + high


def validate_raw(frame):
    n = {k: pd.to_numeric(frame[k], errors='coerce')
         for k in ['CHROM', 'GENPOS', 'A1FREQ', 'N', 'BETA', 'SE', 'p_regenie']}
    valid = pd.Series(True, index=frame.index)
    for values in n.values():
        valid &= np.isfinite(values)
    valid &= n['CHROM'].between(1, 22) & (n['CHROM'] % 1 == 0)
    valid &= (n['GENPOS'] > 0) & (n['GENPOS'] % 1 == 0)
    valid &= (n['A1FREQ'] > 0) & (n['A1FREQ'] < 1) & (n['N'] > 0)
    valid &= (n['SE'] > 0) & n['p_regenie'].between(0, 1)
    valid &= frame.TEST.eq('ADD')
    valid &= frame.ALLELE0.str.fullmatch('[ACGT]+', case=False)
    valid &= frame.ALLELE1.str.fullmatch('[ACGT]+', case=False)
    valid &= frame.ALLELE0.str.upper().ne(frame.ALLELE1.str.upper())
    return valid.fillna(False)


def audit_references(root, chain_path):
    chain = load_chain(chain_path)
    orientation_counts = Counter()
    ledger = gzip.open(root / 'qc/reference_orientation.tsv.gz', 'wt')
    pieces = []
    unchanged = [x for x in REF_COLS if x != 'PhysPos']
    count = 0
    changed = 0
    unmapped = 0
    with pd.read_csv(HG19 / 'snp.info', sep=r'\s+', dtype=str, chunksize=500_000) as old_reader, \
         pd.read_csv(HG38 / 'snp.info', sep=r'\s+', dtype=str, chunksize=500_000) as new_reader:
        for old in old_reader:
            new = next(new_reader)
            if len(old) != len(new) or not old[unchanged].equals(new[unchanged]):
                raise ValueError('Reference difference beyond physical-position metadata')
            count += len(old)
            changed += int(old.PhysPos.ne(new.PhysPos).sum())
            unmapped += int(new.PhysPos.eq('0').sum())
            oriented = orient_reference(old, new, chain)
            orientation_counts.update(oriented.mapping_status)
            orientation_counts['resolved_reverse_snvs'] += int(((oriented.strand == -1) & oriented.mapping_status.eq('resolved')).sum())
            record = new[['Chrom', 'PhysPos', 'A1', 'A2', 'ID', 'Block']].copy()
            record['hg19_position'] = old.PhysPos
            record = pd.concat([record, oriented], axis=1)
            record.to_csv(ledger, sep='\t', index=False, header=count == len(old))
            pieces.append(record.loc[record.mapping_status.eq('resolved')].copy())
        if next(new_reader, None) is not None:
            raise ValueError('Reference lengths differ')
    if count != 13_065_104:
        raise ValueError(f'Unexpected reference SNP count: {count}')
    ledger.close()
    files = sorted(HG19.glob('block*.eigen.bin'))
    if len(files) != 964:
        raise ValueError('Expected 964 eigen blocks')
    for path in files:
        if path.resolve() != (HG38 / path.name).resolve():
            raise ValueError(f'LD binary not shared: {path.name}')
    if (HG19 / 'ldm.info').resolve() != (HG38 / 'ldm.info').resolve():
        raise ValueError('Block metadata is not shared')
    pwld = HG38 / 'rsq0.5.pwld'
    for p in [ANNOT, GENES, pwld]:
        if not p.is_file() or p.stat().st_size == 0:
            raise FileNotFoundError(p)
    for build, origin in [('hg19', HG19), ('hg38', HG38)]:
        view = root / 'references' / build
        view.mkdir(parents=True, exist_ok=False)
        for path in files:
            (view / path.name).symlink_to(path.resolve())
        (view / 'snp.info').symlink_to((origin / 'snp.info').resolve())
        (view / 'ldm.info').symlink_to((HG19 / 'ldm.info').resolve())
        (view / 'rsq0.5.pwld').symlink_to(pwld.resolve())
    audit = dict(reference_rows=count, eigen_blocks=len(files), changed_positions=changed,
                 hg38_unmapped_positions=unmapped, identical_nonposition_metadata=True,
                 identical_ld_binaries=True, pairwise_ld=str(pwld.resolve()),
                 chain_sha256=sha256(chain_path), orientation_counts=dict(orientation_counts),
                 annotation=str(ANNOT), annotation_sha256=sha256(ANNOT),
                 gene_map=str(GENES), gene_map_sha256=sha256(GENES))
    (root / 'qc' / 'reference_audit.json').write_text(json.dumps(audit, indent=2) + '\n')
    print('Reference audit passed', flush=True)
    ref = pd.concat(pieces, ignore_index=True)
    ref = ref.loc[ref.PhysPos.ne('0')].copy()
    ref['key'] = variant_keys(ref.Chrom, ref.PhysPos, ref.hg38_A1, ref.hg38_A2)
    duplicate = ref.key.duplicated(keep=False)
    audit['reference_rows_with_ambiguous_mapping_key'] = int(duplicate.sum())
    (root / 'qc' / 'reference_audit.json').write_text(json.dumps(audit, indent=2) + '\n')
    ref = ref.loc[~duplicate].set_index('key')
    return ref[['ID', 'Block', 'strand']]


def check_strand_controls(controls, raw_controls):
    """Check against this trait's source, never another phenotype's beta."""
    for snp in ['rs568860845', 'rs564119173']:
        row, raw = controls.get(snp), raw_controls.get(snp)
        if row is None or raw is None:
            raise ValueError(f'Missing source strand control; review trait: {snp}')
        expected = [reverse_complement(raw['ALLELE1'].upper()), reverse_complement(raw['ALLELE0'].upper())]
        if row[1:3] != expected or row[3] != raw['A1FREQ'] or row[4] != raw['BETA']:
            raise ValueError(f'Strand control differs from source: {snp}')


def prepare(root, expected_source_sha256, chain_path, trait='MCH', source=None):
    for name in ['qc', 'input_ma', 'status', 'imputed', 'results', 'log']:
        (root / name).mkdir(parents=True, exist_ok=True)
    if not trait.isalnum():
        raise ValueError('Trait must be an alphanumeric identifier')
    final = root / 'input_ma' / f'{trait}.gwas.ma'
    if final.exists() or (root / 'qc' / 'preparation.json').exists():
        raise FileExistsError('Preparation exists; inspect instead of overwriting')
    source = Path(source) if source else root / 'source' / f'{trait}.site_all_site_all_var_result.2025-08-06.txt'
    source_sha = sha256(source)
    if source_sha != expected_source_sha256:
        raise ValueError('Uploaded source SHA256 differs from the local source')
    if sha256(chain_path) != '5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d':
        raise ValueError('Unreviewed chain file checksum')
    reference = audit_references(root, chain_path)
    reference_ids, reference_blocks = reference.ID, reference.Block
    counts = Counter()
    seen, duplicates = set(), set()
    reverse_records = []
    raw_controls = {}
    temporary = final.with_suffix('.ma.partial')
    with temporary.open('w') as out, \
         pd.read_csv(source, sep='\t', dtype=str, usecols=RAW_COLS, chunksize=250_000) as reader:
        out.write('SNP\tA1\tA2\tfreq\tb\tse\tp\tN\n')
        for raw in reader:
            counts['raw_rows'] += len(raw)
            valid = validate_raw(raw)
            counts['invalid_numeric_nonautosomal_or_nonadditive_rows'] += int((~valid).sum())
            frame = raw.loc[valid].copy()
            keys = variant_keys(frame.CHROM, frame.GENPOS, frame.ALLELE0, frame.ALLELE1)
            ids = keys.map(reference_ids)
            matched = ids.notna()
            counts['unmatched_or_ambiguous_reference_rows'] += int((~matched).sum())
            frame = frame.loc[matched].copy()
            frame['SNP'] = ids.loc[matched]
            strands = keys.loc[matched].map(reference.strand)
            reverse = strands.eq(-1)
            counts['reverse_strand_matched_before_duplicate_removal'] += int(reverse.sum())
            record = frame.loc[reverse, ['SNP','CHROM','GENPOS','ALLELE0','ALLELE1','A1FREQ','BETA']].copy()
            for item in record.loc[record.SNP.isin(['rs568860845', 'rs564119173'])].to_dict('records'):
                raw_controls[item['SNP']] = item
            frame = recode_effect_alleles(frame, strands)
            record['LD_EFFECT_ALLELE'] = frame.loc[reverse, 'ALLELE1']
            reverse_records.append(record)
            for snp in frame.SNP:
                if snp in seen:
                    duplicates.add(snp)
                seen.add(snp)
            freq = pd.to_numeric(frame.A1FREQ)
            counts['matched_before_duplicate_removal'] += len(frame)
            counts['matched_maf_le_0_01_before_duplicate_removal'] += int(((freq <= .01) | (freq >= .99)).sum())
            counts['matched_info_le_0_9_before_duplicate_removal'] += int((pd.to_numeric(frame.INFO, errors='coerce') <= .9).sum())
            a, b = frame.ALLELE0.str.upper(), frame.ALLELE1.str.upper()
            frame['ALLELE0'], frame['ALLELE1'] = a, b
            counts['matched_palindromic_before_duplicate_removal'] += int(((a.eq('A') & b.eq('T')) | (a.eq('T') & b.eq('A')) | (a.eq('C') & b.eq('G')) | (a.eq('G') & b.eq('C'))).sum())
            counts['matched_indels_before_duplicate_removal'] += int(((a.str.len() > 1) | (b.str.len() > 1)).sum())
            counts['matched_block360_before_duplicate_removal'] += int(keys.loc[matched].map(reference_blocks).eq('360').sum())
            counts['matched_p_zero_before_duplicate_removal'] += int(pd.to_numeric(frame.p_regenie).eq(0).sum())
            frame[['SNP', 'ALLELE1', 'ALLELE0', 'A1FREQ', 'BETA', 'SE', 'p_regenie', 'N']].to_csv(out, sep='\t', header=False, index=False)
            if counts['raw_rows'] % 2_000_000 == 0:
                print(dict(counts), flush=True)
    # Resolve duplicate rsIDs conservatively: exclude every record for that ID.
    # This is an explicit reconstruction safeguard, not a recovered old policy.
    counts['duplicated_mapped_ids'] = len(duplicates)
    n_values = Counter()
    controls = {}
    with temporary.open() as inp, final.open('x') as out:
        out.write(inp.readline())
        for line in inp:
            fields = line.rstrip('\n').split('\t')
            if fields[0] in duplicates:
                counts['duplicate_records_excluded'] += 1
                continue
            out.write(line)
            counts['retained_rows'] += 1
            n_values[fields[-1]] += 1
            if fields[0] in ['rs568860845', 'rs564119173']:
                controls[fields[0]] = fields
    (root / 'qc' / 'duplicate_ids.txt').write_text(''.join(x + '\n' for x in sorted(duplicates)))
    if counts['retained_rows'] < 1_000_000:
        raise ValueError('Unexpectedly few matched SNPs; do not run GCTB')
    check_strand_controls(controls, raw_controls)
    reverse_table = pd.concat(reverse_records, ignore_index=True)
    reverse_table = reverse_table.loc[~reverse_table.SNP.isin(duplicates)]
    reverse_table.to_csv(root / 'qc/reverse_strand_prepared.tsv.gz', sep='\t', index=False)
    counts['reverse_strand_retained'] = len(reverse_table)
    audit = dict(trait=trait, source=str(source), source_sha256=source_sha, input_ma=str(final),
                 input_ma_sha256=sha256(final), counts=dict(counts),
                 harmonization='chain_strand_to_fixed_LD_allele_coding_v1', strand_controls=controls,
                 raw_strand_controls=raw_controls,
                 chain_sha256=sha256(chain_path),
                 per_snp_n_min=min(float(x) for x in n_values),
                 per_snp_n_max=max(float(x) for x in n_values),
                 n_distinct=len(n_values), most_common_n=n_values.most_common(10),
                 comparison_scope='Strand-aware REGENIE GWFM with the MCH-pilot numerical LD and SNP-keyed annotations; phenotype-specific beta, frequency, SE and N are preserved.',
                 policy='No MAF/INFO threshold, blanket palindromic exclusion or MHC removal. Chain-verified hg38-forward allele pairs matched; effect-allele labels complemented into fixed LD coding on reverse strand, preserving their beta/frequency/SE/p/N. Reverse indels and gap-crossing indels unresolved pending normalization; forward contiguous exact-match indels retained. Unresolved/duplicate mappings excluded with counts. No candidate overrides.')
    (root / 'qc' / 'preparation.json').write_text(json.dumps(audit, indent=2) + '\n')
    (root / 'status' / 'prepared.complete').write_text(audit['input_ma_sha256'] + '\n')
    (root / 'qc/input_ma.sha256').write_text(audit['input_ma_sha256'] + '  ' + str(final) + '\n')
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--source-sha256', required=True)
    parser.add_argument('--chain', type=Path, required=True)
    parser.add_argument('--trait', default='MCH')
    parser.add_argument('--source', type=Path)
    args = parser.parse_args()
    prepare(args.root, args.source_sha256, args.chain, args.trait, args.source)
