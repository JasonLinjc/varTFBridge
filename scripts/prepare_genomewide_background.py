#!/usr/bin/env python3
"""Prepare same-cell accessible, reference-validated genome-wide GWAS SNVs."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta

from genomewide_background_common import (
    ROOT, OLD, CLUMP, FASTA, TRAITS, CELLS, read, sha, start, finish,
    write_json, tracks, reference, decode, strata,
)


def main(chrom):
    out = ROOT / 'prepared' / f'chr{chrom}'
    if not start(out):
        return
    dnase, _ = tracks()
    source_records, pieces, counters = {}, [], Counter()
    prefix, n, width = reference(chrom)
    bim_hash, fam_hash = sha(prefix + '.bim'), sha(prefix + '.fam')
    targets = pd.concat([read(OLD / 'prepared' / t / 'variants.tsv.gz') for t in TRAITS])
    request_keys = set(pd.concat([read(OLD / 'prepared' / t / 'requests.tsv.gz') for t in TRAITS]).variant_key)
    targets = targets.loc[targets.variant_key.isin(request_keys) & targets.chrom.eq(f'chr{chrom}')]
    target_ids = set(targets.rsid)
    for trait in TRAITS:
        source = CLUMP / trait / f'loci/native_hg38_chr{chrom}_sourceall/summary.raw.tsv'
        qc_path = CLUMP / trait / f'qc/chr{chrom}.json'
        qc = json.loads(qc_path.read_text())
        assert qc['bim_sha256'] == bim_hash and qc['fam_sha256'] == fam_hash
        for suffix in ('.bed', '.bim', '.fam'):
            stat = Path(prefix + suffix).stat()
            assert stat.st_size == qc['ld_metadata'][suffix]['bytes']
            assert stat.st_mtime_ns == qc['ld_metadata'][suffix]['mtime_ns']
        source_records[str(source)] = dict(sha256=sha(source), bytes=source.stat().st_size,
                                           upstream_qc_sha256=sha(qc_path))
        for d in read(source, chunksize=150000):
            counters[trait + '_source_rows'] += len(d)
            hit = np.zeros(len(d), dtype=bool)
            for cell in CELLS:
                hit |= dnase[cell].contains(f'chr{chrom}', d.position.to_numpy() - 1)
            d = d.loc[hit | d.rsid.isin(target_ids)].copy()
            counters[trait + '_accessible_or_target'] += len(d)
            valid = d.allele1.isin(list('ACGT')) & d.allele2.isin(list('ACGT')) & d.allele1.ne(d.allele2)
            for name in ['maf', 'beta', 'se', 'p', 'n', 'effect_allele_frequency', 'info', 'position', 'ld_minor_allele_count']:
                d[name] = pd.to_numeric(d[name], errors='coerce')
                valid &= np.isfinite(d[name])
            valid &= d.maf.gt(0) & d.maf.le(.5) & d.se.gt(0) & d.n.gt(0) & d.p.between(0, 1)
            valid &= d['info'].between(0, 1) & d.effect_allele_frequency.gt(0) & d.effect_allele_frequency.lt(1)
            valid &= d.position.gt(0) & d.position.mod(1).eq(0) & d.chromosome.eq(chrom)
            counters[trait + '_invalid_or_nonSNV'] += int((~valid).sum())
            d = d.loc[valid].copy()
            counters[trait + '_info_lt08_retained'] += int(d['info'].lt(.8).sum())
            d['trait'] = trait
            pieces.append(d)
    data = pd.concat(pieces, ignore_index=True)
    assert not data.duplicated(['trait', 'rsid']).any()
    for column in ['position', 'allele1', 'allele2']:
        assert data.groupby('rsid')[column].nunique().eq(1).all()
    variants = data.drop_duplicates('rsid')[['rsid', 'position', 'allele1', 'allele2']].copy()
    wanted = set(variants.rsid)
    selected = []
    with open(prefix + '.bim') as handle:
        for index, line in enumerate(handle):
            c, rsid, cm, pos, a1, a2 = line.split()
            if rsid in wanted:
                assert int(c) == chrom
                selected.append((rsid, index, int(pos), a1, a2))
    metadata = pd.DataFrame(selected, columns=['rsid', 'bim_index', 'bim_pos', 'bim_a1', 'bim_a2'])
    variants = variants.merge(metadata, on='rsid', validate='one_to_one')
    assert len(variants) == len(wanted)
    assert (variants.position == variants.bim_pos).all()
    assert (variants.allele1 == variants.bim_a1).all() and (variants.allele2 == variants.bim_a2).all()
    fasta = Fasta(str(FASTA), as_raw=True, sequence_always_upper=True, rebuild=False)
    seqs, ref, alt, statuses, geno = [], [], [], [], []
    with open(prefix + '.bed', 'rb') as handle:
        assert handle.read(3) == b'\x6c\x1b\x01'
        for r in variants.itertuples():
            pos0 = int(r.position) - 1
            seq = str(fasta[f'chr{chrom}'][pos0 - 50:pos0 + 51]) if 50 <= pos0 < len(fasta[f'chr{chrom}']) - 50 else ''
            ok = len(seq) == 101 and not set(seq) - set('ACGT') and seq[50] in (r.allele1, r.allele2)
            seqs.append(seq)
            ref.append(seq[50] if ok else '')
            alt.append((r.allele2 if seq[50] == r.allele1 else r.allele1) if ok else '')
            statuses.append('scored' if ok else 'invalid_reference_or_context')
            handle.seek(3 + r.bim_index * width)
            packed = handle.read(width)
            assert len(packed) == width
            x = decode(packed, n)
            missing = np.isnan(x)
            freq = float(np.nanmean(x)) / 2
            mac = 2 * (~missing).sum() * min(freq, 1 - freq)
            geno.append((float(missing.mean()), freq, float(mac)))
    fasta.close()
    variants['ref'], variants['alt'], variants['score_status'] = ref, alt, statuses
    variants[['missing_rate', 'ld_a1_frequency_actual', 'mac_actual']] = geno
    variants['chrom'], variants['pos0'] = f'chr{chrom}', variants.position.astype(int) - 1
    variants['variant_key'] = str(chrom) + ':' + variants.position.astype(int).astype(str) + ':' + variants.ref + '>' + variants.alt
    good = variants.score_status.eq('scored') & variants.missing_rate.le(.02) & variants.mac_actual.ge(19.999)
    variants.loc[~good].to_csv(out / 'excluded_variants.tsv.gz', sep='\t', index=False)
    counters['reference_or_genotype_exclusions'] = int((~good).sum())
    sequences = np.array(seqs, dtype='U101')[good.to_numpy()]
    variants = variants.loc[good].reset_index(drop=True)
    assert variants.variant_key.is_unique
    assert request_keys.intersection(targets.variant_key) <= set(variants.variant_key), 'Target excluded: inspect QC before continuing'
    variants['gc_fraction'] = [(s[25:76].count('G') + s[25:76].count('C')) / 51 for s in sequences]
    variants['gc_bin'] = np.minimum(9, (10 * variants.gc_fraction).astype(int))
    for cell in CELLS:
        variants[cell + '_SNP_DNase'] = dnase[cell].contains(f'chr{chrom}', variants.pos0.to_numpy())
    fields = ['rsid', 'variant_key', 'ref', 'alt', 'ld_a1_frequency_actual']
    data = data.merge(variants[fields], on='rsid', validate='many_to_one')
    compatible = abs(data.effect_allele_frequency - data.ld_a1_frequency_actual).le(.1)
    for trait in TRAITS:
        counters[trait + '_actual_AF_discrepancy'] = int((data.trait.eq(trait) & ~compatible).sum())
    data = data.loc[compatible].copy()
    data['beta_alt'] = np.where(data.allele1.eq(data.alt), data.beta, -data.beta)
    data['alt_frequency'] = np.where(data.allele1.eq(data.alt), data.effect_allele_frequency, 1 - data.effect_allele_frequency)
    data['match_stratum'] = strata(data.maf, data.ref, data.alt)
    variants.to_csv(out / 'variants.tsv.gz', sep='\t', index=False)
    np.save(out / 'sequences.npy', sequences)
    data.to_csv(out / 'trait_gwas_qc.tsv.gz', sep='\t', index=False)
    write_json(out / 'inputs.json', dict(sources=source_records, bim_sha256=bim_hash,
        fam_sha256=fam_hash, fasta_fai_sha256=sha(str(FASTA) + '.fai'),
        reference_metadata={s: dict(bytes=Path(prefix + s).stat().st_size, mtime_ns=Path(prefix + s).stat().st_mtime_ns) for s in ('.bed', '.bim', '.fam')}))
    finish(out, chrom=chrom, variants=len(variants), trait_rows=len(data), counts=dict(counters),
           n_reference=n, genotype_exported=False)
    print('PREPARED', chrom, len(variants), dict(counters), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--chrom', type=int, required=True, choices=range(1, 23))
    main(p.parse_args().chrom)
