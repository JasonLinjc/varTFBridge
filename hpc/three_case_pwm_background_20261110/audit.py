"""Count existing sequence/LD controls using the project's deterministic PWM scorer."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig
from scipy.special import log_ndtr

from genomewide_background_common import BASE, ROOT, PFMS, read, sha, tracks
from run_motif_perturbation_pilot import mutation, score_batch, score_scalar, load_pwms

OUT = BASE / 'three_case_pwm_background_20261110'
GENETIC = BASE / 'expanded_region_background_20261110/evidence/all_eligible_regional_members.tsv.gz'
CASES = {
    'rs10133795': ('MRV', 'ALT', ['MA0140.3', 'MA0035.5', 'MA0036.4']),
    'rs144204502': ('MCV', 'REF', ['MA0865.3', 'MA0471.3', 'MA1122.2']),
    'rs187500777': ('RC', 'REF', ['MA0489.3', 'MA0099.4', 'MA0496.4', 'MA1633.2']),
}


def load_panel(motifs):
    target_keys = set(motifs.variant_key)
    substitutions = {mutation(k[-3], k[-1]) for k in target_keys}
    frames = []
    for chrom in range(1, 23):
        prep, ld = ROOT / f'prepared/chr{chrom}', ROOT / f'ld/chr{chrom}'
        files = [(prep, 'variants.tsv.gz'), (prep, 'sequences.npy'), (ld, 'variant_units.tsv.gz')]
        for folder, name in files:
            assert sha(folder / name) == json.loads((folder/'COMPLETE.json').read_text())['outputs'][name]
        variants = read(prep/'variants.tsv.gz')
        sequences = np.load(prep/'sequences.npy', mmap_mode='r')
        assert len(variants) == len(sequences)
        variants['mutation'] = [mutation(r, a) for r, a in zip(variants.ref, variants.alt)]
        use = variants.K562_SNP_DNase & variants.mutation.isin(substitutions)
        variants = variants.loc[use | variants.variant_key.isin(target_keys)].copy()
        variants['seq'] = sequences[variants.index.to_numpy()]
        assert all(len(s) == 101 and s[50] == r for s, r in zip(variants.seq, variants.ref))
        units = read(ld/'variant_units.tsv.gz')
        frames.append(variants.merge(units[['variant_key','unit_r2_0.1','unit_r2_0.2']],
                                      on='variant_key', validate='one_to_one'))
    data = pd.concat(frames, ignore_index=True)
    assert data.variant_key.is_unique and target_keys <= set(data.variant_key)
    assert data[['unit_r2_0.1','unit_r2_0.2']].notna().all().all()
    return data


def annotate_dnase(data):
    receipt = BASE/'mch_dnase_exchangeability_20261102/resources/signal_receipt.json'
    signals = json.loads(receipt.read_text())['files']
    assert len(signals) == 2
    per_rep = []
    for track in signals:
        assert track['assembly'] == 'GRCh38' and track['biosample'] == 'K562'
        assert sha(track['path']) == track['sha256']
        with pyBigWig.open(track['path']) as bw:
            means = []
            for row in data.itertuples():
                values = np.asarray(bw.values(row.chrom, row.pos0-250, row.pos0+251)) if (
                    row.pos0 >= 250 and row.pos0+251 <= bw.chroms(row.chrom)) else np.array([np.nan])
                means.append(values.mean() if len(values) == 501 and np.isfinite(values).all() else np.nan)
        per_rep.append(means)
    data['log_dnase'] = np.log1p(np.mean(per_rep, axis=0))


def genetic_table():
    source = read(GENETIC, usecols=['trait','variant_key','finemap_pip','z'])
    assert source.finemap_pip.between(0, 1).all() and np.isfinite(source.z).all()
    source['abs_z'] = source.z.abs()
    return {trait: frame.groupby('variant_key').agg(pip=('finemap_pip','max'), z=('abs_z','max'))
            for trait, frame in source.groupby('trait')}


def score(motif, pwm, data, genetics, dnase, footprint):
    trait, active, _ = CASES[motif.rsid]
    col = 0 if active == 'REF' else 1
    target = data.loc[data.variant_key.eq(motif.variant_key)].iloc[0]
    target_score = score_scalar(target.seq, target.alt, pwm)
    scale = pwm.max(axis=1).sum()
    binding = target_score[col] / scale
    start = int(target.pos0 + target_score[4] - (len(pwm)-1)/2)
    assert np.isfinite(target.log_dnase) and target.K562_SNP_DNase
    assert dnase.contains(target.chrom, [target.pos0 + target_score[4]])[0]
    candidates = data.loc[data.K562_SNP_DNase & data.chrom.ne(target.chrom) &
                          data.mutation.eq(target.mutation)].copy()
    gc_ok = (candidates.gc_fraction-target.gc_fraction).abs().le(2/51 + 1e-12)
    dnase_ok = (candidates.log_dnase-target.log_dnase).abs().le(.5)
    pool = candidates.loc[gc_ok & dnase_ok].copy()
    result = score_batch(pool.seq.tolist(), pool.alt.tolist(), pwm)
    if len(pool):
        np.testing.assert_allclose(result[0], score_scalar(pool.iloc[0].seq, pool.iloc[0].alt, pwm), atol=1e-10, rtol=0)
    pool['motif_center'] = pool.pos0 + result[:,4]
    pool['binding'] = result[:,col] / scale
    pool['delta_pwm'] = result[:,2]
    center_ok = np.zeros(len(pool), dtype=bool)
    fp_ok = center_ok.copy()
    for chrom, idx in pool.groupby('chrom').indices.items():
        sub = pool.iloc[idx]
        center_ok[idx] = dnase.contains(chrom, sub.motif_center)
        fp_ok[idx] = footprint.contains(chrom, sub.pos0) & footprint.contains(chrom, sub.motif_center)
    pool['foodie_joint'] = fp_ok
    pool = pool.loc[center_ok & (pool.binding-binding).abs().le(.10 + 1e-12)].copy()
    pool['pip'] = pool.variant_key.map(genetics[trait].pip)
    pool['genetic_z'] = pool.variant_key.map(genetics[trait].z)
    pool['rsid_target'], pool['motif_id'], pool['trait'] = motif.rsid, motif.motif_id, trait
    measured = pool.pip.notna()
    target_z = genetics[trait].z.get(target.variant_key, np.nan)
    maf = lambda v: np.minimum(v, 1-v)
    strength = lambda z: np.log1p((-np.log(2)-log_ndtr(-z))/np.log(10))
    maf_ok = (np.log10(maf(pool.ld_a1_frequency_actual))-np.log10(maf(target.ld_a1_frequency_actual))).abs().le(.3)
    assoc_ok = (strength(pool.genetic_z)-strength(target_z)).abs().le(.5)
    strata = {
        'sequence_all': np.ones(len(pool), dtype=bool), 'sequence_FOODIE': pool.foodie_joint,
        'same_trait_FINEMAP_measured': measured, 'same_trait_FINEMAP_low_PIP': measured & pool.pip.le(.01),
        'same_trait_FINEMAP_measured_FOODIE': measured & pool.foodie_joint,
        'same_trait_FINEMAP_low_PIP_FOODIE': measured & pool.pip.le(.01) & pool.foodie_joint,
        'same_trait_FINEMAP_MAF_and_GWAS_matched': measured & maf_ok & assoc_ok,
        'no_eligible_same_trait_FINEMAP_record': ~measured,
    }
    pool['MAF_GWAS_matched'] = maf_ok & assoc_ok
    same_site = start == motif.start0 and start + len(pwm) == motif.end0
    same_scores = np.allclose(target_score[:2], [motif.ref_score,motif.alt_score], rtol=0, atol=1e-8)
    rows = []
    for label, mask in strata.items():
        sub = pool.loc[mask]
        rows.append(dict(rsid=motif.rsid, trait=trait, motif_id=motif.motif_id, TF=motif.TF,
            active_allele=active, target_binding=binding, legacy_same_span=same_site, legacy_same_score=same_scores,
            rescan_start0=start, rescan_end0=start+len(pwm), target_FINEMAP_PIP=genetics[trait].pip.get(target.variant_key),
            background=label, SNPs=len(sub), LD_r2_01=sub['unit_r2_0.1'].nunique(),
            LD_r2_02=sub['unit_r2_0.2'].nunique(), chromosomes=sub.chrom.nunique(),
            before_gc_dnase=len(candidates), with_signal=int(candidates.log_dnase.notna().sum()),
            after_gc_dnase=len(result)))
    return rows, pool.drop(columns='seq')


def main():
    output = OUT/'results'
    output.mkdir(exist_ok=False)
    motifs = read(OUT/'code/motifs.tsv')
    motifs = pd.concat([motifs.loc[motifs.rsid.eq(rs) & motifs.motif_id.isin(ids)]
                        for rs, (_, _, ids) in CASES.items()])
    assert len(motifs) == 10 and not motifs.duplicated(['rsid','motif_id']).any()
    data = load_panel(motifs)
    annotate_dnase(data)
    genetics = genetic_table()
    dnase, fp = tracks()
    matrices = load_pwms(PFMS, set(motifs.motif_id))
    rows, pools = [], []
    for motif in motifs.itertuples(index=False):
        counts, pool = score(motif, matrices[motif.motif_id], data, genetics, dnase['K562'], fp['K562'])
        rows.extend(counts)
        pools.append(pool)
        print(motif.rsid, motif.motif_id, counts[0]['LD_r2_01'], flush=True)
    pd.DataFrame(rows).to_csv(output/'counts.tsv', sep='\t', index=False)
    pd.concat(pools).to_csv(output/'eligible_controls.tsv.gz', sep='\t', index=False)
    receipt = dict(status='complete', rows=len(rows), profiles=len(motifs),
        genetic_source_sha256=sha(GENETIC), motif_table_sha256=sha(OUT/'code/motifs.tsv'), pwm_sha256=sha(PFMS),
        data_n=len(data), missing_DNase=int(data.log_dnase.isna().sum()), new_AI_inference=False,
        original_qc_modified=False, missing_PIP_imputed=False, counts_sha256=sha(output/'counts.tsv'))
    (output/'VALIDATION.json').write_text(json.dumps(receipt,indent=2)+'\n')


if __name__ == '__main__':
    main()
