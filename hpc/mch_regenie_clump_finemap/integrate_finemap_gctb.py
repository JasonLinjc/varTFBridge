#!/usr/bin/env python3
"""FINEMAP-universe comparison with conservative exact-allele GCTB joins."""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

BASE = Path('/__vartfbridge__/work')
PANEL = BASE / 'erythroid14_regenie_clump_finemap_hg38_20260919/traits'
OVERSIZED = BASE / 'erythroid15_oversized_joint_hg38_20260921/traits'
GWFM = BASE / 'erythroid14_regenie_gwfm_hg38_20260915/traits'
ANNOT = BASE / 'varTFBridge/latest_hg38_gwfm_foodie_tf_gene_20260920'
AI = BASE / 'varTFBridge/foodie702_four_models_20260924'
COMMON = BASE / 'varTFBridge/regenie_gtex_genomewide_20260921/workflow'
TRAITS = 'HC HLDRC HLSRP HP IRF MCH MCHC MCV MRV MSCV RBC RBCDW RC RP'.split()


def unordered_key(chrom, pos, a, b):
    a, b = a.astype(str).str.upper(), b.astype(str).str.upper()
    return (chrom.astype(str).str.replace(r'^chr', '', regex=True) + ':'
            + pos.astype(int).astype(str) + ':' + a.where(a <= b, b)
            + '/' + b.where(a <= b, a))


def footprint_index(path):
    records = defaultdict(list)
    for row in pd.read_csv(path, sep='\t', header=None).itertuples(index=False):
        records[str(row[0]).removeprefix('chr')].append((int(row[1]), int(row[2]), str(row[3])))
    result = {}
    for chrom, rows in records.items():
        rows.sort()
        starts = np.array([r[0] for r in rows])
        ends = np.array([r[1] for r in rows])
        result[chrom] = (starts, ends, np.maximum.accumulate(ends), rows)
    return result


def overlaps(index, chrom, start, end):
    if chrom not in index:
        return ''
    starts, ends, maxima, rows = index[chrom]
    stop = np.searchsorted(starts, end, side='left')
    begin = np.searchsorted(maxima, start, side='right')
    return ';'.join(rows[i][2] for i in range(begin, stop) if ends[i] > start)


def read_loci(trait, out, limit=None):
    frames, qc = [], []
    for oversized, root in [(False, PANEL / trait), (True, OVERSIZED / trait)]:
        manifest = pd.read_csv(root / 'manifests/all_loci.tsv', sep='\t')
        for row in manifest.itertuples():
            if not oversized and int(row.n_variants_raw) > 50000:
                continue
            if limit and len(frames) >= limit:
                break
            loc = root / 'loci' / row.locus_id
            assert (loc / 'finemap/success').exists(), loc
            d = pd.read_csv(loc / 'summary.tsv', sep='\t')
            fm = pd.read_csv(loc / 'finemap/output.snp', sep=r'\s+')
            assert set(d.rsid) == set(fm.rsid) and not fm.rsid.duplicated().any()
            assert np.isfinite(fm.prob).all() and fm.prob.between(0, 1).all()
            d = d.merge(fm[['rsid', 'prob']], on='rsid', validate='one_to_one').rename(columns={'prob':'finemap_pip'})
            d['locus_id'], d['oversized'] = row.locus_id, oversized
            d['susie_status'] = 'not_completed_discontinued'
            if (loc / 'susie/success').exists():
                diag = pd.read_csv(loc / 'susie/diagnostics.tsv', sep='\t', dtype=str).set_index('metric').value.to_dict()
                d['susie_status'] = 'converged' if diag.get('converged') == 'TRUE' else 'nonconverged'
            qc.append(dict(locus_id=row.locus_id, oversized=oversized, variants=len(d),
                           finemap_pip_sum=float(d.finemap_pip.sum()),
                           kmax10_saturation_screen=bool(d.finemap_pip.sum() >= 9.5),
                           scientific_qc='search_robustness_LD_mismatch_and_kmax_sensitivity_pending'))
            frames.append(d)
    pd.DataFrame(qc).to_csv(out / 'locus_qc.tsv', sep='\t', index=False)
    return pd.concat(frames, ignore_index=True)


def main(args):
    sys.path.insert(0, str(COMMON))
    from common import normalize_variants, FASTA
    trait, out = args.trait, args.out
    out.mkdir(parents=True, exist_ok=False)
    provenance = dict(trait=trait, scope='all FINEMAP regional variants; not all genome-wide GCTB rows',
                      matching='hg38 position and unordered literal forward alleles, never rsID alone; different indel representations may remain unmatched',
                      annotation='reference-validated left-normalized REF>ALT; raw K562 FOODIE BED, no flank extension',
                      footprint_indels='reference span including anchor; overlap is not proof of motif disruption',
                      reference=str(FASTA), gctb=str(GWFM / trait / 'results' / f'{trait}_hg38.forward.snpRes.gz'),
                      ai=str(AI / 'outputs/primary_edit_scores.tsv.gz'),
                      limitation='AI coverage is selected 702-candidate set; missing is unscored, not zero; LD panels/models differ')
    (out / 'provenance.json').write_text(json.dumps(provenance, indent=2)+'\n')
    inputs = {}
    for path in [Path(provenance['gctb']), Path(provenance['ai']),
                 ANNOT / 'input/K562_new_FOODIE_footprints.hg38.bed', FASTA, Path(str(FASTA)+'.fai')]:
        stat = path.stat()
        record = dict(bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)
        if stat.st_size < 100_000_000:
            record['sha256'] = hashlib.sha256(path.read_bytes()).hexdigest()
        inputs[str(path)] = record
    (out / 'input_metadata.json').write_text(json.dumps(inputs, indent=2)+'\n')
    print('READ LOCI', trait, flush=True)
    d = read_loci(trait, out, args.limit)
    d['trait'] = trait
    d['join_key'] = unordered_key(d.chromosome, d.position, d.allele1, d.allele2)
    d['finemap_duplicate_key'] = d.join_key.duplicated(keep=False)
    wanted = set(d.join_key)
    gparts, outside = [], []
    columns = ['Name','Chrom','Position','A1','A2','A1Frq','A1Effect','PIP','GelmanRubin_R']
    print('SCAN GCTB', trait, flush=True)
    for g in pd.read_csv(provenance['gctb'], sep='\t', usecols=columns, chunksize=250000):
        g['join_key'] = unordered_key(g.Chrom, g.Position, g.A1, g.A2)
        inside = g.join_key.isin(wanted)
        gparts.append(g.loc[inside])
        outside.append(g.loc[~inside & g.PIP.ge(.1)])
    pd.concat(outside, ignore_index=True).to_csv(out / 'gctb_pip01_unmatched_to_finemap.tsv.gz', sep='\t', index=False)
    g = pd.concat(gparts, ignore_index=True)
    dup = g.join_key.duplicated(keep=False)
    g.loc[dup].to_csv(out / 'gctb_ambiguous_keys.tsv.gz', sep='\t', index=False)
    ambiguous = set(g.loc[dup, 'join_key'])
    g = g.loc[~dup].rename(columns={c:'gctb_'+c for c in columns})
    d = d.merge(g, on='join_key', how='left', validate='many_to_one')
    d['gctb_match_status'] = np.where(d.join_key.isin(ambiguous), 'ambiguous_duplicate_excluded',
                                      np.where(d.gctb_Name.notna(), 'exact_hg38_allele_pair', 'not_matched_not_zero'))
    d['gctb_rhat_flag'] = d.gctb_GelmanRubin_R.gt(1.2)
    d['gctb_rhat_missing_or_nonfinite'] = ~np.isfinite(d.gctb_GelmanRubin_R)
    d['gctb_pip_invalid'] = d.gctb_Name.notna() & (~np.isfinite(d.gctb_PIP) | ~d.gctb_PIP.between(0,1))
    skeptical_path = GWFM / trait / 'results' / f'{trait}_hg38.skepticalSNPs'
    skeptical = {line.split()[1] for line in skeptical_path.open() if len(line.split()) > 1}
    d['gctb_skeptical'] = d.gctb_Name.isin(skeptical)
    d['low_ld_mac_lt20'] = d.ld_minor_allele_count.lt(20)
    print('NORMALIZE', trait, len(d), flush=True)
    frame = pd.DataFrame(dict(chrom=d.chromosome, pos=d.position, ref=d.source_allele0, alt=d.source_allele1))
    frame['row_id'] = np.arange(len(d))
    valid, rejected = normalize_variants(frame, out / 'normalization')
    rejected.to_csv(out / 'reference_rejected.tsv.gz', sep='\t', index=False)
    mapping = valid[['row_id','key']].rename(columns={'key':'variant_key'}).set_index('row_id')
    d['variant_key'] = d.index.to_series().map(mapping.variant_key)
    parts = d.variant_key.str.extract(r'^([^:]+):(\d+):([^>]+)>(.+)$')
    d['hg38_chrom'], d['hg38_pos'], d['ref'], d['alt'] = parts[0], pd.to_numeric(parts[1], errors='coerce').astype('Int64'), parts[2], parts[3]
    d['reference_status'] = np.where(d.variant_key.notna(), 'reference_validated_normalized', 'reference_rejected_no_annotation')
    d['normalized_duplicate_key'] = d.variant_key.notna() & d.variant_key.duplicated(keep=False)
    d['gwas_beta_alt'] = d.source_beta
    same = d.gctb_A1.eq(d.source_allele1)
    swap = d.gctb_A1.eq(d.source_allele0)
    d['gctb_posterior_beta_alt'] = np.where(same, d.gctb_A1Effect, np.where(swap, -d.gctb_A1Effect, np.nan))
    d['gctb_alt_frequency'] = np.where(same, d.gctb_A1Frq, np.where(swap, 1-d.gctb_A1Frq, np.nan))
    d['gwas_alt_frequency'] = np.where(d.allele1.eq(d.source_allele1), d.effect_allele_frequency, 1-d.effect_allele_frequency)
    d['cross_reference_af_difference_gt01'] = (d.gctb_alt_frequency-d.gwas_alt_frequency).abs().gt(.1)
    # REF normalization is required before projecting edits onto footprint/model coordinates.
    fp = footprint_index(ANNOT / 'input/K562_new_FOODIE_footprints.hg38.bed')
    keys = d.variant_key.dropna().unique()
    hits = {}
    for key in keys:
        chrom, pos, alleles = key.split(':'); ref, alt = alleles.split('>')
        hits[key] = overlaps(fp, chrom, int(pos)-1, int(pos)-1+len(ref))
    d['foodie_ids'] = d.variant_key.map(hits).fillna('')
    d['foodie_overlap'] = d.foodie_ids.ne('')
    model = pd.read_csv(AI / 'outputs/primary_edit_scores.tsv.gz', sep='\t')
    resolved = model.loc[model.interpretation.eq('resolved') & model.status.eq('ok')].copy()
    assert not resolved.duplicated(['match_key','model','assay']).any()
    d['ai_status'] = np.where(d.variant_key.isin(resolved.match_key), 'existing_resolved_predictions', 'unscored')
    ambig_keys = set(model.loc[~model.interpretation.eq('resolved'), 'match_key'])
    d.loc[d.variant_key.isin(ambig_keys), 'ai_status'] = 'ambiguous_edit_predictions_not_joined'
    d.loc[d.variant_key.isna(), 'ai_status'] = 'reference_rejected'
    d['cross_method_support'] = np.select([
        d.finemap_pip.ge(.9) & d.gctb_PIP.ge(.9),
        d.finemap_pip.ge(.9), d.gctb_PIP.ge(.9)],
        ['both_pip_ge09','finemap_pip_ge09','gctb_pip_ge09'], default='neither_pip_ge09')
    d['scientific_qc'] = 'pending_search_LD_mismatch_kmax_and_GCTB_global_convergence_review'
    print('WRITE', trait, flush=True)
    d.to_csv(out / 'finemap_gctb_all.tsv.gz', sep='\t', index=False)
    selected = d.loc[d.finemap_pip.ge(.1) | d.gctb_PIP.ge(.1)].copy()
    selected.to_csv(out / 'finemap_gctb_pip01.tsv.gz', sep='\t', index=False)
    food = d.loc[d.foodie_overlap].copy()
    food.to_csv(out / 'foodie_intersection_all.tsv.gz', sep='\t', index=False)
    food.loc[food.finemap_pip.ge(.1) | food.gctb_PIP.ge(.1)].to_csv(out / 'foodie_intersection_pip01.tsv.gz', sep='\t', index=False)
    # Long format retains individual models/assays and sensitivity flags without averaging.
    ai_join = food.loc[food.ai_status.eq('existing_resolved_predictions')].merge(
        resolved, left_on='variant_key', right_on='match_key', how='inner', validate='many_to_many')
    ai_join.to_csv(out / 'foodie_ai_models.tsv.gz', sep='\t', index=False)
    food.loc[(food.finemap_pip.ge(.9) | food.gctb_PIP.ge(.9)) & food.ai_status.eq('unscored'),
             ['variant_key','trait','rsid','finemap_pip','gctb_PIP','foodie_ids','reference_status','normalized_duplicate_key']].to_csv(
                 out / 'high_pip_foodie_ai_unscored.tsv', sep='\t', index=False)
    summary = dict(trait=trait, rows=len(d), loci=d.locus_id.nunique(),
        finemap_pip_ge09=int(d.finemap_pip.ge(.9).sum()),
        both_pip_ge09=int((d.finemap_pip.ge(.9)&d.gctb_PIP.ge(.9)).sum()),
        gctb_match_status=dict(Counter(d.gctb_match_status)),
        reference_rejected=len(rejected), normalized_duplicate_rows=int(d.normalized_duplicate_key.sum()),
        foodie_rows=len(food), foodie_pip01_rows=int((food.finemap_pip.ge(.1)|food.gctb_PIP.ge(.1)).sum()),
        foodie_ai_variants=int(ai_join.variant_key.nunique()), ai_long_rows=len(ai_join),
        high_pip_foodie_unscored=int((food.finemap_pip.ge(.9)&food.ai_status.eq('unscored')).sum()),
        gctb_rhat_flag_rows=int(d.gctb_rhat_flag.sum()), gctb_ambiguous_keys=len(ambiguous))
    (out / 'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    (out / 'success').write_text('Integration complete; QC flags are not a scientific pass.\n')
    print(json.dumps(summary), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trait', choices=TRAITS, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--limit', type=int, help='Small pilot only; not a full trait result')
    main(p.parse_args())
