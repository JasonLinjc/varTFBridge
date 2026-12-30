#!/usr/bin/env python3
"""Freeze GWAS-independent eRegulons, existing S-LDSC and scoring caches."""
import argparse
import gzip
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from pyfaidx import Fasta

from eregulon_calibration_common import (BASE, RUN, OLD, PREVIOUS, SOURCE, PFMS,
                                         FASTA, CELLS, TRAITS, bh, merge_intervals, read, sha)
from run_motif_perturbation_pilot import Intervals, load_pwms


def base():
    out = RUN / 'base'
    out.mkdir(parents=True, exist_ok=False)
    manifest = {}
    identity_path = BASE / 'foodie_three_cell_projection_20261021/results_v2/identity/motif_identity.tsv'
    identity = read(identity_path)
    identity = identity.loc[identity.identity_status.eq('resolved')].sort_values('motif_id')
    assert len(identity) == 953 and identity.human_program_id.nunique() == 895
    identity.to_csv(out / 'motif_identity.tsv', sep='\t', index=False)
    manifest[str(identity_path)] = sha(identity_path)
    programs = []
    for i, (pid, group) in enumerate(identity.groupby('human_program_id', sort=True)):
        assert group.human_ensembl_ids.nunique() == 1
        programs.append(dict(program_index=i, human_program_id=pid,
                             human_tf_symbols=group.iloc[0].human_tf_symbols,
                             human_ensembl_ids=group.iloc[0].human_ensembl_ids,
                             motif_ids=';'.join(group.motif_id), shard=i % 32))
    programs = pd.DataFrame(programs)
    programs.to_csv(out / 'programs.tsv', sep='\t', index=False)
    modules, tracks, counts = [], [], []
    receipt_path = BASE / 'foodie_motif_perturbation_pilot_20261021/resources/receipt.json'
    receipt = json.loads(receipt_path.read_text())
    manifest[str(receipt_path)] = sha(receipt_path)
    for record in receipt['files']:
        assert sha(record['path']) == record['sha256']
        manifest[record['path']] = record['sha256']
    (out / 'dnase_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
    for cell in CELLS:
        path = OLD / 'scaffold' / f'{cell}.reference_network.tsv.gz'
        edge = read(path)
        manifest[str(path)] = sha(path)
        exp_path = OLD / 'scaffold' / f'{cell}.gene_expression.tsv.gz'
        exp = read(exp_path).set_index('gene_id')
        manifest[str(exp_path)] = sha(exp_path)
        # Recompute expression from the replicate table, not a mean-only gate.
        tf_expression = {}
        for p in programs.itertuples():
            ids = p.human_ensembl_ids.split(';')
            values = [exp.loc[g, rep] if g in exp.index else np.nan for g in ids for rep in ('rep1','rep2')]
            tf_expression[p.human_program_id] = all(np.isfinite(v) and v >= 1 for v in values)
        expr = edge.human_program_id.map(tf_expression).fillna(False).astype(bool)
        gene = edge.target_gene_id.map(exp.rep1).ge(1) & edge.target_gene_id.map(exp.rep2).ge(1)
        keep = edge.identity_status.eq('resolved') & expr & gene
        d = edge.loc[keep].copy()
        d['eRegulon_id'] = cell + '|' + d.human_program_id
        d['base_definition'] = 'GWAS_independent_reference_motif_foodie_dnase_re2g_RNA'
        d.to_csv(out / f'{cell}.base_edges.tsv.gz', sep='\t', index=False)
        for p in programs.itertuples():
            g = d.loc[d.human_program_id.eq(p.human_program_id)]
            modules.append(dict(cell=cell, program_index=p.program_index, human_program_id=p.human_program_id,
                                human_tf_symbols=p.human_tf_symbols, eRegulon_id=cell+'|'+p.human_program_id,
                                tf_expressed_both_reps=tf_expression[p.human_program_id], base_edges=len(g),
                                footprints=g.footprint_id.nunique(), genes=g.target_gene_id.nunique(),
                                cres=g[['chrom','element_start','element_end']].drop_duplicates().shape[0]))
            for chrom, cg in g.groupby('chrom'):
                roi = np.c_[np.maximum(cg.fp_start, cg.element_start), np.minimum(cg.fp_end, cg.element_end)]
                for a, b in merge_intervals(roi):
                    tracks.append(dict(cell=cell, human_program_id=p.human_program_id, chrom=chrom,
                                       start=a, end=b))
        counts.append(dict(cell=cell, original_edges=len(edge), base_edges=len(d),
                           excluded_edges=int((~keep).sum()), base_programs=d.human_program_id.nunique(),
                           base_genes=d.target_gene_id.nunique()))
    pd.DataFrame(modules).to_csv(out/'modules.tsv', sep='\t', index=False)
    pd.DataFrame(tracks).to_csv(out/'program_tracks.tsv.gz', sep='\t', index=False)
    pd.DataFrame(counts).to_csv(out/'base_counts.tsv', sep='\t', index=False)
    # Existing S-LDSC, complete 29-trait panels; no new regression.
    ldsc_root = Path('/__vartfbridge__/shared/TFBS_calling_benchmarking/BM_sc_data/gwas_trait_validation/runs/ldsc')
    frames, log_records = [], []
    expected_traits = None
    for cell in CELLS:
        path = ldsc_root/'collect'/f'FOODIE260818_{cell}_29traits_N408112_enrichment.tsv'
        d = read(path)
        assert len(d) == 58 and not d.duplicated(['trait','annotation']).any()
        assert set(d.annotation) == {'FPraw','FP50'} and d.cell.eq(cell).all()
        for annotation, g in d.groupby('annotation'):
            assert g.trait.nunique() == 29
            if expected_traits is None:
                expected_traits = set(g.trait)
            assert set(g.trait) == expected_traits
        manifest[str(path)] = sha(path)
        # Verify raw footprint coordinate union equals the S-LDSC BED annotation.
        original_fp = SOURCE/'input'/f'{cell}_NDR_Called_Footprints.bed'
        ldsc_fp = ldsc_root/'beds/FOODIE260818'/f'FOODIE260818.{cell}.FOODIE.FPraw.hg38.bed3'
        a, b = Intervals([original_fp]), Intervals([ldsc_fp])
        autosomes = {'chr'+str(i) for i in range(1,23)}
        assert set(a.data) & autosomes == set(b.data)
        for chrom in b.data:
            np.testing.assert_array_equal(a.data[chrom], b.data[chrom])
        manifest[str(original_fp)], manifest[str(ldsc_fp)] = sha(original_fp), sha(ldsc_fp)
        for row in d.itertuples(index=False):
            result = Path(row.results_path)
            table = read(result)
            assert len(table) >= 90 and table.Category.str.contains('MAF_Adj_LLD_AFR').any()
            matched = table.loc[table.Category.eq(row.category)]
            assert len(matched) == 1
            np.testing.assert_allclose(matched['Enrichment'].iloc[0], row.Enrichment)
            log = result.with_suffix('.log')
            text = log.read_text()
            assert 'Analysis finished' in text and 'N408112_20260819' in text
            assert '1000G.mac5eur' in text and 'weights_GRCh38' in text
            assert 'MAF_Adj_LLD_AFRL2_0' in text
            log_records.append(dict(cell=cell, trait=row.trait, annotation=row.annotation,
                                    result_sha256=sha(result), log_path=str(log), log_sha256=sha(log),
                                    invert_anyway='--invert-anyway' in text,
                                    warning_lines=' | '.join(x for x in text.splitlines() if 'WARNING' in x.upper())))
        frames.append(d)
    all_ldsc = pd.concat(frames, ignore_index=True)
    all_ldsc['coefficient_p_two_sided'] = all_ldsc['Coefficient_z-score'].map(lambda z: math.erfc(abs(z)/np.sqrt(2)))
    all_ldsc['coefficient_q_87_tests'] = np.nan
    for ann, g in all_ldsc.groupby('annotation'):
        all_ldsc.loc[g.index,'coefficient_q_87_tests'] = bh(g.coefficient_p_two_sided)
    all_ldsc['model_scope'] = 'baseline_adjusted_separate_cell_not_joint_cell_contrast'
    all_ldsc['source_GWAS'] = 'EUR_CELL_2020_N408112_29traits_rmMHC'
    all_ldsc.to_csv(out/'sldsc_29traits_all.tsv', sep='\t', index=False)
    pd.DataFrame(log_records).to_csv(out/'sldsc_log_audit.tsv', sep='\t', index=False)
    focus = all_ldsc.loc[all_ldsc.trait.isin(['mch','mcv','rdw_cv'])].copy()
    focus['network_trait'] = focus.trait.map(dict(mch='MCH',mcv='MCV',rdw_cv='RBCDW'))
    focus.to_csv(out/'sldsc_focus.tsv', sep='\t', index=False)
    (out/'input_manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
    (out/'COMPLETE.json').write_text(json.dumps(dict(base_counts=counts, programs=len(programs),
                                                  sldsc_rows=len(all_ldsc)), indent=2)+'\n')
    print((out/'COMPLETE.json').read_text(), flush=True)


def trait_cache(trait):
    out = RUN/'prepared'/trait
    out.mkdir(parents=True, exist_ok=False)
    source = PREVIOUS/'results'/trait
    targets = read(source/'targets.tsv.gz', dtype={'hg38_chrom':str})
    ld_qc = read(PREVIOUS/'ld'/trait/'variant_ld_qc.tsv')
    assert set(targets.variant_key) == set(ld_qc.variant_key)
    assert targets.score_status.eq('scored').all()
    assert not targets.duplicated(['method','variant_key']).any()
    old_projection = read(OLD/'evidence/selected_trait_variant_cell.tsv.gz')
    selected = old_projection.loc[old_projection.trait.eq(trait)]
    is_snv = selected.ref.str.len().eq(1) & selected.alt.str.len().eq(1)
    site_keys = set(selected.loc[is_snv,'variant_key'])
    assert site_keys <= set(targets.variant_key)
    pairs = read(source/'matched_pairs.tsv.gz')
    pairs = pairs.loc[pairs.target.isin(site_keys)].copy()
    assert not pairs.duplicated(['method','target','control']).any()
    wanted = set(targets.variant_key) | set(pairs.control)
    # Controls only for the entire footprint-selected universe, not selected P1 chains.
    parts = []
    for chunk in pd.read_csv(source/'sequence_qc.tsv.gz',sep='\t',keep_default_na=False,
                             dtype=str,chunksize=100000):
        parts.append(chunk.loc[chunk.variant_key.isin(wanted)])
    variants = pd.concat(parts,ignore_index=True).sort_values('variant_key').reset_index(drop=True)
    assert variants.variant_key.is_unique and set(variants.variant_key) == wanted
    assert variants.score_status.eq('scored').all()
    variants['pos0'] = variants.pos0.astype(int)
    identity = read(RUN/'base/motif_identity.tsv')
    pwms = load_pwms(PFMS, set(identity.motif_id))
    flank = max(50, max(map(len,pwms.values())))
    fasta = Fasta(str(FASTA),as_raw=True,sequence_always_upper=True,rebuild=False)
    sequences = []
    for row in variants.itertuples():
        seq = str(fasta[row.chrom][row.pos0-flank:row.pos0+flank+1])
        assert len(seq) == 2*flank+1 and not set(seq)-set('ACGT') and seq[flank] == row.ref
        sequences.append(seq)
    fasta.close()
    np.save(out/'sequences.npy',np.array(sequences))
    variants[['variant_key','chrom','pos0','ref','alt','locus_id','maf_bin','gc_bin','stratum']].to_csv(out/'variants.tsv.gz',sep='\t',index=False)
    targets.to_csv(out/'targets.tsv.gz',sep='\t',index=False)
    pairs.to_csv(out/'site_pairs.tsv.gz',sep='\t',index=False)
    selected.to_csv(out/'site_variant_cells.tsv.gz',sep='\t',index=False)
    for method, group in pairs.groupby('method'):
        assert set(group.target) <= set(targets.loc[targets.method.eq(method),'variant_key'])
    manifest = {str(p):sha(p) for p in [source/'targets.tsv.gz',source/'matched_pairs.tsv.gz',
                 source/'sequence_qc.tsv.gz',PREVIOUS/'ld'/trait/'variant_ld_qc.tsv',
                 PREVIOUS/'ld'/trait/'unit_membership.tsv',PFMS,OLD/'evidence/selected_trait_variant_cell.tsv.gz']}
    (out/'input_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    summary = dict(trait=trait,variants=len(variants),target_snvs=targets.variant_key.nunique(),
                   method_target_rows=len(targets),site_snvs=len(site_keys),matched_pairs=len(pairs),flank=flank,
                   status='prepared_reference_validated')
    (out/'COMPLETE.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary),flush=True)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['base']+list(TRAITS))
    args=p.parse_args()
    base() if args.stage=='base' else trait_cache(args.stage)
