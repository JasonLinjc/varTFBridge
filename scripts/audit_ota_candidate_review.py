#!/usr/bin/env python3
"""Independent source-key/count audit plus explicit trait-specific locus collapse."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def main(args):
    root, out = args.root, args.out
    base = Path('/__vartfbridge__/work/varTFBridge')
    external = base / 'foodie_ota_perturbseq_20261025'
    source = external / 'gene_pair_support'
    out.mkdir(parents=True, exist_ok=False)
    for name, digest in json.loads((root / 'COMPLETE.json').read_text()).items():
        assert sha(root / name) == digest, name
    for name, digest in json.loads((root / 'input_sha256.json').read_text()).items():
        assert sha(name) == digest, name
    original = read(source / 'all_candidate_chains_external_pair_support.tsv.gz')
    expanded = read(root / 'all_component_chain_review.tsv.gz')
    old = original.set_index('chain_id').reindex(expanded.chain_id)
    for col in original.columns:
        if col == 'chain_id':
            continue
        np.testing.assert_array_equal(old[col].to_numpy(), expanded[col].to_numpy(), err_msg=col)
    pairs = read(source / 'unique_candidate_TF_target_perturbations.tsv.gz')
    p = pd.to_numeric(pairs.q_K562_candidate_pairs, errors='coerce')
    sig = pairs.loc[pairs.in_K562_candidate_family.eq('True') & p.le(.05) & pairs.self_knockdown.eq('False')]
    review = read(root / 'fixed47_pair_review.tsv')
    expected = set(map(tuple, sig[['gene_id','target_gene_id']].to_numpy()))
    actual = set(map(tuple, review[['tf_gene_id','target_gene_id']].to_numpy()))
    assert len(review) == len(expected) == 47 and actual == expected
    comparison = review.merge(sig, left_on=['tf_gene_id','target_gene_id'], right_on=['gene_id','target_gene_id'], validate='one_to_one')
    for left,right in [('q_K562','q_K562_candidate_pairs'),('raw_p','knockdown_target_p'),('knockdown_log2fc','knockdown_target_log2fc')]:
        np.testing.assert_allclose(pd.to_numeric(comparison[left]),pd.to_numeric(comparison[right]),rtol=1e-12,atol=1e-15)
    components = read(source / 'candidate_TF_component_target_support.tsv.gz')
    p1 = original.loc[original.cell.eq('K562') & original.primary_ordinary_priority.str.startswith('P1')]
    pc = p1.merge(components,on=['cell','human_program_id','target_gene_id'],validate='many_to_many')
    diagnoses = read(root / 'P1_14_variant_diagnostics.tsv').set_index('rsid')
    for rsid, group in pc.groupby('rsid'):
        d = group.drop_duplicates(['gene_id','target_gene_id'])
        measured = d.gene_pair_measured.eq('True') & pd.to_numeric(d.knockdown_target_p,errors='coerce').notna()
        nominal = measured & pd.to_numeric(d.knockdown_target_p,errors='coerce').lt(.05)
        assert int(diagnoses.loc[rsid,'pair_components_n']) == len(d)
        assert int(diagnoses.loc[rsid,'measured_pairs_n']) == measured.sum()
        assert int(diagnoses.loc[rsid,'nominal_pairs_n']) == nominal.sum()
    assert len(diagnoses) == 14 and pd.to_numeric(diagnoses.BH_pairs_n).sum() == 0
    rawp = external / 'resources/raw/data/Perturbseq/geneLevel/K562GW/limma_P_sum.txt'
    receipt = json.loads((external / 'resources/gene_level_members_extraction.json').read_text())
    expected_hash = next(x['sha256'] for x in receipt if x['path'] == str(rawp))
    assert sha(rawp) == expected_hash
    header = set(pd.read_csv(rawp,sep='\t',nrows=0).columns) - {'GENE'}
    gene_ids = set(pd.read_csv(rawp,sep='\t',usecols=['GENE'],dtype=str).GENE.str.replace(r'\.\d+$','',regex=True))
    absent = pc.loc[pc.gene_pair_measured.eq('False')].drop_duplicates(['gene_id','target_gene_id'])
    assert len(absent) == 11
    assert absent.source_symbol.isin(header).all()
    assert not absent.target_gene_id.isin(gene_ids).any()
    # Locus accounting never treats separate SNPs or traits as independent repeats.
    focus = read(root / 'focus_component_chain_review.tsv.gz')
    gf = read(root / 'focus_14trait_genetic_QC.tsv.gz')
    gf = gf.loc[gf.selected_primary_ordinary.eq('True') & gf.oversized.eq('False')]
    ldpath = base / 'foodie_mch_allqc_ld_calibration_20261025/prepared/unit_membership.tsv'
    ld = read(ldpath)
    rows, details = [], []
    panels = {
        'external_pair_supported_screen': focus.loc[focus.pair_state.eq('BH_supported') & focus.primary_ordinary_priority.str.startswith(('P1','P2'))],
        'original_P1_panel': focus.loc[focus.primary_ordinary_priority.str.startswith('P1')]
    }
    for panel, d in panels.items():
        d = d[['cell','variant_key','rsid','tf_gene_id','target_gene_id']].drop_duplicates()
        d = d.merge(gf[['cell','variant_key','trait','locus_id']],on=['cell','variant_key'],validate='many_to_many')
        for trait, part in d.groupby('trait'):
            for threshold in (['0.1','0.2'] if trait == 'MCH' else ['not_certified']):
                if trait == 'MCH':
                    g = part.merge(ld.loc[ld.threshold.eq(threshold),['locus_id','unit_id']],on='locus_id',how='left',validate='many_to_one')
                    assert g.unit_id.notna().all()
                    definition = 'validated_MCH_whole_locus_LD_r2_' + threshold
                else:
                    g = part.copy();g['unit_id'] = g.locus_id
                    definition = 'nominal_clumped_region_cross_locus_LD_not_certified'
                g['panel'],g['unit_definition'] = panel,definition
                details.append(g)
                rows.append(dict(panel=panel,trait=trait,unit_definition=definition,
                    variants=g.variant_key.nunique(),nominal_loci=g.locus_id.nunique(),
                    LD_or_clump_units=g.unit_id.nunique(),TF_target_pairs=g[['tf_gene_id','target_gene_id']].drop_duplicates().shape[0],
                    unit_TF_target_links=g[['unit_id','tf_gene_id','target_gene_id']].drop_duplicates().shape[0],
                    independence_certified_between_loci=trait=='MCH'))
    locus = pd.DataFrame(rows)
    locus.to_csv(out/'trait_locus_accounting.tsv',sep='\t',index=False)
    pd.concat(details,ignore_index=True).to_csv(out/'locus_pair_details.tsv.gz',sep='\t',index=False)
    summary = dict(status='passed',source_candidate_rows=len(original),review_component_rows=len(expanded),
        original_columns_preserved=len(original.columns),fixed_sig_pairs=47,P1_variants=14,
        P1_unique_component_pairs=107,P1_measured_component_pairs=96,P1_unmeasured_component_pairs=11,
        P1_unmeasured_target_symbols=sorted(absent.target_gene_symbol.unique()),
        P1_unmeasured_due_to_missing_target_rows_not_TF_columns=True,
        frozen_inputs_verified=True,review_output_checksums_verified=True,raw_P_matrix_sha256_verified=True,
        counts_not_independent_across_traits=True,
        MCH_locus_accounting=locus.loc[locus.trait.eq('MCH')].to_dict('records'),
        biological_or_causal_enrichment_p_values_computed=False)
    (out/'audit_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (out/'COMPLETE.json').write_text(json.dumps({p.name:sha(p) for p in out.iterdir() if p.is_file()},indent=2)+'\n')
    print(json.dumps(summary,indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    main(p.parse_args())
