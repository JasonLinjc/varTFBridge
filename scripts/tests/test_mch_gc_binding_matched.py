#!/usr/bin/env python3
"""Synthetic checks of joint matching, whole-unit rotations and rematching."""

import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from run_mch_gc_binding_matched import (
    cyclic_period, joint_strata, rotated_unit, rotation_table, support_totals,
)
from prepare_mch_allqc_enrichment import sha


class MatchedTests(unittest.TestCase):
    def test_fft_matches_every_scalar_shift(self):
        rng=np.random.default_rng(3)
        for n in [2,3,7,8,13]:
            labels=(rng.random(n)>.4).astype(float)
            weights=rng.normal(size=(n,8))
            actual=rotation_table(labels,weights)
            expected=np.array([np.roll(labels,k)@weights for k in range(n)])
            np.testing.assert_allclose(actual,expected,atol=1e-10)

    def test_exact_joint_bins_and_profile_identity(self):
        gc=np.array([20,21,22,20])/51
        code=joint_strata(gc,np.array([.601,.619,.601,.601]),np.array([.11]*4),
                          np.array(['A','A','A','B']),'strict')
        self.assertEqual(code[0],code[1])
        self.assertNotEqual(code[0],code[2])
        self.assertNotEqual(code[0],code[3])

    def test_shared_fraction_not_independent_snp_sampling(self):
        labels=np.array([1,0,1,0,0],dtype=float)
        codes=np.array([0,0,1,1,1])
        w=np.zeros((5,8));w[:,0]=[.8,.1,.6,.2,.3];w[:,1]=1
        fractions=np.array([0,.2,.51,.8])
        actual,info,_=rotated_unit(np.arange(5),codes,labels,w,fractions)
        expected=[]
        for f in fractions:
            selected=np.r_[np.roll(labels[:2],int(f*2)),np.roll(labels[2:],int(f*3))]
            expected.append(selected@w)
        np.testing.assert_allclose(actual,expected,atol=1e-10)
        np.testing.assert_allclose(actual[:,1],2)
        self.assertEqual(info['movable_target_snvs'],2)

    def test_singletons_and_all_target_bins_retained(self):
        h=np.array([1,1,1,0],dtype=float)
        w=np.zeros((4,8));w[:,0]=[.4,.3,.2,.1];w[:,1]=1
        actual,info,_=rotated_unit(np.arange(4),np.array([0,1,1,2]),h,w,np.arange(10)/10)
        np.testing.assert_allclose(actual[:,0],.9)
        self.assertEqual(info['movable_target_snvs'],0)
        self.assertAlmostEqual(info['frozen_observed_mass'],.9)
        self.assertEqual(cyclic_period(np.array([1,0,1,0])),2)
        self.assertEqual(support_totals([info],.9)['movable_target_fraction'],0)

    def test_missing_covariate_is_not_zero(self):
        with self.assertRaises(ValueError):
            joint_strata(np.array([np.nan]),np.array([.6]),np.array([.1]),np.array(['A']),'strict')

    def test_end_to_end_observed_zero_and_missing_method(self):
        import run_mch_gc_binding_matched as runner
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);old=root/'old';net=root/'network';run=root/'new'
            prep=old/'prepared';source=old/'shards/p0000/source'
            prep.mkdir(parents=True);source.mkdir(parents=True);net.mkdir()
            def write(path,rows):
                pd.DataFrame(rows).to_csv(path,sep='\t',index=False)
            write(net/'programs.tsv',[dict(program_index=0,human_program_id='TEST',
                human_tf_symbols='TEST',motif_ids='MA0001.1',shard=0)])
            write(net/'modules.tsv',[dict(cell=c,human_program_id='TEST',base_edges=int(c=='K562'))
                for c in ['K562','GM12878','HepG2']])
            write(net/'program_tracks.tsv.gz',[dict(cell='K562',human_program_id='TEST',
                chrom='chr1',start=5,end=15)])
            bed=root/'dnase.bed';bed.write_text('chr1\t0\t100\n')
            (net/'dnase_receipt.json').write_text(json.dumps(dict(files=[
                dict(cell=c,path=str(bed),sha256=sha(bed)) for c in ['K562','GM12878','HepG2']])))
            ids=['MCHclump_chr1_1_20','MCHclump_chr1_31_50','MCHclump_chr1_61_90']
            rows=[]
            for i,(pos,alt) in enumerate([(11,'G'),(36,'C'),(71,'T')]):
                rows.append(dict(variant_key=f'1:{pos}:A>{alt}',hg38_chrom='1',hg38_pos=pos,
                    ref='A',alt=alt,maf=.11+.001*i,gc51=20/51,oversized=i==2,locus_id=ids[i],
                    chromosome_unit='MCH_chr1',FINEMAP_qc_eligible=i<2,
                    FINEMAP_eligible_pip=[.8,0,np.nan][i],GCTB_qc_eligible=i>0,
                    GCTB_eligible_pip=[np.nan,.4,.1][i],
                    **{c+'_accessible':True for c in ['K562','GM12878','HepG2']},
                    **{'locus_unit_r2_'+str(t):f'unit{i}_{t}' for t in [.1,.2]}))
            write(prep/'accessible_variants.tsv.gz',rows)
            write(prep/'regions.tsv',[dict(locus_id=ids[i],chrom=1,start=a,end=b,oversized=i==2)
                for i,(a,b) in enumerate([(0,20),(30,50),(60,90)])])
            write(prep/'unit_membership.tsv',[dict(locus_id=ids[i],threshold=t,unit_id=f'unit{i}_{t}')
                for t in [.1,.2] for i in range(3)])
            write(source/'program_scores.tsv.gz',[dict(variant_key=r['variant_key'],
                selected_motif_id='MA0001.1',modulation=.5,center_offset=0,binding_fraction=.601)
                for r in rows])
            comparisons=[]
            for size in ['ordinary','oversized']:
                for strategy in ['chromosome','ld_r2_0.1','ld_r2_0.2']:
                    for method in ['FINEMAP','GCTB']:
                        for endpoint in ['genetic_support','motif_perturbation']:
                            obs=.8 if method=='FINEMAP' and size=='ordinary' else 0
                            comparisons.append(dict(cell='K562',method=method,region_class=size,
                                strategy=strategy,endpoint=endpoint,observed=obs*(.5 if endpoint=='motif_perturbation' else 1),
                                eligible_pool_snvs=(2 if method=='FINEMAP' else 1) if size=='ordinary' else int(method=='GCTB'),
                                p_raw_conditional=.1,p_remove_dominant_locus=1,technical_diagnostics_pass=False))
            write(source/'tests.tsv',comparisons)
            (source.parent/'COMPLETE.json').write_text('{}')
            args=SimpleNamespace(run=run,shard=None,programs=[0],k562_only=False)
            with patch.object(runner,'OLD',old),patch.object(runner,'NETWORK',net), \
                patch.object(runner,'verify_checkpoint',return_value={}), \
                patch.object(runner,'source_program',return_value=(source,{})), \
                patch.object(runner,'input_signature',return_value={}):
                runner.main(args)
            record=json.loads((run/'shards/p0000/COMPLETE.json').read_text())
            output=pd.read_csv(run/'shards/p0000'/record['attempt']/'matched_tests.tsv',sep='\t')
            self.assertEqual(len(output),48)
            gene=output[(output.method=='FINEMAP')&(output.region_class=='ordinary')&
                (output.strategy=='chromosome')&(output.endpoint=='genetic_support')]
            np.testing.assert_allclose(gene.observed,.8)
            self.assertTrue(gene.movable_target_fraction.eq(1).all())
            np.testing.assert_allclose(gene.rematched_remaining_observed,0,atol=1e-10)
            self.assertTrue(gene.eligible_pool_snvs.eq(2).all())
            no_data=output[(output.method=='FINEMAP')&(output.region_class=='oversized')]
            self.assertTrue(no_data.calibration_status.eq('no_eligible_method_snvs_not_observed_zero').all())
            self.assertTrue(output.joint_bin_histogram_fixed.all())


if __name__=='__main__':
    unittest.main()
