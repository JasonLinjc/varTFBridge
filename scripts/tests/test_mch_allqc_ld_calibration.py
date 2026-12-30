#!/usr/bin/env python3
"""Synthetic LD closure, covariate and dominant-locus sensitivity checks."""

from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from prepare_mch_allqc_ld import locus_units,regions
from run_mch_allqc_calibration import build_groups,feature_balance,summarize
from collect_mch_allqc_calibration import bh
from calibrate_motif_spatial_null import Axis,shift_scores
from build_motif_ld_units import decode
from prepare_mch_allqc_enrichment import sha


class AllQcLdTests(unittest.TestCase):
    def test_long_range_edge_absorbs_intervening_locus(self):
        loci=pd.DataFrame(dict(locus_id=['a','b','c','d'],chrom=[1]*4,
                               start=[0,10,20,40],end=[8,18,28,48]))
        data=pd.DataFrame(dict(locus_id=['a','b','c','d'],
                               genome_unit_r2_0_1=['X','Y','X','Z']))
        data=data.rename(columns={'genome_unit_r2_0_1':'genome_unit_r2_0.1'})
        result=locus_units(loci,data,.1).set_index('locus_id')
        self.assertEqual(result.loc['a','unit_id'],result.loc['b','unit_id'])
        self.assertEqual(result.loc['a','unit_id'],result.loc['c','unit_id'])
        self.assertNotEqual(result.loc['c','unit_id'],result.loc['d','unit_id'])

    def test_decode_missing_is_not_reference(self):
        actual=decode(bytes([0b11100100]),4)
        np.testing.assert_allclose(actual,[2,np.nan,1,0],equal_nan=True)

    def test_half_open_regions(self):
        result=regions(pd.DataFrame(dict(locus_id=['MCHclump_chr1_1_10'],oversized=['False'])))
        self.assertEqual((result.start.iloc[0],result.end.iloc[0]),(0,10))

    def test_balance_fixed_thresholds(self):
        obs=np.array([1,20,4,10,12,0,0,0],dtype=float)
        ref=np.tile(obs,(10,1))
        info=feature_balance(obs,ref,np.array([.1,.1,.1]))
        self.assertEqual(info['background_balance_status'],'diagnostic_balance_pass')
        ref[:,2]=0
        self.assertEqual(feature_balance(obs,ref,np.ones(3)*.1)['background_balance_status'],
                         'covariate_or_count_balance_review')

    def test_dominant_locus_draws_are_removed_not_reselected(self):
        values=np.zeros((13,8))
        values[:,0]=[3,1,2,0,3,4,1,2,3,0,4,1,2]
        values[:,5]=[2,1,1,0,2,3,0,1,1,0,2,1,1]
        values[:,6]=values[:,5]
        values[:,7]=values[:,0]
        result=summarize(values,9,3,np.ones(3))
        remaining=values[0,0]-values[0,5]
        expected=(1+np.count_nonzero(values[1:10,0]-values[1:10,5]>=remaining-1e-12))/10
        self.assertEqual(result['p_remove_dominant_locus'],expected)
        self.assertEqual(result['after_remove_dominant_chromosome'],0)

    def test_joint_shift_keeps_true_zero_and_dominant_weights(self):
        x=np.array([0.,1.,4.])
        w=np.array([[.8,1,.8],[0,1,0],[.2,1,0]])
        actual=shift_scores(x,x,w,np.array([[0,2]]),8,np.arange(8)/8)
        self.assertEqual(actual[0,0],.8)
        self.assertEqual(actual[0,1],2)
        np.testing.assert_array_less(actual[:,2],actual[:,0]+1e-9)

    def test_complete_family_bh_including_noninformative(self):
        np.testing.assert_allclose(bh([.01,.04,1]),[.03,.06,1])

    def test_tiny_end_to_end_missing_and_zero_pip(self):
        import run_mch_allqc_calibration as runner

        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            prep,network=root/'prepared',root/'network'
            prep.mkdir()
            network.mkdir()
            def write(path,rows):
                pd.DataFrame(rows).to_csv(path,sep='\t',index=False)
            write(network/'programs.tsv',[dict(program_index=0,human_program_id='TEST',
                human_tf_symbols='TEST',motif_ids='MA0001.1',shard=0)])
            write(network/'modules.tsv',[dict(cell=c,human_program_id='TEST',base_edges=int(c=='K562'))
                for c in ['K562','GM12878','HepG2']])
            write(network/'program_tracks.tsv.gz',[dict(cell='K562',human_program_id='TEST',
                chrom='chr1',start=5,end=15)])
            bed=root/'dnase.bed'
            bed.write_text('chr1\t0\t100\n')
            (network/'dnase_receipt.json').write_text(__import__('json').dumps(dict(files=[
                dict(cell=c,path=str(bed),sha256=sha(bed)) for c in ['K562','GM12878','HepG2']])))
            loci=['MCHclump_chr1_1_20','MCHclump_chr1_31_50','MCHclump_chr1_61_90']
            data=[]
            for i,(point,alt) in enumerate([(11,'G'),(36,'C'),(71,'T')]):
                data.append(dict(variant_key=f'1:{point}:A>{alt}',hg38_chrom='1',hg38_pos=point,
                    ref='A',alt=alt,maf=.1*(i+1),gc51=.4,oversized=i==2,locus_id=loci[i],
                    chromosome_unit='MCH_chr1',FINEMAP_qc_eligible=i<2,
                    FINEMAP_eligible_pip=[.8,0,np.nan][i],GCTB_qc_eligible=i>0,
                    GCTB_eligible_pip=[np.nan,.4,.1][i],
                    **{c+'_accessible':True for c in ['K562','GM12878','HepG2']},
                    **{'locus_unit_r2_'+str(t):f'unit{i}_{t}' for t in [.1,.2]}))
            write(prep/'accessible_variants.tsv.gz',data)
            np.save(prep/'sequences.npy',np.array(['A'*101]*3))
            write(prep/'regions.tsv',[dict(locus_id=loci[i],chrom=1,start=a,end=b,oversized=i==2)
                for i,(a,b) in enumerate([(0,20),(30,50),(60,90)])])
            write(prep/'unit_membership.tsv',[dict(locus_id=loci[i],threshold=t,
                unit_id=f'unit{i}_{t}') for t in [.1,.2] for i in range(3)])
            pfm=root/'test.pfm'
            pfm.write_text('>MA0001.1 TEST\nA [10 8 10]\nC [1 1 1]\nG [1 1 1]\nT [1 1 1]\n')
            with patch.object(runner,'NETWORK',network),patch.object(runner,'PFMS',pfm), \
                    patch.object(runner,'verify_checkpoint',return_value={}), \
                    patch.object(runner,'signature',return_value={}):
                runner.main(SimpleNamespace(run=root,shard=0,limit=0))
            record=__import__('json').loads((root/'shards/p0000/COMPLETE.json').read_text())
            output=pd.read_csv(root/'shards/p0000'/record['attempt']/'tests.tsv',sep='\t')
            self.assertEqual(len(output),24)
            gene=output[(output.method=='FINEMAP')&(output.region_class=='ordinary')&
                        (output.endpoint=='genetic_support')]
            np.testing.assert_allclose(gene.observed,.8)
            np.testing.assert_allclose(gene.after_remove_dominant_locus,0)
            self.assertTrue(gene.eligible_pool_snvs.eq(2).all())
            missing=output[(output.method=='FINEMAP')&(output.region_class=='oversized')]
            self.assertTrue(missing.eligible_pool_snvs.eq(0).all())
            self.assertTrue(missing.calibration_status.eq('no_eligible_method_snvs_not_observed_zero').all())


if __name__=='__main__':
    unittest.main()
