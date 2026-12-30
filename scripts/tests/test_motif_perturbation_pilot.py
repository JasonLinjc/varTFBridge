"""Small scientific correctness tests for allele-scoring pilot."""
import sys
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from run_motif_perturbation_pilot import (
    COLS, Intervals, mutation, reverse_complement, score_batch, score_scalar,
    select_variants,
)


class ScoringTests(unittest.TestCase):
    def setUp(self):
        self.pwm = np.log2(np.array([
            [.85, .05, .05, .05], [.05, .8, .1, .05], [.05, .05, .85, .05],
            [.1, .05, .05, .8], [.65, .15, .1, .1],
        ]) / .25)

    def test_independent_scalar(self):
        rng = np.random.default_rng(81)
        seqs = ["".join(rng.choice(list("ACGT"), 15)) for _ in range(100)]
        alts = [rng.choice([b for b in "ACGT" if b != s[7]]) for s in seqs]
        scores = score_batch(seqs, alts, self.pwm)
        for i, (seq, alt) in enumerate(zip(seqs, alts)):
            np.testing.assert_allclose(scores[i], score_scalar(seq, alt, self.pwm), atol=1e-10)
            reverse = score_batch([reverse_complement(seq)], [reverse_complement(alt)], self.pwm)[0]
            np.testing.assert_allclose(scores[i, :4], reverse[:4], atol=1e-10)
            changed = seq[:7] + alt + seq[8:]
            swap = score_batch([changed], [seq[7]], self.pwm)[0]
            np.testing.assert_allclose(scores[i, 2:4], -swap[2:4], atol=1e-10)
        self.assertTrue((np.abs(scores[:, 3]) <= 1 + 1e-10).all())

    def test_allele_swap(self):
        seq, alt = "TTTTTACATATTTTT", "G"
        a = score_batch([seq], [alt], self.pwm)[0]
        changed = seq[:7] + alt + seq[8:]
        b = score_batch([changed], [seq[7]], self.pwm)[0]
        np.testing.assert_allclose(a[:2], b[:2][::-1], atol=1e-10)
        np.testing.assert_allclose(a[2:4], -b[2:4], atol=1e-10)

    def test_reverse_complement(self):
        seq, alt = "TTTTTACATATTTTT", "G"
        a = score_batch([seq], [alt], self.pwm)[0]
        b = score_batch([reverse_complement(seq)], [reverse_complement(alt)], self.pwm)[0]
        np.testing.assert_allclose(a[:4], b[:4], atol=1e-10)

    def test_gain_without_reference_hit(self):
        # One-position motif: low reference score, high alternative score.
        pwm = np.log2(np.array([[.01, .01, .97, .01]]) / .25)
        score = score_batch(["AAAAA"], ["G"], pwm)[0]
        self.assertLess(score[0], 0)
        self.assertGreater(score[1], 0)
        self.assertGreater(score[3], 0)

    def test_indel_rejected(self):
        with self.assertRaises(AssertionError):
            score_batch(["TTTTTACATATTTTT"], ["GA"], self.pwm)

    def test_half_open_intervals_and_union(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "a.bed"
            path.write_text("Chrom\tStart\tEnd\nchr1\t10\t15\nchr1\t14\t20\n")
            intervals = Intervals([path])
            self.assertEqual(intervals.bases, 10)
            self.assertEqual(intervals.contains("chr1", [9, 10, 19.5, 20]).tolist(),
                             [False, True, True, False])
            self.assertFalse(intervals.contains("chr2", [10])[0])

    def test_strand_equivalent_substitution(self):
        self.assertEqual(mutation("A", "G"), mutation("T", "C"))
        self.assertNotEqual(mutation("A", "G"), mutation("G", "A"))

    def test_method_qc_and_control_selection(self):
        def row(pos, pip, **updates):
            r = {c: "False" for c in COLS}
            r.update(variant_key=f"1:{pos}:A>G", rsid=f"rs{pos}", locus_id="L1",
                     ref="A", alt="G", hg38_chrom="1", hg38_pos=str(pos), maf=".12",
                     finemap_pip=str(pip), gctb_PIP=str(pip), gwas_beta_alt=".1",
                     reference_status="reference_validated_normalized",
                     gctb_match_status="exact_hg38_allele_pair")
            r.update(updates)
            return r
        rows = [row(100, .5), row(101, .6, low_ld_mac_lt20="True"),
                row(102, .6, oversized="True"), row(103, .6, gctb_rhat_flag="True"),
                row(104, .6, alt="AG", variant_key="1:104:A>AG"),
                row(105, .6, gctb_PIP="", gctb_match_status="not_matched_not_zero")]
        rows += [row(p, .001) for p in range(200, 250)]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "input.tsv.gz"
            pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
            targets, controls, counts = select_variants(path, set(), root)
            finemap = set(targets.loc[targets.method.eq("FINEMAP"), "rsid"])
            gctb = set(targets.loc[targets.method.eq("GCTB"), "rsid"])
            self.assertEqual(finemap, {"rs100", "rs103", "rs105"})
            self.assertEqual(gctb, {"rs100"})
            self.assertEqual(len(controls), 64)
            self.assertEqual(counts["unscored_indels"], 2)
            self.assertTrue(controls.pip.lt(.01).all())


if __name__ == "__main__":
    unittest.main()
