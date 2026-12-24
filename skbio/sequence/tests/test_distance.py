# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from unittest import TestCase, main
from itertools import product

import numpy as np
import numpy.testing as npt

from skbio.sequence import Sequence, GrammaredSequence, DNA, RNA, Protein
from skbio.util import classproperty, overrides

from skbio.sequence.distance import (
    _metric_specs, _char_hash, _char_freqs, _check_freqs, hamming, pdist,
    kmer_distance, jc69, jc69_correct, f81, k2p, f84, tn93, logdet, paralin
)


class TestMetricSpecs(TestCase):
    def test_is_metric(self):
        """Test if the wrapped function is marked as a metric."""

        def metric1(seq1, seq2):
            return 1

        self.assertFalse(hasattr(metric1, "_is_metric"))

        @_metric_specs()
        def metric2(seq1, seq2):
            return 1

        self.assertTrue(hasattr(metric2, "_is_metric"))
        self.assertTrue(metric2._is_metric)

    def test_instance(self):
        """Test if input sequences are of matching Sequence objects."""

        @_metric_specs()
        def metric1(seq1, seq2):
            return 1

        seq1, seq2 = DNA("ACGT"), DNA("AGTC")
        self.assertEqual(metric1(seq1, seq2), 1)

        seq1, seq2 = Sequence("Hello"), Sequence("There")
        self.assertEqual(metric1(seq1, seq2), 1)

        seq1, seq2 = "Hello", "There"
        with self.assertRaises(TypeError) as cm:
            metric1(seq1, seq2)
        msg = "Sequences must be skbio.sequence.Sequence instances, not 'str'."
        self.assertEqual(str(cm.exception), msg)

        seq1, seq2 = DNA("ACGT"), Protein("MKVS")
        with self.assertRaises(TypeError) as cm:
            metric1(seq1, seq2)
        msg = "Sequences must have matching type. 'DNA' does not match 'Protein'."
        self.assertEqual(str(cm.exception), msg)

    def test_seqtype(self):
        """Test if input sequences are of expected sequence types."""

        @_metric_specs(seqtype=Protein)
        def metric1(seq1, seq2):
            return 1

        self.assertIs(metric1._seqtype, Protein)
        self.assertEqual(metric1(Protein("MVR"), Protein("TPD")), 1)

        with self.assertRaises(TypeError) as cm:
            metric1("GGC", "CAT")
        msg = "Sequences must be skbio.sequence.Sequence instances, not 'str'."
        self.assertEqual(str(cm.exception), msg)

        with self.assertRaises(TypeError) as cm:
            metric1(Protein("MVR"), DNA("CAT"))
        msg = "Sequences must have matching type. 'Protein' does not match 'DNA'."
        self.assertEqual(str(cm.exception), msg)

        with self.assertRaises(TypeError) as cm:
            metric1(DNA("GGC"), DNA("CAT"))
        msg = "'metric1' is compatible with 'Protein' sequences, not 'DNA'."
        self.assertEqual(str(cm.exception), msg)

        @_metric_specs(seqtype=(DNA, RNA))
        def metric2(seq1, seq2):
            return 1

        self.assertTupleEqual(metric2._seqtype, (DNA, RNA))
        self.assertEqual(metric2(RNA("AUCG"), RNA("UAAC")), 1)

        with self.assertRaises(TypeError) as cm:
            metric2(Protein("MVR"), Protein("TPD"))
        msg = "'metric2' is compatible with ('DNA', 'RNA') sequences, not 'Protein'."
        self.assertEqual(str(cm.exception), msg)

        @_metric_specs(seqtype=GrammaredSequence)
        def metric3(seq1, seq2):
            return 1

        class CustomSequence(GrammaredSequence):
            @classproperty
            @overrides(GrammaredSequence)
            def gap_chars(cls):
                return set('^')

            @classproperty
            @overrides(GrammaredSequence)
            def definite_chars(cls):
                return set('WXYZ')

        self.assertEqual(metric3(DNA("GGC"), DNA("CAT")), 1)
        self.assertEqual(metric3(RNA("AUCG"), RNA("UAAC")), 1)
        self.assertEqual(metric3(Protein("MVR"), Protein("TPD")), 1)
        self.assertEqual(metric3(CustomSequence("XXY"), CustomSequence("WWZ")), 1)

        with self.assertRaises(TypeError) as cm:
            metric3(Sequence("hello"), Sequence("there"))
        msg = ("'metric3' is compatible with 'GrammaredSequence' sequences, not "
               "'Sequence'.")
        self.assertEqual(str(cm.exception), msg)

    def test_char_hash(self):
        """Hash table of valid characters."""
        # Note: A more intuitive test of this function is in skbio.alignment.distance.
        # DNA sequence
        obs = _char_hash(None, DNA)
        self.assertIsNone(obs)

        obs = _char_hash("ACGT", DNA)
        exp = np.zeros(128, dtype=bool)
        exp[[65, 67, 71, 84]] = True
        npt.assert_array_equal(obs, exp)

        obs = _char_hash("definite", DNA)
        npt.assert_array_equal(obs, exp)

        obs = _char_hash("canonical", DNA)
        npt.assert_array_equal(obs, exp)

        obs = _char_hash("ACGTN", DNA)
        exp[78] = True
        npt.assert_array_equal(obs, exp)

        obs = _char_hash("nongap", DNA)
        exp[sorted(map(ord, DNA.degenerate_chars))] = True
        npt.assert_array_equal(obs, exp)

        # RNA sequence
        obs = _char_hash("definite", RNA)
        exp = np.zeros(128, dtype=bool)
        exp[[65, 67, 71, 85]] = True
        npt.assert_array_equal(obs, exp)

        # protein sequence
        obs = _char_hash("definite", Protein)
        exp = np.zeros(128, dtype=bool)
        exp[sorted(map(ord, Protein.definite_chars))] = True
        npt.assert_array_equal(obs, exp)

        obs = _char_hash("canonical", Protein)
        exp[sorted(map(ord, Protein.noncanonical_chars))] = False
        npt.assert_array_equal(obs, exp)

        obs = _char_hash("ABCD", Protein)
        exp = np.zeros(128, dtype=bool)
        exp[65:69] = True
        npt.assert_array_equal(obs, exp)

    def test_char_freqs(self):
        # DNA characters
        valid = _char_hash("definite", DNA)

        # one 1D array
        seq1 = DNA("CGATCATCTA")
        obs = _char_freqs(seq1._bytes, valid)
        exp = np.array([.3, .3, .1, .3])
        npt.assert_array_equal(obs, exp)

        # two 1D arrays
        seq2 = DNA("CTGGCACCGA")
        obs = _char_freqs((seq1._bytes, seq2._bytes), valid)
        exp = np.array([.25, .35, .2, .2])
        npt.assert_array_equal(obs, exp)

        # 2D array
        seqs = np.vstack((seq1._bytes, seq2._bytes))
        obs = _char_freqs(seqs, valid)
        exp = np.array([.25, .35, .2, .2])
        npt.assert_array_equal(obs, exp)

        # all ASCII codes
        obs = _char_freqs(seqs)
        self.assertTupleEqual(obs.shape, (128,))
        self.assertEqual(obs[65], .25)
        self.assertEqual(obs[67], .35)
        self.assertEqual(obs[71], .2)
        self.assertEqual(obs[84], .2)

        # with gaps
        seq3 = DNA("CGATC---ATCTA")
        obs = _char_freqs(seq3._bytes, valid)
        exp = np.array([.3, .3, .1, .3])
        npt.assert_array_equal(obs, exp)

        # RNA characters
        valid = _char_hash("definite", RNA)
        seq4 = RNA("CGAUCAUCUA")
        obs = _char_freqs(seq4._bytes, valid)
        exp = np.array([.3, .3, .1, .3])
        npt.assert_array_equal(obs, exp)

        # empty sequence
        seq5 = RNA("")
        obs = _char_freqs(seq5._bytes, valid)
        exp = np.full(4, np.nan)
        npt.assert_array_equal(obs, exp)

    def test_check_freqs(self):
        """Valudate character frequencies."""
        obs = _check_freqs([0.1, 0.2, 0.3, 0.4])
        self.assertIsInstance(obs, np.ndarray)
        npt.assert_array_equal(obs, np.array([0.1, 0.2, 0.3, 0.4]))

        with self.assertRaises(ValueError) as cm:
            _check_freqs([0.2, 0.3, 0.5, 0.8])
        msg = "Character frequencies must sum to 1.0."
        self.assertEqual(str(cm.exception), msg)

        with self.assertRaises(ValueError) as cm:
            _check_freqs([-0.5, 0.3, 0.5, 0.7])
        msg = "Character frequencies must all be non-negative."
        self.assertEqual(str(cm.exception), msg)

        obs = _check_freqs([0.0, 0.3, 0.7])
        self.assertIsInstance(obs, np.ndarray)
        with self.assertRaises(ValueError) as cm:
            _check_freqs([0.0, 0.3, 0.7], nonzero=True)
        msg = "Character frequencies must all be positive."
        self.assertEqual(str(cm.exception), msg)

    def test_equal(self):
        """Test if input sequences are of equal length."""
        seq1, seq2 = DNA("ACGT"), DNA("GATGC")

        @_metric_specs()
        def metric1(seq1, seq2):
            return 1.0

        self.assertFalse(metric1._equal)
        self.assertEqual(metric1(seq1, seq2), 1)

        @_metric_specs(equal=True)
        def metric2(seq1, seq2):
            return 1.0

        self.assertTrue(metric2._equal)
        with self.assertRaises(ValueError) as cm:
            metric2(seq1, seq2)
        msg = ("'metric2' can only be calculated between equal-length sequences. "
               "4 != 5.")
        self.assertEqual(str(cm.exception), msg)

        # empty sequences
        obs = metric2(DNA(""), DNA(""))
        self.assertTrue(np.isnan(obs))

        @_metric_specs(equal=True, alphabet="nongap")
        def metric3(seq1, seq2):
            return 1.0

        # empty sequences after trimming
        obs = metric3(DNA("AAA---"), DNA("---TTT"))
        self.assertTrue(np.isnan(obs))

    def test_alphabet(self):
        """Filter input sequences by a given alphabet."""
        seq1, seq2 = Sequence("X.,123Y"), Sequence("?'ZmYY0")

        @_metric_specs()
        def metric1(seq1, seq2):
            return len(seq1) * len(seq2)

        self.assertIsNone(metric1._alphabet)
        self.assertEqual(metric1(seq1, seq2), 49)

        @_metric_specs(alphabet="XYZ")
        def metric2(seq1, seq2):
            return len(seq1) * len(seq2)

        self.assertEqual(metric2._alphabet, "XYZ")
        self.assertEqual(metric2(seq1, seq2), 6)

        # DNA sequences with gaps and degenerate characters ("N" and "R")
        seq1, seq2 = DNA("ACCR--GT"), DNA("A-CGCANT")

        @_metric_specs(seqtype=(DNA, RNA), alphabet="nongap")
        def metric3(seq1, seq2):
            return len(seq1) * len(seq2)

        self.assertEqual(metric3(seq1, seq2), 42)

        @_metric_specs(seqtype=(DNA, RNA), equal=True, alphabet="nongap")
        def metric4(seq1, seq2):
            return len(seq1) * len(seq2)

        self.assertEqual(metric4(seq1, seq2), 25)

        @_metric_specs(seqtype=(DNA, RNA), equal=True, alphabet="definite")
        def metric5(seq1, seq2):
            return len(seq1) * len(seq2)

        self.assertEqual(metric5(seq1, seq2), 9)

        # protein sequences with degenerate ("X") and non-canonical characters ("O")
        seq1, seq2 = Protein("MNXSQ"), Protein("MKPWO")

        @_metric_specs(seqtype=Protein, equal=True, alphabet="definite")
        def metric6(seq1, seq2):
            return len(seq1) * len(seq2)

        self.assertEqual(metric6(seq1, seq2), 16)

        @_metric_specs(seqtype=Protein, equal=True, alphabet="canonical")
        def metric7(seq1, seq2):
            return len(seq1) * len(seq2)

        self.assertEqual(metric7(seq1, seq2), 9)

        # alphabet only works with grammared sequence
        @_metric_specs(alphabet="nongap")
        def metric8(seq1, seq2):
            return len(seq1) * len(seq2)

        self.assertRaises(AttributeError, metric8, Sequence("X"), Sequence("Y"))


class TestHamming(TestCase):

    def test_length_mismatch(self):
        seq1 = Sequence('ABC')
        seq2 = Sequence('ABCD')
        with self.assertRaisesRegex(ValueError, "equal-length sequences. 3 != 4."):
            hamming(seq1, seq2)

    def test_return_type(self):
        seq1 = Sequence('ABC')
        seq2 = Sequence('ABC')
        obs = hamming(seq1, seq2)
        self.assertIsInstance(obs, float)
        self.assertEqual(obs, 0.0)

    def test_minimum_distance(self):
        seq1 = Sequence('ABC')
        seq2 = Sequence('ABC')
        obs = hamming(seq1, seq2)
        self.assertEqual(obs, 0.0)

    def test_mid_range_distance(self):
        seq1 = Sequence("abcdefgh")
        seq2 = Sequence("1b23ef45")
        obs = hamming(seq1, seq2)
        self.assertEqual(obs, 5.0/8.0)

    def test_maximum_distance(self):
        seq1 = Sequence('ABC')
        seq2 = Sequence('CAB')
        obs = hamming(seq1, seq2)
        self.assertEqual(obs, 1.0)

    def test_empty_sequences(self):
        seq1 = Sequence('')
        seq2 = Sequence('')
        obs = hamming(seq1, seq2)
        self.assertTrue(np.isnan(obs))

    def test_single_characters(self):
        seq1 = Sequence('a')
        seq2 = Sequence('b')
        self.assertEqual(hamming(seq1, seq1), 0.0)
        self.assertEqual(hamming(seq1, seq2), 1.0)

    def test_sequence_subclass(self):
        seq1 = DNA('ACG-T')
        seq2 = DNA('ACCTT')
        obs = hamming(seq1, seq2)
        self.assertEqual(obs, 2.0/5.0)

    def test_sequences_with_metadata(self):
        # test for #1254
        seqs1 = [
            Sequence("ACGT"),
            Sequence("ACGT", metadata={'id': 'abc'}),
            Sequence("ACGT", positional_metadata={'qual': range(4)})
        ]
        seqs2 = [
            Sequence("AAAA"),
            Sequence("AAAA", metadata={'id': 'def'}),
            Sequence("AAAA", positional_metadata={'qual': range(4, 8)})
        ]

        for seqs in seqs1, seqs2:
            for seq1, seq2 in product(seqs, repeat=2):
                obs = hamming(seq1, seq2)
                self.assertEqual(obs, 0.0)

        for seq1, seq2 in product(seqs1, seqs2):
            obs = hamming(seq1, seq2)
            self.assertEqual(obs, 0.75)

    def test_raw_count(self):
        seq1 = DNA("AAGTC")
        seq2 = DNA("ACGAC")
        obs = hamming(seq1, seq2)
        self.assertEqual(obs, 0.4)
        obs = hamming(seq1, seq2, proportion=False)
        self.assertIsInstance(obs, float)
        self.assertEqual(obs, 2.0)


class TestPDist(TestCase):
    def test_pdist(self):
        # sequences of canonical characters
        seq1 = DNA("AGATC")
        seq2 = DNA("AGATG")
        self.assertEqual(pdist(seq1, seq2), 0.2)

        seq1 = RNA("AUCG")
        seq2 = RNA("UACG")
        self.assertEqual(pdist(seq1, seq2), 0.5)

        seq1 = Protein("RCKMAF")
        seq2 = Protein("SCPTAA")
        self.assertAlmostEqual(pdist(seq1, seq2), 2 / 3)

        # sequences with gaps
        seq1 = DNA("A--ACGG")
        seq2 = DNA("AGAAT-G")
        self.assertEqual(pdist(seq1, seq2), 0.25)

        seq1 = Protein("-PYCRNG")
        seq2 = Protein("MPYAKC-")
        self.assertEqual(pdist(seq1, seq2), 0.6)

        # sequences with degenerate characters
        seq1 = DNA("ANGCRT")
        seq2 = DNA("CCSMTT")
        self.assertEqual(pdist(seq1, seq2), 0.5)

        seq1 = Protein("NBMKK")
        seq2 = Protein("HEMYX")
        self.assertAlmostEqual(pdist(seq1, seq2), 2 / 3)

        # sequences with non-canonical characters
        seq1 = Protein("NKOC")
        seq2 = Protein("UKPA")
        self.assertAlmostEqual(pdist(seq1, seq2), 0.5)

        # identical sequences
        seq1 = DNA("ACGT")
        seq2 = DNA("ACGT")
        self.assertEqual(pdist(seq1, seq2), 0.0)

        # distinct sequences
        seq1 = DNA("ACGT")
        seq2 = DNA("TGCA")
        self.assertEqual(pdist(seq1, seq2), 1.0)

        # single-character sequences
        seq1 = RNA("U")
        seq2 = RNA("G")
        self.assertEqual(pdist(seq1, seq2), 1.0)

        seq1 = Protein("MGCPS")
        seq2 = Protein("XXXXX")
        self.assertTrue(np.isnan(pdist(seq1, seq2)))

        # non-grammared sequences
        seq1 = Sequence("AGCNT")
        seq2 = Sequence("CG-AT")
        with self.assertRaises(TypeError):
            pdist(seq1, seq2)


class TestKmerDistance(TestCase):
    def test_default_kwargs(self):
        seq1 = Sequence('AACCTAGCAATGGAT')
        seq2 = Sequence('CAGGCAGTTCTCACC')
        obs = kmer_distance(seq1, seq2, 3)
        exp = 0.9130434782608695
        self.assertAlmostEqual(obs, exp)

    def test_nondefault_k(self):
        seq1 = Sequence('GCTTATGGAGAGAGA')
        seq2 = Sequence('CTCGAACTCCAGCCA')
        obs = kmer_distance(seq1, seq2, 2)
        exp = 0.7333333333333333
        self.assertAlmostEqual(obs, exp)
        seq1 = Sequence('EADDECAEECDEACD')
        seq2 = Sequence('DCBCBADADABCCDA')
        obs = kmer_distance(seq1, seq2, 1)
        exp = 0.4
        self.assertAlmostEqual(obs, exp)

    def test_overlap_false(self):
        seq1 = Sequence('CGTTATGTCTGTGAT')
        seq2 = Sequence('CTGAATCGGTAGTGT')
        obs = kmer_distance(seq1, seq2, 3, overlap=False)
        exp = 0.8888888888888888
        self.assertAlmostEqual(obs, exp)

    def test_entirely_different_sequences(self):
        seq1 = Sequence('CCGTGGTCGTATAAG')
        seq2 = Sequence('CGCCTTCCACATCAG')
        obs = kmer_distance(seq1, seq2, 3)
        exp = 1.0
        self.assertEqual(obs, exp)

    def test_same_sequence(self):
        seq1 = Sequence('CTGCGACAGTTGGTA')
        seq2 = Sequence('CTGCGACAGTTGGTA')
        obs = kmer_distance(seq1, seq2, 3)
        exp = 0.0
        self.assertEqual(obs, exp)

    def test_differing_length_seqs(self):
        seq1 = Sequence('AGAAATCTGAGCAAGGATCA')
        seq2 = Sequence('TTAGTGCGTAATCCG')
        obs = kmer_distance(seq1, seq2, 3)
        exp = 0.9285714285714286
        self.assertAlmostEqual(obs, exp)

    def test_with_sequence_subclass(self):
        seq1 = DNA('GATGGTACTGTAGGT')
        seq2 = DNA('AGGGTGAAGGTATCA')
        obs = kmer_distance(seq1, seq2, 3)
        exp = 0.8421052631578947
        self.assertAlmostEqual(obs, exp)

    def test_with_metadata_sanity(self):
        seq1 = Sequence('AACCTAGCAATGGAT',
                        metadata={'Name': 'Kestrel Gorlick'},
                        positional_metadata={'seq': list('ACTCAAGCTACGAAG')})
        seq2 = Sequence('CAGGCAGTTCTCACC')
        obs = kmer_distance(seq1, seq2, 3)
        exp = 0.9130434782608695
        self.assertAlmostEqual(obs, exp)

    def test_return_type(self):
        seq1 = Sequence('ATCG')
        seq2 = Sequence('ATCG')
        obs = kmer_distance(seq1, seq2, 3)
        self.assertIsInstance(obs, float)
        self.assertEqual(obs, 0.0)

    def test_empty_sequences(self):
        seq1 = Sequence('')
        seq2 = Sequence('')
        obs = kmer_distance(seq1, seq2, 3)
        self.assertTrue(np.isnan(obs))

    def test_one_empty_sequence(self):
        seq1 = Sequence('')
        seq2 = Sequence('CGGGCAGCTCCTACCTGCTA')
        obs = kmer_distance(seq1, seq2, 3)
        exp = 1.0
        self.assertAlmostEqual(obs, exp)

    def test_no_kmers_found(self):
        seq1 = Sequence('ATCG')
        seq2 = Sequence('ACGT')
        obs = kmer_distance(seq1, seq2, 5)
        self.assertTrue(np.isnan(obs))

    def test_k_less_than_one_error(self):
        seq1 = Sequence('ATCG')
        seq2 = Sequence('ACTG')
        with self.assertRaisesRegex(ValueError, r'k must be greater than 0.'):
            kmer_distance(seq1, seq2, 0)


class TestJC69(TestCase):
    def test_jc69(self):
        # normal case
        seq1 = DNA("AGATC")
        seq2 = DNA("AGATG")
        obs = jc69(seq1, seq2)
        self.assertIsInstance(obs, float)
        self.assertEqual(round(obs, 5), 0.23262)

        obs = jc69(seq1, seq2, gamma=2.0)
        self.assertIsInstance(obs, float)
        self.assertEqual(round(obs, 5), 0.25162)

        # RNA sequences
        seq1, seq2 = RNA("AUCG"), RNA("UACG")
        self.assertEqual(round(jc69(seq1, seq2), 5), 0.82396)

        self.assertEqual(round(jc69(seq1, seq2, gamma=2.0), 5), 1.09808)

        # sequences with gaps
        seq1, seq2 = DNA("A--ACGG"), DNA("AGAAT-G")
        self.assertEqual(round(jc69(seq1, seq2), 5), 0.30410)

        self.assertEqual(round(jc69(seq1, seq2, gamma=2.0), 5), 0.33712)

        # sequences with degenerate characters
        seq1, seq2 = DNA("ANGCRT"), DNA("CCSMTT")
        self.assertEqual(round(jc69(seq1, seq2), 5), 0.82396)

        self.assertEqual(round(jc69(seq1, seq2, gamma=2.0), 5), 1.09808)

        # identical sequences
        seq1, seq2 = DNA("ACGT"), DNA("ACGT")
        self.assertEqual(jc69(seq1, seq2), 0.0)

        self.assertEqual(jc69(seq1, seq2, gamma=2.0), 0.0)

        # distinct sequences
        seq1, seq2 = DNA("ACGT"), DNA("TGCA")
        self.assertTrue(np.isnan(jc69(seq1, seq2)))

        self.assertTrue(np.isnan(jc69(seq1, seq2, gamma=2.0)))

        # highly divergent sequences (p = 0.7)
        seq1, seq2 = DNA("ACGAGCTCCT"), DNA("GCTTGAGTCA")
        self.assertEqual(round(jc69(seq1, seq2), 5), 2.03104)

        self.assertEqual(round(jc69(seq1, seq2, gamma=2.0), 5), 4.30948)

        # overly divergent sequences (p = 0.8)
        seq1, seq2 = DNA("GACTA"), DNA("CTCAG")
        self.assertTrue(np.isnan(jc69(seq1, seq2)))

        self.assertTrue(np.isnan(jc69(seq1, seq2, gamma=2.0)))

        # protein sequences
        seq1, seq2 = Protein("-PYCRNG"), Protein("MPYAKC-")
        with self.assertRaises(TypeError):
            jc69(seq1, seq2)

        # non-grammared sequences
        seq1, seq2 = Sequence("AGCNT"), Sequence("CG-AT")
        with self.assertRaises(TypeError):
            jc69(seq1, seq2)

        seq1, seq2 = DNA("A--ACGG"), DNA("AGAAT-G")
        with self.assertRaises(ValueError):
            jc69(seq1, seq2, gamma=-1.0)
        with self.assertRaises(ValueError):
            jc69(seq1, seq2, gamma=0.0)

    def test_jc69_correct(self):
        # scalar input
        obs = jc69_correct(0.1)
        self.assertIsInstance(obs, float)
        self.assertEqual(round(obs, 5), 0.10733)
        self.assertEqual(round(jc69_correct(0.2), 5), 0.23262)
        self.assertEqual(round(jc69_correct(0.5), 5), 0.82396)
        self.assertEqual(round(jc69_correct(0.7), 5), 2.03104)
        self.assertEqual(jc69_correct(0.0), 0.0)
        self.assertTrue(np.isnan(jc69_correct(0.8)))

        # list input
        lst = [0.0, 0.1, 0.2, 0.5, 0.7, 1.0]
        obs = jc69_correct(lst)
        self.assertIsInstance(obs, np.ndarray)
        self.assertTupleEqual(obs.shape, (6,))
        exp = np.array([0.0, 0.107, 0.233, 0.824, 2.031, np.nan])
        npt.assert_array_equal(obs.round(3), exp)

        # inplace has no effect on non-array
        obs = jc69_correct(lst, inplace=True)
        npt.assert_array_equal(obs.round(3), exp)
        self.assertIsNot(obs, lst)

        # 1D array input
        arr = np.array(lst)
        obs = jc69_correct(arr, inplace=False)
        npt.assert_array_equal(obs.round(3), exp)
        self.assertIsNot(obs, arr)

        # modify array in-place
        obs = jc69_correct(arr, inplace=True)
        npt.assert_array_equal(obs.round(3), exp)
        self.assertIs(obs, arr)
        npt.assert_array_equal(arr.round(3), exp)

        # 2D array input
        shape = (2, 3)
        arr = np.reshape(lst, shape)
        obs = jc69_correct(arr)
        self.assertTupleEqual(obs.shape, shape)
        exp = np.reshape(exp, shape)
        npt.assert_array_equal(obs.round(3), exp)

        # alternative character count
        self.assertEqual(round(jc69_correct(0.5, chars=5), 3), 0.785)
        self.assertEqual(round(jc69_correct(0.8, chars=9), 3), 2.047)

        with self.assertRaisesRegex(ValueError, r"`chars` must be at least 2."):
            jc69_correct(0.5, chars=1)


class TestF81(TestCase):
    def test_f81(self):
        # normal case
        seq1 = DNA("AT-ACGGCGA-C")
        seq2 = DNA("AGAAT--CAACC")
        obs = f81(seq1, seq2)
        self.assertIsInstance(obs, float)
        self.assertEqual(round(obs, 5), 0.53708)

        obs = f81(seq1, seq2, gamma=2.0)
        self.assertIsInstance(obs, float)
        self.assertEqual(round(obs, 5), 0.65464)

        # even base frequencies (equivalent to JC69)
        obs = f81(seq1, seq2, freqs=(.25, .25, .25, .25))
        self.assertEqual(round(obs, 5), 0.51986)
        exp = jc69(seq1, seq2)
        self.assertAlmostEqual(obs, exp)

        obs = f81(seq1, seq2, freqs=(.25, .25, .25, .25), gamma=2.0)
        self.assertEqual(round(obs, 5), 0.62132)
        exp = jc69(seq1, seq2, gamma=2.0)
        self.assertAlmostEqual(obs, exp)

        # identical sequences after trimming
        self.assertEqual(f81(DNA("AACGTY"), DNA("WACGTT")), 0.0)

        self.assertEqual(f81(DNA("AACGTY"), DNA("WACGTT"), gamma=2.0), 0.0)

        # highly divergent sequences
        seq1, seq2 = DNA("ACGAGCTCCT"), DNA("GCTTGAGTCA")
        self.assertEqual(round(f81(seq1, seq2), 5), 2.09101)

        self.assertEqual(round(f81(seq1, seq2, gamma=2.0), 5), 4.57259)

        # overly divergent sequences
        seq1, seq2 = DNA("GACTA"), DNA("CTCAG")
        self.assertTrue(np.isnan(f81(seq1, seq2)))

        self.assertTrue(np.isnan(f81(seq1, seq2, gamma=2.0)))

        # RNA sequences
        seq1, seq2 = RNA("AUCU-CGGU"), RNA("AGGUUCA--")
        self.assertEqual(round(f81(seq1, seq2), 5), 0.83539)

        self.assertEqual(round(f81(seq1, seq2, gamma=2.0), 5), 1.1236)

        # non-nucleotide sequences
        with self.assertRaises(TypeError):
            f81(Protein("-PYCRNG"), Protein("MPYAKC-"))
        with self.assertRaises(TypeError):
            f81(Sequence("AGCNT"), Sequence("CG-AT"))

        seq1, seq2 = RNA("AUCU-CGGU"), RNA("AGGUUCA--")
        with self.assertRaises(ValueError):
            f81(seq1, seq2, gamma=-1.0)
        with self.assertRaises(ValueError):
            f81(seq1, seq2, gamma=0.0)


class TestK2P(TestCase):
    def test_k2p(self):
        # normal case (8 sites, 2 transitions, 1 transversion)
        seq1 = DNA("AT-ACGGCGA-C")
        seq2 = DNA("AGAAT--CAACC")
        obs = k2p(seq1, seq2)
        self.assertIsInstance(obs, float)
        self.assertEqual(round(obs, 5), 0.56234)

        obs = k2p(seq1, seq2, gamma=2.0)
        self.assertIsInstance(obs, float)
        self.assertEqual(round(obs, 5), 0.71034)

        # identical sequences after trimming
        self.assertEqual(k2p(DNA("AACGTY"), DNA("WACGTT")), 0.0)

        # too many transversions (2Q > 1)
        seq1 = DNA("ACGTACGT")
        seq2 = DNA("AGCATATT")
        self.assertTrue(np.isnan(k2p(seq1, seq2)))

        self.assertTrue(np.isnan(k2p(seq1, seq2, gamma=2.0)))

        # too many transitions (2P + Q > 1)
        seq1 = DNA("ACGTATGT")
        seq2 = DNA("GTCTACAT")
        self.assertTrue(np.isnan(k2p(seq1, seq2)))

        self.assertTrue(np.isnan(k2p(seq1, seq2, gamma=2.0)))

        # exact saturation boundary (2P + Q == 1 with L = 3, n_ts = 1, n_tv = 1,
        # where float64 1 - 2*(1/3) - 1/3 would otherwise be +5.55e-17 > 0)
        seq1, seq2 = DNA("AAA"), DNA("GCA")
        self.assertTrue(np.isnan(k2p(seq1, seq2)))
        self.assertTrue(np.isnan(k2p(seq1, seq2, gamma=1.0)))

        # exact transversion saturation boundary (2Q == 1)
        self.assertTrue(np.isnan(k2p(DNA("AA"), DNA("CA"))))
        self.assertTrue(np.isnan(k2p(DNA("AA"), DNA("CA"), gamma=1.0)))

        # exact saturation under pairwise deletion (masked path)
        seq1, seq2 = DNA("A-AA"), DNA("G-CA")
        self.assertTrue(np.isnan(k2p(seq1, seq2)))
        self.assertTrue(np.isnan(k2p(seq1, seq2, gamma=1.0)))

        # RNA sequences
        seq1, seq2 = RNA("AUCU-CGGU"), RNA("AGGUUCA--")
        self.assertEqual(round(k2p(seq1, seq2), 5), 0.82396)

        self.assertEqual(round(k2p(seq1, seq2, gamma=2.0), 5), 1.09808)

        # non-nucleotide sequences
        with self.assertRaises(TypeError):
            k2p(Protein("-PYCRNG"), Protein("MPYAKC-"))
        with self.assertRaises(TypeError):
            k2p(Sequence("AGCNT"), Sequence("CG-AT"))

        seq1, seq2 = RNA("AUCU-CGGU"), RNA("AGGUUCA--")
        with self.assertRaises(ValueError):
            k2p(seq1, seq2, gamma=-1.0)
        with self.assertRaises(ValueError):
            k2p(seq1, seq2, gamma=0.0)


class TestF84(TestCase):
    def test_f84(self):
        # normal case
        seq1 = DNA("AT-ACGGCGA-C")
        seq2 = DNA("AGAAT--CAACC")
        obs = f84(seq1, seq2)
        self.assertIsInstance(obs, float)
        self.assertEqual(round(obs, 5), 0.62024)

        # even base frequencies (equivalent to K2P)
        obs = f84(seq1, seq2, freqs=(.25, .25, .25, .25))
        self.assertEqual(round(obs, 5), 0.56234)
        exp = k2p(seq1, seq2)
        self.assertAlmostEqual(obs, exp)

        # one base has zero frequency (fine)
        obs = f84(seq1, seq2, freqs=(.0, .2, .3, .5))
        self.assertEqual(round(obs, 5), 1.07015)

        # both purines have zero frequency (NaN)
        obs = f84(seq1, seq2, freqs=(.0, .4, .0, .6))
        self.assertTrue(np.isnan(obs))

        # identical sequences after trimming
        self.assertEqual(f84(DNA("AACGTY"), DNA("WACGTT")), 0.0)

        # too many transversions
        seq1 = DNA("ACGTACGT")
        seq2 = DNA("AGCATATT")
        self.assertTrue(np.isnan(f84(seq1, seq2)))

        # too many transitions
        seq1 = DNA("ACGTATGT")
        seq2 = DNA("GTCTACAT")
        self.assertTrue(np.isnan(f84(seq1, seq2)))

        # exact saturation boundary at equal frequencies (matches K2P)
        self.assertTrue(
            np.isnan(f84(DNA("AAA"), DNA("GCA"), freqs=(0.25, 0.25, 0.25, 0.25)))
        )
        self.assertTrue(
            np.isnan(f84(DNA("AA"), DNA("CA"), freqs=(0.25, 0.25, 0.25, 0.25)))
        )

        # exact saturation at unequal frequencies where 0.5 / A rounds down
        # (A = 13/120 => A2inv = 60/13, L = 60, n_ts = 13)
        seq1, seq2 = DNA("A" * 60), DNA("G" * 13 + "A" * 47)
        self.assertTrue(
            np.isnan(f84(seq1, seq2, freqs=(0.0625, 0.0625, 0.3125, 0.5625)))
        )

        # genuinely tiny positive argument just inside rounding band stays finite
        obs = f84(
            seq1,
            seq2,
            freqs=(0.0625 + 1e-15, 0.0625, 0.3125, 0.5625 - 1e-15),
        )
        self.assertTrue(np.isfinite(obs))

        # RNA sequences
        seq1, seq2 = RNA("AUCU-CGGU"), RNA("AGGUUCA--")
        self.assertEqual(round(f84(seq1, seq2), 5), 0.83551)

        # non-nucleotide sequences
        with self.assertRaises(TypeError):
            f84(Protein("-PYCRNG"), Protein("MPYAKC-"))
        with self.assertRaises(TypeError):
            f84(Sequence("AGCNT"), Sequence("CG-AT"))


class TestTN93(TestCase):
    def test_tn93(self):
        # normal case: 8 sites, 1 purine transition, 1 pyrimidine transition,
        # 1 transversion; use observed base frequencies
        seq1 = DNA("AT-ACGGCGA-C")
        seq2 = DNA("AGAAT--CAACC")
        obs = tn93(seq1, seq2)
        self.assertIsInstance(obs, float)
        self.assertEqual(round(obs, 5), 0.99700)

        obs = tn93(seq1, seq2, gamma=2.0)
        self.assertIsInstance(obs, float)
        self.assertEqual(round(obs, 5), 3.01441)

        # specify base frequencies
        obs = tn93(seq1, seq2, freqs=(.2, .2, .3, .3))
        self.assertEqual(round(obs, 5), 0.57303)

        obs = tn93(seq1, seq2, freqs=(.2, .2, .3, .3), gamma=2.0)
        self.assertEqual(round(obs, 5), 0.73357)

        # even base frequencies
        obs = tn93(seq1, seq2, freqs=(.25, .25, .25, .25))
        self.assertEqual(round(obs, 5), 0.56234)

        obs = tn93(seq1, seq2, freqs=(.25, .25, .25, .25), gamma=2.0)
        self.assertEqual(round(obs, 5), 0.71034)

        # zero base frequency
        obs = tn93(seq1, seq2, freqs=(.0, .2, .3, .5))
        self.assertTrue(np.isnan(obs))

        obs = tn93(seq1, seq2, freqs=(.0, .2, .3, .5), gamma=2.0)
        self.assertTrue(np.isnan(obs))

        # identical sequences after trimming
        self.assertEqual(tn93(DNA("AACGTY"), DNA("WACGTT")), 0.0)

        self.assertEqual(tn93(DNA("AACGTY"), DNA("WACGTT"), gamma=2.0), 0.0)

        # too many purine transitions (a1 < 0)
        seq1 = DNA("ACGTATGT")
        seq2 = DNA("GCATGCAT")
        self.assertTrue(np.isnan(tn93(seq1, seq2)))

        self.assertTrue(np.isnan(tn93(seq1, seq2, gamma=2.0)))

        # too many pyrimidine transitions (a2 < 0)
        seq1 = DNA("ACCTTGCC")
        seq2 = DNA("ATTTCGCT")
        self.assertTrue(np.isnan(tn93(seq1, seq2)))

        self.assertTrue(np.isnan(tn93(seq1, seq2, gamma=2.0)))

        # too many transversions (a3 < 0)
        seq1 = DNA("ACGTACGT")
        seq2 = DNA("AGCATATT")
        self.assertTrue(np.isnan(tn93(seq1, seq2)))

        self.assertTrue(np.isnan(tn93(seq1, seq2, gamma=2.0)))

        # exact saturation boundaries at equal frequencies (a1 == 0, a2 == 0, a3 == 0)
        eq_freqs = (0.25, 0.25, 0.25, 0.25)
        self.assertTrue(np.isnan(tn93(DNA("AAAAAA"), DNA("GCCAAA"), freqs=eq_freqs)))
        self.assertTrue(
            np.isnan(tn93(DNA("AAAAAA"), DNA("GCCAAA"), freqs=eq_freqs, gamma=1.0))
        )
        self.assertTrue(np.isnan(tn93(DNA("CCCCCC"), DNA("TAACCC"), freqs=eq_freqs)))
        self.assertTrue(np.isnan(tn93(DNA("AA"), DNA("CA"), freqs=eq_freqs)))

        # exact saturation at unequal frequencies where piR_AxG = 120/13 rounds down
        seq1, seq2 = DNA("A" * 120), DNA("G" * 13 + "A" * 107)
        uneq_freqs = (0.0625, 0.0625, 0.40625, 0.46875)
        self.assertTrue(np.isnan(tn93(seq1, seq2, freqs=uneq_freqs)))
        self.assertTrue(np.isnan(tn93(seq1, seq2, freqs=uneq_freqs, gamma=1.0)))

        # genuinely tiny positive argument just inside rounding band stays finite
        near_freqs = (0.0625 + 1e-15, 0.0625, 0.40625, 0.46875 - 1e-15)
        self.assertTrue(np.isfinite(tn93(seq1, seq2, freqs=near_freqs)))
        self.assertTrue(np.isfinite(tn93(seq1, seq2, freqs=near_freqs, gamma=1.0)))

        # RNA sequences
        seq1 = RNA("AUCU-CGCAGU")
        seq2 = RNA("AGGUUCAUA--")
        self.assertEqual(round(tn93(seq1, seq2), 5), 0.88543)

        self.assertEqual(round(tn93(seq1, seq2, gamma=2.0), 5), 1.25798)

        # non-nucleotide sequences
        with self.assertRaises(TypeError):
            tn93(Protein("-PYCRNG"), Protein("MPYAKC-"))
        with self.assertRaises(TypeError):
            tn93(Sequence("AGCNT"), Sequence("CG-AT"))

        seq1 = RNA("AUCU-CGCAGU")
        seq2 = RNA("AGGUUCAUA--")
        with self.assertRaises(ValueError):
            tn93(seq1, seq2, gamma=-1.0)
        with self.assertRaises(ValueError):
            tn93(seq1, seq2, gamma=0.0)


class TestLogDet(TestCase):
    def test_logdet(self):
        # normal case (note that logdet)
        seq1 = DNA("CTGTGCCTGTGCCGCCCCAGTACCGAAGTCCATGTA")
        seq2 = DNA("CTGTGACCAGGCCACTTCACAAGTGGAGTTCAGGAT")
        obs = logdet(seq1, seq2)
        self.assertIsInstance(obs, float)
        self.assertEqual(round(obs, 5), 0.74220)

        seq1 = DNA("CTGTGC---CTGTGCCTTGCCCCAGTACCGAAG-TCCATGTAAA")
        seq2 = DNA("CTGTGAAGACCAGGCC--ACTTCACAAGTGGAGGTTCAGGAT--")
        obs = logdet(seq1, seq2)
        self.assertEqual(round(obs, 5), 0.74220)

        # LogDet is often NaN when sequences are short and frequency matrix is sparse.
        seq1 = DNA("AT-ACGGCGA-C")
        seq2 = DNA("AGAAT--CAACC")
        self.assertTrue(np.isnan(logdet(seq1, seq2)))

        # LogDet is often NaN when the alphabet is large (e.g., protein)
        seq1 = Protein("PGTRVRAMAIYKQSQHMTEVVRRCPHHERCSDSDGLAPPQHLIRVEGNLRVEYL"
                       "DDRNTFRHSVVVPYEPPEVGSDCTT")
        seq2 = Protein("QGSVVRATAIYKKSEHVAEVVRRCPHHERTPDGDNLAPAGHLIRVEGNQRANYR"
                       "EDNITLRHSVFVPYEAPQLGAEWTT")
        self.assertTrue(np.isnan(logdet(seq1, seq2)))

        # add a pseudocount can mitigate this scenario
        # NOTE: This test produces different results in different systems.
        # obs = logdet(seq1, seq2, pseudocount=0.5)
        # self.assertEqual(round(obs, 5), 3.87727)  # Gen 1 Xeon

        # LogDet is zero when sequences are identical and character frequencies are
        # equal.
        seq1 = RNA("ACGUACGU")
        seq2 = RNA("ACGUACGU")
        self.assertAlmostEqual(logdet(seq1, seq2), 0.0)

        # custom sequence type with five characters
        class CustomSequence(GrammaredSequence):
            @classproperty
            @overrides(GrammaredSequence)
            def gap_chars(cls):
                return set('^')

            @classproperty
            @overrides(GrammaredSequence)
            def definite_chars(cls):
                return set('aeiou')

        seq1 = CustomSequence("euooeuauaueia^^ioaoaiaioae^eiaoeiaooeueuiua")
        seq2 = CustomSequence("eioaeiaeeoiiuaeioaeuiuueeeaaiaooiuoee^^uuua")
        obs = logdet(seq1, seq2)
        self.assertEqual(round(obs, 5), 0.84653)


class TestParalin(TestCase):
    def test_paralin(self):
        # normal case (note that logdet)
        seq1 = DNA("CTGTGCCTGTGCCGCCCCAGTACCGAAGTCCATGTA")
        seq2 = DNA("CTGTGACCAGGCCACTTCACAAGTGGAGTTCAGGAT")
        obs = paralin(seq1, seq2)
        self.assertIsInstance(obs, float)
        self.assertEqual(round(obs, 5), 0.72121)

        seq1 = DNA("CTGTGC---CTGTGCCTTGCCCCAGTACCGAAG-TCCATGTAAA")
        seq2 = DNA("CTGTGAAGACCAGGCC--ACTTCACAAGTGGAGGTTCAGGAT--")
        obs = paralin(seq1, seq2)
        self.assertEqual(round(obs, 5), 0.72121)

        # Paralinear is often NaN when sequences are short and the matrix is sparse.
        seq1 = DNA("AT-ACGGCGA-C")
        seq2 = DNA("AGAAT--CAACC")
        self.assertTrue(np.isnan(paralin(seq1, seq2)))

        # Paralinear collapses to LogDet when character frequencies are equal.
        seq1 = DNA("ACCGGTAAGCTAAGGCCTTT")
        seq2 = DNA("CCAGGTAAACTAGGGTCCTT")
        obs = paralin(seq1, seq2)
        self.assertEqual(round(obs, 5), 0.44595)
        exp = logdet(seq1, seq2)
        self.assertAlmostEqual(obs, exp)

        # Paralinear is zero when sequences are identical, whether character
        # frequencies are equal or not.
        seq1 = RNA("ACGUACGU")
        seq2 = RNA("ACGUACGU")
        self.assertAlmostEqual(paralin(seq1, seq2), 0.0)

        seq1 = RNA("AAACCGGU")
        seq2 = RNA("AAACCGGU")
        self.assertAlmostEqual(paralin(seq1, seq2), 0.0)

        # custom sequence type with five characters
        class CustomSequence(GrammaredSequence):
            @classproperty
            @overrides(GrammaredSequence)
            def gap_chars(cls):
                return set('^')

            @classproperty
            @overrides(GrammaredSequence)
            def definite_chars(cls):
                return set('aeiou')

        seq1 = CustomSequence("euooeuauaueia^^ioaoaiaioae^eiaoeiaooeueuiua")
        seq2 = CustomSequence("eioaeiaeeoiiuaeioaeuiuueeeaaiaooiuoee^^uuua")
        obs = paralin(seq1, seq2)
        self.assertEqual(round(obs, 5), 0.82944)


if __name__ == "__main__":
    main()
