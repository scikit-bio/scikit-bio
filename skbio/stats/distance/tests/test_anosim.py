# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import io
from functools import partial
from unittest import TestCase, main

import numpy as np
import pandas as pd
from pandas.testing import assert_series_equal
from scipy.stats import rankdata

from skbio import DistanceMatrix
from skbio.stats.distance import anosim


class TestANOSIM(TestCase):
    """All results were verified with R (vegan::anosim)."""

    def setUp(self):
        # Distance matrices with and without ties in the ranks, with 2 groups
        # of equal size.
        dm_ids = ['s1', 's2', 's3', 's4']
        self.grouping_equal = ['Control', 'Control', 'Fast', 'Fast']
        self.df = pd.read_csv(
            io.StringIO('ID,Group\ns2,Control\ns3,Fast\ns4,Fast\ns5,Control\n'
                        's1,Control'), index_col=0)

        self.dm_ties = DistanceMatrix([[0, 1, 1, 4],
                                       [1, 0, 3, 2],
                                       [1, 3, 0, 3],
                                       [4, 2, 3, 0]], dm_ids)

        self.dm_no_ties = DistanceMatrix([[0, 1, 5, 4],
                                          [1, 0, 3, 2],
                                          [5, 3, 0, 3],
                                          [4, 2, 3, 0]], dm_ids)
        
        self.dm_condensed = DistanceMatrix([[0, 1, 5, 4],
                                            [1, 0, 3, 2],
                                            [5, 3, 0, 3],
                                            [4, 2, 3, 0]], dm_ids, condensed=True)

        # Test with 3 groups of unequal size. This data also generates a
        # negative R statistic.
        self.grouping_unequal = ['Control', 'Treatment1', 'Treatment2',
                                 'Treatment1', 'Control', 'Control']

        # Equivalent grouping but with different labels -- groups should be
        # assigned different integer labels but results should be the same.
        self.grouping_unequal_relabeled = ['z', 42, 'abc', 42, 'z', 'z']

        self.dm_unequal = DistanceMatrix(
            [[0.0, 1.0, 0.1, 0.5678, 1.0, 1.0],
             [1.0, 0.0, 0.002, 0.42, 0.998, 0.0],
             [0.1, 0.002, 0.0, 1.0, 0.123, 1.0],
             [0.5678, 0.42, 1.0, 0.0, 0.123, 0.43],
             [1.0, 0.998, 0.123, 0.123, 0.0, 0.5],
             [1.0, 0.0, 1.0, 0.43, 0.5, 0.0]],
            ['s1', 's2', 's3', 's4', 's5', 's6'])

        # Expected series index is the same across all tests.
        self.exp_index = ['method name', 'test statistic name', 'sample size',
                          'number of groups', 'test statistic', 'p-value',
                          'number of permutations']

        # Stricter series equality testing than the default.
        self.assert_series_equal = partial(assert_series_equal,
                                           check_index_type=True,
                                           check_series_type=True)

    def test_ties(self):
        # Ensure we get the same results if we rerun the method using the same
        # inputs. Also ensure we get the same results if we run the method
        # using a grouping vector or a data frame with equivalent groupings.
        exp = pd.Series(index=self.exp_index,
                        data=['ANOSIM', 'R', 4, 2, 0.25, 0.68, 999],
                        name='ANOSIM results')

        for _ in range(2):
            obs = anosim(self.dm_ties, self.grouping_equal, seed=42)
            self.assert_series_equal(obs, exp)

        for _ in range(2):
            obs = anosim(self.dm_ties, self.df, column='Group', seed=42)
            self.assert_series_equal(obs, exp)

    def test_no_ties(self):
        exp = pd.Series(index=self.exp_index,
                        data=['ANOSIM', 'R', 4, 2, 0.625, 0.345, 999],
                        name='ANOSIM results')
        obs = anosim(self.dm_no_ties, self.grouping_equal, seed=42)
        self.assert_series_equal(obs, exp)

    def test_no_ties_condensed(self):
        exp = pd.Series(index=self.exp_index,
                        data=['ANOSIM', 'R', 4, 2, 0.625, 0.345, 999],
                        name='ANOSIM results')
        obs = anosim(self.dm_condensed, self.grouping_equal, seed=42)
        self.assert_series_equal(obs, exp)

    def test_no_permutations(self):
        exp = pd.Series(index=self.exp_index,
                        data=['ANOSIM', 'R', 4, 2, 0.625, np.nan, 0],
                        name='ANOSIM results')
        obs = anosim(self.dm_no_ties, self.grouping_equal, permutations=0)
        self.assert_series_equal(obs, exp)

    def test_no_permutations_condensed(self):
        exp = pd.Series(index=self.exp_index,
                data=['ANOSIM', 'R', 4, 2, 0.625, np.nan, 0],
                name='ANOSIM results')
        obs = anosim(self.dm_condensed, self.grouping_equal, permutations=0)
        self.assert_series_equal(obs, exp)

    def test_unequal_group_sizes(self):
        exp = pd.Series(index=self.exp_index,
                        data=['ANOSIM', 'R', 6, 3, -0.363636, 0.87, 999],
                        name='ANOSIM results')

        obs = anosim(self.dm_unequal, self.grouping_unequal, seed=42)
        self.assert_series_equal(obs, exp)

        obs = anosim(self.dm_unequal, self.grouping_unequal_relabeled, seed=42)
        self.assert_series_equal(obs, exp)

    def test_invalid_distmat(self):
        with self.assertRaisesRegex(TypeError, "DistanceMatrix"):
            anosim([[0, 1], [1, 0]], ['a', 'b'])

    def test_float32_matches_float64(self):
        # With SciPy >= 1.18, averaging float32 ranks changes the p-value here.
        n = 200
        d32 = np.random.default_rng(7).integers(2, size=n * (n - 1) // 2).astype(
            np.float32
        )
        grouping = np.arange(n) % 2
        exp = anosim(DistanceMatrix(d32.astype(np.float64), condensed=True), grouping,
                     permutations=260, seed=42)
        for condensed in (True, False):
            dm32 = DistanceMatrix(d32, condensed=condensed)
            self.assert_series_equal(
                anosim(dm32, grouping, permutations=260, seed=42), exp
            )

    def test_all_ties_positive_zero(self):
        dm = DistanceMatrix(np.zeros((4, 4)), ['s1', 's2', 's3', 's4'])
        obs = anosim(dm, self.grouping_equal, permutations=9, seed=42)
        self.assertIsInstance(obs['test statistic'], np.float64)
        self.assertEqual(obs['test statistic'], 0.0)
        self.assertFalse(np.signbit(obs['test statistic']))
        self.assertEqual(obs['p-value'], 1.0)

    def test_matches_reference(self):
        n, perms = 80, 199
        dists = np.round(np.random.default_rng(7).random(n * (n - 1) // 2), 2)
        dm = DistanceMatrix(dists, condensed=True)
        grouping = np.array([0] * 40 + [1] * 39 + [2])
        rng_obs = np.random.default_rng(42)
        obs = anosim(dm, grouping, permutations=perms, seed=rng_obs)

        tri = np.triu_indices(n, k=1)
        ranks = rankdata(dists, method='average')
        divisor = n * ((n - 1) / 4)

        def ref_r(g):
            within = g[tri[0]] == g[tri[1]]
            return (ranks[~within].mean() - ranks[within].mean()) / divisor

        ref_stat = ref_r(grouping)
        rng_ref = np.random.default_rng(42)
        ge = sum(ref_r(rng_ref.permutation(grouping)) >= ref_stat for _ in range(perms))
        self.assertAlmostEqual(obs['test statistic'], ref_stat, places=12)
        self.assertEqual(obs['p-value'], (ge + 1) / (perms + 1))
        self.assertEqual(rng_obs.random(), rng_ref.random())


if __name__ == '__main__':
    main()
