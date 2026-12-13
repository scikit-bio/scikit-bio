# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from unittest import TestCase, main, skipIf

import numpy as np
import numpy.testing as npt
import pandas as pd

import scipy
from scipy.spatial.distance import squareform
from scipy.stats import pearsonr, spearmanr, ConstantInputWarning, NearConstantInputWarning

from skbio import DistanceMatrix
from skbio.stats.distance import (PairwiseMatrixError,
                                  DistanceMatrixError, mantel, pwmantel)
from skbio.stats.distance import _mantel as mantel_mod
from skbio.stats.distance._mantel import _order_dms
from skbio.stats.distance._mantel import _mantel_stats_pearson
from skbio.stats.distance._mantel import _mantel_stats_spearman
from skbio.stats.distance import _gpu as gpu_mod
from skbio.stats.distance import _mantel_gpu as mantel_gpu
from skbio.stats.distance._mantel_gpu import _perm_order, _run_mantel_gpu
from skbio.stats.distance._cutils import (mantel_perm_pearsonr_cy,
                                          mantel_perm_pearsonr_condensed_cy)
from skbio.stats.distance._utils import distmat_reorder_condensed
from skbio.util import (get_data_path, assert_data_frame_almost_equal, numba_code,
                        get_rng)
from skbio.util._array import _get_backend_name
from skbio.util._testing import _data_frame_to_default_int_type
from skbio.util._testing import ArrayAPITestMixin, array_backends


class MantelTestData(TestCase):
    def setUp(self):
        # Small dataset of minimal size (3x3). Mix of floats and ints in a
        # native Python nested list structure.
        self.minx = [[0, 1, 2],
                     [1, 0, 3],
                     [2, 3, 0]]
        self.miny = [[0, 2, 7],
                     [2, 0, 6],
                     [7, 6, 0]]
        self.minz = [[0, 0.5, 0.25],
                     [0.5, 0, 0.1],
                     [0.25, 0.1, 0]]

        # Version of the above dataset stored as DistanceMatrix instances.
        self.minx_dm = DistanceMatrix(self.minx)
        self.miny_dm = DistanceMatrix(self.miny)
        self.minz_dm = DistanceMatrix(self.minz)

        # Condensed data
        self.minx_cond = DistanceMatrix(self.minx, condensed=True)
        self.miny_cond = DistanceMatrix(self.miny, condensed=True)
        self.minz_cond = DistanceMatrix(self.minz, condensed=True)

        # Versions of self.minx_dm and self.minz_dm that each have an extra ID
        # on the end.
        self.minx_dm_extra = DistanceMatrix([[0, 1, 2, 7],
                                             [1, 0, 3, 2],
                                             [2, 3, 0, 4],
                                             [7, 2, 4, 0]],
                                            ['0', '1', '2', 'foo'])
        self.minz_dm_extra = DistanceMatrix([[0, 0.5, 0.25, 3],
                                             [0.5, 0, 0.1, 24],
                                             [0.25, 0.1, 0, 5],
                                             [3, 24, 5, 0]],
                                            ['0', '1', '2', 'bar'])


class InternalMantelTests(MantelTestData):
    def setUp(self):
        super(InternalMantelTests, self).setUp()

    def _compute_perf_one(self, x_data, order, xmean, normxm, ym_normalized):
        x_flat = distmat_reorder_condensed(x_data, order)
        xm_normalized = (x_flat - xmean)/normxm
        one_stat = np.dot(xm_normalized, ym_normalized)
        one_stat = max(min(one_stat, 1.0), -1.0)
        return one_stat

    def _assert_perm_pearsonr(self, func, x_data, perm_order, xmean, normxm,
                              ym_normalized):
        permuted_stats = np.empty(len(perm_order), dtype=x_data.dtype)
        func(x_data, perm_order, xmean, normxm, ym_normalized, permuted_stats)
        for i in range(len(perm_order)):
            exp_res = self._compute_perf_one(x_data, perm_order[i, :],
                                             xmean, normxm, ym_normalized)
            self.assertAlmostEqual(permuted_stats[i], exp_res)

    def _perm_pearsonr3_inputs(self):
        # data pre-computed using released code
        x_data = np.asarray([[0., 1., 3.],
                             [1., 0., 2.],
                             [3., 2., 0.]])

        perm_order = np.asarray([[2, 1, 0],
                                 [2, 0, 1],
                                 [0, 2, 1],
                                 [2, 0, 1]], dtype=np.intp)
        xmean = 2.0
        normxm = 1.4142135623730951
        ym_normalized = np.asarray([-0.80178373, 0.26726124, 0.53452248])
        return x_data, perm_order, xmean, normxm, ym_normalized

    def _perm_pearsonr6_inputs(self):
        # data pre-computed using released code
        x_data = np.asarray([[0., 0.62381864, 0.75001543,
                              0.58520119, 0.72902358, 0.65213559],
                             [0.62381864, 0., 0.97488122,
                              0.6498224, 0.73720314, 0.62950732],
                             [0.75001543, 0.97488122, 0.,
                              0.68884542, 0.65747031, 0.72170752],
                             [0.58520119, 0.6498224, 0.68884542,
                              0., 0.65885358, 0.66122362],
                             [0.72902358, 0.73720314, 0.65747031,
                              0.65885358, 0., 0.71117341],
                             [0.65213559, 0.62950732, 0.72170752,
                              0.66122362, 0.71117341, 0.]])

        perm_order = np.asarray([[0, 2, 3, 4, 1, 5],
                                 [4, 3, 2, 5, 0, 1],
                                 [2, 5, 3, 1, 0, 4],
                                 [3, 5, 4, 1, 2, 0],
                                 [4, 3, 5, 2, 0, 1]], dtype=np.intp)
        xmean = 0.6953921578226
        normxm = 0.3383126690576294
        ym_normalized = np.asarray([-0.4999711, 0.24980825, -0.29650504,
                                    0.18022614, -0.17407781, 0.33223145,
                                    -0.08230374, 0.33992794, -0.14964257,
                                    0.04340053, -0.35527798, 0.15597541,
                                    -0.0523679, -0.04451187, 0.35308828])
        return x_data, perm_order, xmean, normxm, ym_normalized

    def _perm_pearsonr_full_inputs(self):
        x = DistanceMatrix.read(get_data_path('dm2.txt'))
        y = DistanceMatrix.read(get_data_path('dm3.txt'))
        x_data = x._data
        y_data = y._data
        x_flat = squareform(x_data, force='tovector', checks=False)
        y_flat = squareform(y_data, force='tovector', checks=False)

        xmean = x_flat.mean()
        ymean = y_flat.mean()

        xm = x_flat - xmean
        ym = y_flat - ymean

        normxm_la = scipy.linalg.norm(xm)
        normym_la = scipy.linalg.norm(ym)

        normxm = np.linalg.norm(xm)
        normym = np.linalg.norm(ym)

        self.assertAlmostEqual(normxm, normxm_la)
        self.assertAlmostEqual(normym, normym_la)

        perm_order = np.asarray([[0, 2, 3, 4, 1, 5],
                                 [4, 3, 2, 5, 0, 1],
                                 [2, 5, 3, 1, 0, 4],
                                 [3, 5, 4, 1, 2, 0],
                                 [4, 3, 5, 2, 0, 1],
                                 [4, 5, 1, 2, 0, 3],
                                 [3, 5, 1, 0, 4, 2],
                                 [4, 5, 3, 1, 2, 0],
                                 [2, 1, 5, 4, 0, 3],
                                 [4, 1, 0, 5, 2, 3],
                                 [1, 2, 5, 4, 0, 3],
                                 [5, 4, 0, 1, 3, 2],
                                 [3, 0, 1, 5, 4, 2],
                                 [5, 0, 2, 3, 1, 4]], dtype=np.intp)

        ym_normalized = ym/normym
        return x_data, perm_order, xmean, normxm, ym_normalized

    def _assert_perm_pearsonr_condensed(self, func, x_data, perm_order, xmean,
                                        normxm, ym_normalized):
        x_flat = squareform(x_data, force='tovector', checks=False)
        permuted_stats = np.empty(len(perm_order), dtype=x_flat.dtype)
        func(x_flat, perm_order, xmean, normxm, ym_normalized, permuted_stats)
        for i in range(len(perm_order)):
            exp_res = self._compute_perf_one(x_data, perm_order[i, :],
                                             xmean, normxm, ym_normalized)
            self.assertAlmostEqual(permuted_stats[i], exp_res)

    def test_perm_pearsonr3_cy(self):
        self._assert_perm_pearsonr(
            mantel_perm_pearsonr_cy, *self._perm_pearsonr3_inputs())

    @numba_code
    def test_perm_pearsonr3_nb(self):
        self._assert_perm_pearsonr(
            mantel_mod._mantel_perm_pearsonr_nb,
            *self._perm_pearsonr3_inputs())

    def test_perm_pearsonr6_cy(self):
        self._assert_perm_pearsonr(
            mantel_perm_pearsonr_cy, *self._perm_pearsonr6_inputs())

    @numba_code
    def test_perm_pearsonr6_nb(self):
        self._assert_perm_pearsonr(
            mantel_mod._mantel_perm_pearsonr_nb,
            *self._perm_pearsonr6_inputs())

    def test_perm_pearsonr_full_cy(self):
        self._assert_perm_pearsonr(
            mantel_perm_pearsonr_cy, *self._perm_pearsonr_full_inputs())

    @numba_code
    def test_perm_pearsonr_full_nb(self):
        self._assert_perm_pearsonr(
            mantel_mod._mantel_perm_pearsonr_nb,
            *self._perm_pearsonr_full_inputs())

    def test_perm_pearsonr_condensed_cy(self):
        self._assert_perm_pearsonr_condensed(
            mantel_perm_pearsonr_condensed_cy,
            *self._perm_pearsonr_full_inputs())

    @numba_code
    def test_perm_pearsonr_condensed_nb(self):
        self._assert_perm_pearsonr_condensed(
            mantel_mod._mantel_perm_pearsonr_condensed_nb,
            *self._perm_pearsonr_full_inputs())

    def _condensed_nb_inputs(self, n, n_perm, dtype=np.float64):
        rng = np.random.default_rng(0)
        x_flat = rng.random(n * (n - 1) // 2).astype(dtype)
        y_flat = x_flat + rng.random(len(x_flat))
        xmean = x_flat.mean()
        normxm = np.linalg.norm(x_flat - xmean)
        ym = y_flat - y_flat.mean()
        perm_order = np.stack(
            [np.arange(n)] + [rng.permutation(n) for _ in range(n_perm - 1)]
        ).astype(np.intp)
        return x_flat, perm_order, xmean, normxm, ym / np.linalg.norm(ym)

    def _assert_condensed_nb_matches_cy(self, n, n_perm, dtype=np.float64, atol=1e-12):
        x_flat, perm_order, xmean, normxm, ym_norm = self._condensed_nb_inputs(
            n, n_perm, dtype)
        exp = np.empty(n_perm)
        mantel_perm_pearsonr_cy(
            squareform(x_flat.astype(np.float64)), perm_order, xmean, normxm,
            ym_norm, exp)
        obs = np.empty(n_perm)
        mantel_mod._mantel_perm_pearsonr_condensed_nb(
            x_flat, perm_order, xmean, normxm, ym_norm, obs)
        npt.assert_allclose(obs, exp, rtol=0, atol=atol)

    @numba_code
    def test_perm_pearsonr_condensed_nb_panels(self):
        # n below, at, just above, and across multiple panel heights.
        for n in (3, 31, 32, 33, 64, 70):
            for n_perm in (1, 10):
                with self.subTest(n=n, n_perm=n_perm):
                    self._assert_condensed_nb_matches_cy(n, n_perm)

    @numba_code
    def test_perm_pearsonr_condensed_nb_f32(self):
        # With NUMBA_DISABLE_JIT the arithmetic runs in float32.
        self._assert_condensed_nb_matches_cy(70, 10, np.float32, atol=1e-6)

    @numba_code
    def test_pearson_flat_engine_numba_matches_cython(self):
        y_flat = self.miny_dm.condensed_form()

        for x in (self.minx_dm, self.minx_cond):
            # The numba and cython engines should agree for the same input
            # matrix and permutation seed.
            obs = mantel_mod._mantel_stats_pearson_flat(
                x, y_flat, 3, seed=0, engine="numba")
            exp = mantel_mod._mantel_stats_pearson_flat(
                x, y_flat, 3, seed=0, engine="cython")

            self.assertAlmostEqual(obs[0], exp[0])
            self.assertAlmostEqual(obs[1], exp[1])
            npt.assert_allclose(obs[2], exp[2])

    @numba_code
    def test_engine_fast_is_accepted(self):
        # mantel's two engines agree bit for bit at every size tried, so this
        # cannot tell which one ran; it checks that "fast" is plumbed through
        # and returns the same answer. Which engine "fast" resolves to is
        # covered directly in skbio/tests/test_config.py.
        obs = mantel(self.minx_dm, self.miny_dm, permutations=99, seed=0,
                     engine="fast")
        exp = mantel(self.minx_dm, self.miny_dm, permutations=99, seed=0,
                     engine="numba")
        self.assertEqual(obs[0], exp[0])
        self.assertEqual(obs[1], exp[1])

    @skipIf(mantel_mod.NUMBA_AVAILABLE, "covers the branch taken when numba is absent")
    def test_engine_fast_is_cython_without_numba(self):
        # The counterpart to test_engine_fast_is_accepted above. Without numba
        # installed, "fast" resolves to "cython" and runs the exact same
        # cython call as engine="cython". That is why this one is exact: not
        # because mantel's two engines happen to agree, but because only one
        # engine is involved at all.
        obs = mantel(self.minx_dm, self.miny_dm, permutations=99, seed=0,
                     engine="fast")
        exp = mantel(self.minx_dm, self.miny_dm, permutations=99, seed=0,
                     engine="cython")
        self.assertEqual(obs[0], exp[0])
        self.assertEqual(obs[1], exp[1])

    def test_bad_engine_raises_for_all_methods(self):
        # An unsupported engine is rejected up front, regardless of method
        # (including kendalltau, which has no numba path).
        for method in ("pearson", "spearman", "kendalltau"):
            with self.assertRaisesRegex(ValueError, "engine='julia' is not supported"):
                mantel(self.minx_dm, self.miny_dm, method=method,
                       permutations=0, engine="julia")

    def test_pearsonr_full(self):
        """
        Compare the optimized version of pearson mantel
        with the naive loop implementation
        """
        x = DistanceMatrix.read(get_data_path('dm2.txt'))
        y = DistanceMatrix.read(get_data_path('dm3.txt'))

        num_perms = 12

        rng = np.random.default_rng(0)
        orig_stat_fast, comp_stat, permuted_stats_fast = \
            _mantel_stats_pearson(x, y, num_perms, seed=rng)

        # compute the traditional way
        rng = np.random.default_rng(0)
        x_flat = x.condensed_form()
        y_flat = y.condensed_form()

        orig_stat = pearsonr(x_flat, y_flat)[0]

        perm_gen = (pearsonr(x.permute(condensed=True, seed=rng), y_flat)[0]
                    for _ in range(num_perms))
        permuted_stats = np.fromiter(perm_gen, float,
                                     count=num_perms)

        self.assertAlmostEqual(orig_stat_fast, orig_stat)
        for i in range(num_perms):
            self.assertAlmostEqual(permuted_stats_fast[i],
                                   permuted_stats[i])

    def test_spearmanr_full(self):
        """
        Compare the optimized version of spearman mantel
        with the naive loop implementation
        """
        x = DistanceMatrix.read(get_data_path('dm2.txt'))
        y = DistanceMatrix.read(get_data_path('dm3.txt'))

        num_perms = 12

        rng = np.random.default_rng(0)
        orig_stat_fast, comp_stat, permuted_stats_fast = \
            _mantel_stats_spearman(x, y, num_perms, seed=rng)

        # compute the traditional way
        rng = np.random.default_rng(0)
        x_flat = x.condensed_form()
        y_flat = y.condensed_form()

        orig_stat = spearmanr(x_flat, y_flat)[0]

        perm_gen = (spearmanr(x.permute(condensed=True, seed=rng), y_flat)[0]
                    for _ in range(num_perms))
        permuted_stats = np.fromiter(perm_gen, float,
                                     count=num_perms)

        self.assertAlmostEqual(orig_stat_fast, orig_stat)
        for i in range(num_perms):
            self.assertAlmostEqual(permuted_stats_fast[i],
                                   permuted_stats[i])


class MantelTests(MantelTestData):
    """Results were verified with R 3.1.0 and vegan 2.0-10 (vegan::mantel).

    vegan::mantel performs a one-sided (greater) test and does not have the
    option to specify different alternative hypotheses. In order to test the
    other alternative hypotheses, I modified vegan::mantel to perform the
    appropriate test, source()'d the file and verified the output.

    """

    def setUp(self):
        super(MantelTests, self).setUp()

        self.methods = ('pearson', 'spearman', 'kendalltau')
        self.alternatives = ('two-sided', 'greater', 'less')

        # No variation in distances. Taken from Figure 10.20(b), pg. 603 in L&L
        # 3rd edition. Their example is 4x4 but using 3x3 here for easy
        # comparison to the minimal dataset above.
        self.no_variation = [[0, 0.667, 0.667],
                             [0.667, 0, 0.667],
                             [0.667, 0.667, 0]]

        # This second dataset is derived from vegan::mantel's example dataset.
        # The "veg" distance matrix contains Bray-Curtis distances derived from
        # the varespec data (named "veg.dist" in the example). The "env"
        # distance matrix contains Euclidean distances derived from scaled
        # varechem data (named "env.dist" in the example).
        self.veg_dm_vegan = np.loadtxt(
            get_data_path('mantel_veg_dm_vegan.txt'))
        self.env_dm_vegan = np.loadtxt(
            get_data_path('mantel_env_dm_vegan.txt'))

        # Expected test statistic when comparing x and y with method='pearson'.
        self.exp_x_vs_y = 0.7559289

        # Expected test statistic when comparing x and z with method='pearson'.
        self.exp_x_vs_z = -0.9897433

    def assert_mantel_almost_equal(self, left, right):
        # p-value is a count based on comparing two real value
        # it is thus very sensitive to minor rounding errors
        # When counts are rare, that may make huge proportional error
        # se we have to keep that number high for proper "almost" comparison
        self.assertAlmostEqual(left[0], right[0])
        npt.assert_almost_equal(left[1] + 0.5,
                                right[1] + 0.5,
                                decimal=2)
        self.assertEqual(left[2], right[2])

    def test_statistic_same_across_alternatives_and_permutations(self):
        # Varying permutations and alternative hypotheses shouldn't affect the
        # computed test statistics.
        for n in (0, 99, 999):
            for alt in self.alternatives:
                for method, exp in (('pearson', self.exp_x_vs_y),
                                    ('spearman', 0.5),
                                    ('kendalltau', 0.33333333333333337)):
                    obs = mantel(self.minx, self.miny, method=method,
                                 permutations=n, alternative=alt)[0]
                    self.assertAlmostEqual(obs, exp)

    def test_comparing_same_matrices(self):
        for method in self.methods:
            obs = mantel(self.minx, self.minx, method=method)[0]
            self.assertAlmostEqual(obs, 1)

            obs = mantel(self.miny, self.miny, method=method)[0]
            self.assertAlmostEqual(obs, 1)

    def test_negative_correlation(self):
        for method, exp in (('pearson', self.exp_x_vs_z), ('spearman', -1)):
            obs = mantel(self.minx, self.minz, method=method)[0]
            self.assertAlmostEqual(obs, exp)

    def test_zero_permutations(self):
        for alt in self.alternatives:
            for method, exp in (('pearson', self.exp_x_vs_y),
                                ('spearman', 0.5),
                                ('kendalltau', 0.33333333333333337)):
                obs = mantel(self.minx, self.miny, permutations=0,
                             method=method, alternative=alt)
                self.assertAlmostEqual(obs[0], exp)
                npt.assert_equal(obs[1], np.nan)
                self.assertEqual(obs[2], 3)

                # swapping order of matrices should give same result
                obs = mantel(self.miny, self.minx, permutations=0,
                             method=method, alternative=alt)
                self.assertAlmostEqual(obs[0], exp)
                npt.assert_equal(obs[1], np.nan)
                self.assertEqual(obs[2], 3)

    def test_distance_matrix_instances_as_input(self):
        # Matrices with all matching IDs in the same order.
        obs = mantel(self.minx_dm, self.miny_dm, alternative='less', seed=0)

        self.assert_mantel_almost_equal(obs, [self.exp_x_vs_y, 0.843, 3])

    def test_distance_matrix_instances_with_reordering_and_nonmatching(self):
        x = self.minx_dm_extra.filter(['1', '0', 'foo', '2'])
        y = self.miny_dm.filter(['0', '2', '1'])

        # strict=True should disallow IDs that aren't found in both matrices
        with self.assertRaises(ValueError):
            mantel(x, y, alternative='less', strict=True)

        # strict=False should ignore IDs that aren't found in both matrices
        obs = mantel(x, y, alternative='less', strict=False, seed=0)

        self.assert_mantel_almost_equal(obs, [self.exp_x_vs_y, 0.843, 3])

    def test_distance_matrix_instances_with_lookup(self):
        self.minx_dm.ids = ('a', 'b', 'c')
        self.miny_dm.ids = ('d', 'e', 'f')
        lookup = {'a': 'A', 'b': 'B', 'c': 'C',
                  'd': 'A', 'e': 'B', 'f': 'C'}

        obs = mantel(self.minx_dm, self.miny_dm, alternative='less',
                     lookup=lookup, seed=0)
        self.assert_mantel_almost_equal(obs, [self.exp_x_vs_y, 0.843, 3])

    def test_one_sided_greater(self):
        obs = mantel(self.minx, self.miny, alternative='greater', seed=0)
        self.assertAlmostEqual(obs[0], self.exp_x_vs_y)
        self.assertAlmostEqual(obs[1], 0.319)
        self.assertEqual(obs[2], 3)

        obs = mantel(self.minx, self.minx, alternative='greater', seed=0)
        self.assert_mantel_almost_equal(obs, [1, 0.172, 3])

    def test_one_sided_less(self):
        # no need to seed here as permuted test statistics will all be less
        # than or equal to the observed test statistic (1.0)
        for method in self.methods:
            obs = mantel(self.minx, self.minx, method=method,
                         alternative='less')
            npt.assert_almost_equal(obs, (1, 1, 3))

        obs = mantel(self.minx, self.miny, alternative='less', seed=0)
        self.assert_mantel_almost_equal(obs, [self.exp_x_vs_y, 0.843, 3])

        obs = mantel(self.minx, self.minz, alternative='less', seed=0)
        self.assert_mantel_almost_equal(obs, [self.exp_x_vs_z, 0.172, 3])

    def test_two_sided(self):
        obs = mantel(self.minx, self.minx, method='spearman',
                     alternative='two-sided', seed=0)
        self.assert_mantel_almost_equal(obs, [1.0, 0.347, 3])

        obs = mantel(self.minx, self.miny, method='spearman',
                     alternative='two-sided', seed=0)
        self.assert_mantel_almost_equal(obs, [0.5, 1.0, 3])

        obs = mantel(self.minx, self.minz, method='spearman',
                     alternative='two-sided', seed=0)
        self.assert_mantel_almost_equal(obs, [-1, 0.347, 3])

    def test_vegan_example(self):
        # pearson
        obs = mantel(self.veg_dm_vegan, self.env_dm_vegan,
                     alternative='greater', seed=0)
        self.assert_mantel_almost_equal(obs, [0.3047454, 0.002, 24])

        # spearman
        obs = mantel(self.veg_dm_vegan, self.env_dm_vegan,
                     alternative='greater', method='spearman', seed=0)
        self.assert_mantel_almost_equal(obs, [0.283791, 0.003, 24])

    def test_no_variation_pearson(self):
        exp = (np.nan, np.nan, 3)
        for alt in self.alternatives:
            # test one or both inputs having no variation in their
            # distances
            for x, y in (
                (self.miny, self.no_variation),
                (self.no_variation, self.miny),
                (self.no_variation, self.no_variation),
            ):
                with self.assertWarns(ConstantInputWarning):
                    obs = mantel(x, y, method='pearson', alternative=alt)
                npt.assert_equal(obs, exp)

    def test_no_variation_spearman(self):
        exp = (np.nan, np.nan, 3)
        for alt in self.alternatives:
            for x, y in (
                (self.miny, self.no_variation),
                (self.no_variation, self.miny),
                (self.no_variation, self.no_variation),
            ):
                with self.assertWarns(ConstantInputWarning):
                    obs = mantel(x, y, method='spearman', alternative=alt)
                npt.assert_equal(obs, exp)

    def test_no_side_effects(self):
        minx = np.asarray(self.minx, dtype='float')
        miny = np.asarray(self.miny, dtype='float')

        minx_copy = np.copy(minx)
        miny_copy = np.copy(miny)

        mantel(minx, miny)

        # Make sure we haven't modified the input.
        npt.assert_equal(minx, minx_copy)
        npt.assert_equal(miny, miny_copy)

    def test_near_constant(self):
        noise = 1e-15
        mat = np.array(self.no_variation)
        mat[0, 1] += noise
        mat[1, 0] += noise
        with self.assertWarns(NearConstantInputWarning) as context:
            mantel(mat, mat, method="pearson")

    def test_fortran_matrix(self):
        mat = np.asfortranarray(self.minx)
        obs = mantel(mat, mat, method="pearson")[0]
        self.assertAlmostEqual(obs, 1)

    def test_invalid_distance_matrix(self):
        # Single asymmetric, non-hollow distance matrix.
        with self.assertRaises(PairwiseMatrixError):
            mantel([[1, 2], [3, 4]], [[0, 0], [0, 0]])

        # Two asymmetric distance matrices.
        with self.assertRaises(DistanceMatrixError):
            mantel([[0, 2], [3, 0]], [[0, 1], [0, 0]])

    def test_invalid_input(self):
        # invalid correlation method
        with self.assertRaises(ValueError):
            mantel([[1]], [[1]], method='brofist')

        # invalid permutations
        with self.assertRaises(ValueError):
            mantel([[1]], [[1]], permutations=-1)

        # invalid alternative
        with self.assertRaises(ValueError):
            mantel([[1]], [[1]], alternative='no cog yay')

        # too small dms
        with self.assertRaises(ValueError):
            mantel([[0, 3], [3, 0]], [[0, 2], [2, 0]])

    def test_validate_false_skips_distance_matrix_validation(self):
        # Regression test for issue #1581: floating-point rounding asymmetry
        # in array_like inputs raises DistanceMatrixError by default, but can
        # be bypassed with validate=False without pre-wrapping DistanceMatrix.
        x_asym = np.array([
            [0.0, 1.2, 1.3],
            [1.2, 0.0, 2.2000000001],
            [1.3, 2.2, 0.0],
        ])
        y_sym = np.array([
            [0.0, 0.5, 0.8],
            [0.5, 0.0, 0.3],
            [0.8, 0.3, 0.0],
        ])

        with self.assertRaises(DistanceMatrixError):
            mantel(x_asym, y_sym, permutations=0)

        x_dm = DistanceMatrix(x_asym, validate=False)
        y_dm = DistanceMatrix(y_sym, validate=False)
        for method in ("pearson", "spearman", "kendalltau"):
            obs = mantel(x_asym, y_sym, method=method, permutations=9,
                         seed=42, validate=False)
            exp = mantel(x_dm, y_dm, method=method, permutations=9, seed=42)
            self.assertAlmostEqual(obs[0], exp[0])
            self.assertEqual(obs[1], exp[1])
            self.assertEqual(obs[2], exp[2])

        with self.assertRaises(DistanceMatrixError):
            pwmantel((x_asym, y_sym), permutations=0)

        pw_obs = pwmantel((x_asym, y_sym), labels=("x", "y"),
                          permutations=9, seed=42, validate=False)
        pw_exp = pwmantel((x_dm, y_dm), labels=("x", "y"),
                          permutations=9, seed=42)
        assert_data_frame_almost_equal(pw_obs, pw_exp)


class PairwiseMantelTests(MantelTestData):
    def setUp(self):
        super(PairwiseMantelTests, self).setUp()

        self.min_dms = (self.minx_dm, self.miny_dm, self.minz_dm)

        self.exp_results_minimal = pd.read_csv(
            get_data_path('pwmantel_exp_results_minimal.txt'),
            sep='\t',
            index_col=(0, 1)
        )
        _data_frame_to_default_int_type(self.exp_results_minimal)

        self.exp_results_minimal_with_labels = pd.read_csv(
            get_data_path('pwmantel_exp_results_minimal_with_labels.txt'),
            sep='\t',
            index_col=(0, 1)
        )
        _data_frame_to_default_int_type(self.exp_results_minimal_with_labels)

        self.exp_results_duplicate_dms = pd.read_csv(
            get_data_path('pwmantel_exp_results_duplicate_dms.txt'),
            sep='\t',
            index_col=(0, 1)
        )
        _data_frame_to_default_int_type(self.exp_results_duplicate_dms)

        self.exp_results_na_p_value = pd.read_csv(
            get_data_path('pwmantel_exp_results_na_p_value.txt'),
            sep='\t',
            index_col=(0, 1)
        )
        _data_frame_to_default_int_type(self.exp_results_na_p_value)

        self.exp_results_reordered_distance_matrices = pd.read_csv(
            get_data_path('pwmantel_exp_results_reordered_distance_matrices.txt'),
            sep='\t',
            index_col=(0, 1)
        )
        _data_frame_to_default_int_type(self.exp_results_reordered_distance_matrices)

        self.exp_results_dm_dm2 = pd.read_csv(
            get_data_path('pwmantel_exp_results_dm_dm2.txt'),
            sep='\t', index_col=(0, 1))

        self.exp_results_all_dms = pd.read_csv(
            get_data_path('pwmantel_exp_results_all_dms.txt'),
            sep='\t', index_col=(0, 1))

    def assert_pwmantel_almost_equal(self, left, right):
        # p-value is a count based on comparing two real value
        # it is thus very sensitive to minor rounding errors
        # When counts are rare, that may make huge proportional error
        # se we have to keep that number high for proper "almost" comparison

        # stats use the normal precision
        npt.assert_almost_equal(left.values[:, 0], right.values[:, 0])
        # p-values use modified check
        npt.assert_almost_equal(left.values[:, 1] + 0.5,
                                right.values[:, 1] + 0.5,
                                decimal=2)

    def test_minimal_compatible_input(self):
        # Matrices are already in the correct order and have matching IDs.
        # input as DistanceMatrix instances
        obs = pwmantel(self.min_dms, alternative='greater', seed=42)
        assert_data_frame_almost_equal(obs, self.exp_results_minimal)

        # input as array_like
        obs = pwmantel((self.minx, self.miny, self.minz),
                       alternative='greater', seed=42)
        assert_data_frame_almost_equal(obs, self.exp_results_minimal)

    def test_minimal_compatible_input_with_labels(self):
        obs = pwmantel(self.min_dms, alternative='greater',
                       labels=('minx', 'miny', 'minz'), seed=42)
        assert_data_frame_almost_equal(
            obs,
            self.exp_results_minimal_with_labels)

    def test_duplicate_dms(self):
        obs = pwmantel((self.minx_dm, self.minx_dm, self.minx_dm),
                       alternative='less', seed=42)
        assert_data_frame_almost_equal(obs, self.exp_results_duplicate_dms)

    def test_na_p_value(self):
        obs = pwmantel((self.miny_dm, self.minx_dm), method='spearman',
                       permutations=0, seed=42)
        assert_data_frame_almost_equal(obs, self.exp_results_na_p_value)

    def test_reordered_distance_matrices(self):
        # Matrices have matching IDs but they all have different ordering.
        x = self.minx_dm.filter(['1', '0', '2'])
        y = self.miny_dm.filter(['0', '2', '1'])
        z = self.minz_dm.filter(['1', '2', '0'])

        obs = pwmantel((x, y, z), alternative='greater', seed=42)
        assert_data_frame_almost_equal(
            obs,
            self.exp_results_reordered_distance_matrices)

    def test_strict(self):
        # Matrices have some matching and nonmatching IDs, with different
        # ordering.
        x = self.minx_dm_extra.filter(['1', '0', 'foo', '2'])
        y = self.miny_dm.filter(['0', '2', '1'])
        z = self.minz_dm_extra.filter(['bar', '1', '2', '0'])

        # strict=False should discard IDs that aren't found in both matrices
        obs = pwmantel((x, y, z), alternative='greater', strict=False, seed=42)
        assert_data_frame_almost_equal(
            obs,
            self.exp_results_reordered_distance_matrices)

    def test_id_lookup(self):
        # Matrices have mismatched IDs but a lookup is provided.
        self.minx_dm_extra.ids = ['a', 'b', 'c', 'foo']
        self.minz_dm_extra.ids = ['d', 'e', 'f', 'bar']
        lookup = {'a': '0', 'b': '1', 'c': '2', 'foo': 'foo',
                  'd': '0', 'e': '1', 'f': '2', 'bar': 'bar',
                  '0': '0', '1': '1', '2': '2'}

        x = self.minx_dm_extra.filter(['b', 'a', 'foo', 'c'])
        y = self.miny_dm.filter(['0', '2', '1'])
        z = self.minz_dm_extra.filter(['bar', 'e', 'f', 'd'])

        x_copy = x.copy()
        y_copy = y.copy()
        z_copy = z.copy()

        obs = pwmantel((x, y, z), alternative='greater', strict=False,
                       lookup=lookup, seed=42)

        assert_data_frame_almost_equal(
            obs,
            self.exp_results_reordered_distance_matrices)

        # Make sure the inputs aren't modified.
        self.assertEqual(x, x_copy)
        self.assertEqual(y, y_copy)
        self.assertEqual(z, z_copy)

    def test_too_few_dms(self):
        with self.assertRaises(ValueError):
            pwmantel([self.miny_dm])

    def test_wrong_number_of_labels(self):
        with self.assertRaises(ValueError):
            pwmantel(self.min_dms, labels=['foo', 'bar'])

    def test_duplicate_labels(self):
        with self.assertRaises(ValueError):
            pwmantel(self.min_dms, labels=['foo', 'bar', 'foo'])

    def test_mixed_input_types(self):
        # DistanceMatrix, DistanceMatrix, array_like
        with self.assertRaises(TypeError):
            pwmantel((self.miny_dm, self.minx_dm, self.minz))

    def test_filepaths_as_input(self):
        dms = [
            get_data_path('dm.txt'),
            get_data_path('dm2.txt'),
        ]
        obs = pwmantel(dms, seed=42)
        self.assert_pwmantel_almost_equal(obs, self.exp_results_dm_dm2)

    def test_many_filepaths_as_input(self):
        dms = [
            get_data_path('dm2.txt'),
            get_data_path('dm.txt'),
            get_data_path('dm4.txt'),
            get_data_path('dm3.txt')
        ]
        obs = pwmantel(dms, seed=42)
        self.assert_pwmantel_almost_equal(obs, self.exp_results_all_dms)


class OrderDistanceMatricesTests(MantelTestData):
    def setUp(self):
        super(OrderDistanceMatricesTests, self).setUp()

    def test_array_like_input(self):
        obs = _order_dms(self.minx, self.miny)
        self.assertEqual(obs, (self.minx_dm, self.miny_dm))

    def test_reordered_distance_matrices(self):
        # All matching IDs but with different orderings.
        x = self.minx_dm.filter(['1', '0', '2'])
        y = self.miny_dm.filter(['0', '2', '1'])

        exp = (x, y.filter(['1', '0', '2']))
        obs = _order_dms(x, y)
        self.assertEqual(obs, exp)

    def test_reordered_and_nonmatching_distance_matrices(self):
        # Some matching and nonmatching IDs, with different ordering.
        x = self.minx_dm_extra.filter(['1', '0', 'foo', '2'])
        z = self.minz_dm_extra.filter(['bar', '0', '2', '1'])

        exp = (x.filter(['1', '0', '2']), z.filter(['1', '0', '2']))
        obs = _order_dms(x, z, strict=False)
        self.assertEqual(obs, exp)

    def test_id_lookup(self):
        # Matrices have mismatched IDs but a lookup is provided.
        self.minx_dm_extra.ids = ['a', 'b', 'c', 'foo']
        self.minz_dm_extra.ids = ['d', 'e', 'f', 'bar']
        lookup = {'a': '0', 'b': '1', 'c': '2', 'foo': 'foo',
                  'd': '0', 'e': '1', 'f': '2', 'bar': 'bar'}

        x = self.minx_dm_extra.filter(['b', 'a', 'foo', 'c'])
        z = self.minz_dm_extra.filter(['bar', 'e', 'f', 'd'])

        x_copy = x.copy()
        z_copy = z.copy()

        exp = (self.minx_dm.filter(['1', '0', '2']),
               self.minz_dm.filter(['1', '0', '2']))
        obs = _order_dms(x, z, strict=False, lookup=lookup)
        self.assertEqual(obs, exp)

        # Make sure the inputs aren't modified.
        self.assertEqual(x, x_copy)
        self.assertEqual(z, z_copy)

    def test_lookup_with_array_like(self):
        lookup = {'0': 'a', '1': 'b', '2': 'c'}
        with self.assertRaises(ValueError):
            _order_dms(self.minx, self.miny, lookup=lookup)

    def test_shape_mismatch(self):
        with self.assertRaises(ValueError):
            _order_dms(self.minx, [[0, 2], [2, 0]])

    def test_missing_ids_in_lookup(self):
        # Mapping for '1' is missing. Should get an error while remapping IDs
        # for the first distance matrix.
        lookup = {'0': 'a', '2': 'c'}

        with self.assertRaisesRegex(KeyError, r"first.*(x).*'1'\"$"):
            _order_dms(self.minx_dm, self.miny_dm, lookup=lookup)

        # Mapping for 'bar' is missing. Should get an error while remapping IDs
        # for the second distance matrix.
        lookup = {'0': 'a', '1': 'b', '2': 'c',
                  'foo': 'a', 'baz': 'c'}
        self.miny_dm.ids = ('foo', 'bar', 'baz')

        with self.assertRaisesRegex(KeyError, r"second.*(y).*'bar'\"$"):
            _order_dms(self.minx_dm, self.miny_dm, lookup=lookup)

    def test_nonmatching_ids_strict_true(self):
        with self.assertRaises(ValueError):
            _order_dms(self.minx_dm, self.minz_dm_extra, strict=True)

    def test_no_matching_ids(self):
        self.minx_dm.ids = ['foo', 'bar', 'baz']
        self.miny_dm.ids = ['a', 'b', 'c']

        with self.assertRaises(ValueError):
            _order_dms(self.minx_dm, self.miny_dm, strict=False)

    def test_mixed_input_types(self):
        with self.assertRaises(TypeError):
            _order_dms(self.minx, self.minz_dm)

        with self.assertRaises(TypeError):
            _order_dms(self.minz_dm, self.minx)


class MantelCondensedTests(TestCase):
    """Test that mantel works identically with condensed and full matrices."""
    
    def setUp(self):
        """Set up test data in both full and condensed forms."""
        # Small 3x3 matrices
        self.small_x = [[0, 1, 2],
                        [1, 0, 3],
                        [2, 3, 0]]
        self.small_y = [[0, 2, 7],
                        [2, 0, 6],
                        [7, 6, 0]]
        
        # Medium 5x5 matrices
        self.medium_x = [[0, 1, 2, 3, 4],
                         [1, 0, 5, 6, 7],
                         [2, 5, 0, 8, 9],
                         [3, 6, 8, 0, 10],
                         [4, 7, 9, 10, 0]]
        self.medium_y = [[0, 2, 4, 6, 8],
                         [2, 0, 3, 5, 7],
                         [4, 3, 0, 9, 11],
                         [6, 5, 9, 0, 13],
                         [8, 7, 11, 13, 0]]
        
        # Floating point matrices
        self.float_x = [[0.0, 0.5, 0.75],
                        [0.5, 0.0, 0.25],
                        [0.75, 0.25, 0.0]]
        self.float_y = [[0.0, 1.5, 2.25],
                        [1.5, 0.0, 1.75],
                        [2.25, 1.75, 0.0]]
        
        # Fixed seed for reproducible tests
        self.seed = 42
        self.n_perms = 99

    def test_small_matrices_pearson(self):
        """Test small 3x3 matrices with Pearson correlation."""
        # Full form
        x_full = DistanceMatrix(self.small_x)
        y_full = DistanceMatrix(self.small_y)
        stat_full, p_full, n_full = mantel(
            x_full, y_full, method='pearson', 
            permutations=self.n_perms, seed=self.seed
        )
        
        # Condensed form
        x_cond = DistanceMatrix(self.small_x, condensed=True)
        y_cond = DistanceMatrix(self.small_y, condensed=True)
        stat_cond, p_cond, n_cond = mantel(
            x_cond, y_cond, method='pearson',
            permutations=self.n_perms, seed=self.seed
        )
        
        # Results should be identical
        self.assertAlmostEqual(stat_full, stat_cond, places=10,
                              msg="Correlation coefficients differ")
        self.assertAlmostEqual(p_full, p_cond, places=10,
                              msg="P-values differ")
        self.assertEqual(n_full, n_cond,
                        msg="Sample sizes differ")

    def test_medium_matrices_pearson(self):
        """Test medium 5x5 matrices with Pearson correlation."""
        # Full form
        x_full = DistanceMatrix(self.medium_x)
        y_full = DistanceMatrix(self.medium_y)
        stat_full, p_full, n_full = mantel(
            x_full, y_full, method='pearson',
            permutations=self.n_perms, seed=self.seed
        )
        
        # Condensed form
        x_cond = DistanceMatrix(self.medium_x, condensed=True)
        y_cond = DistanceMatrix(self.medium_y, condensed=True)
        stat_cond, p_cond, n_cond = mantel(
            x_cond, y_cond, method='pearson',
            permutations=self.n_perms, seed=self.seed
        )
        
        # Results should be identical
        self.assertAlmostEqual(stat_full, stat_cond, places=10)
        self.assertAlmostEqual(p_full, p_cond, places=10)
        self.assertEqual(n_full, n_cond)

    def test_floating_point_matrices_pearson(self):
        """Test floating point matrices with Pearson correlation."""
        # Full form
        x_full = DistanceMatrix(self.float_x)
        y_full = DistanceMatrix(self.float_y)
        stat_full, p_full, n_full = mantel(
            x_full, y_full, method='pearson',
            permutations=self.n_perms, seed=self.seed
        )
        
        # Condensed form
        x_cond = DistanceMatrix(self.float_x, condensed=True)
        y_cond = DistanceMatrix(self.float_y, condensed=True)
        stat_cond, p_cond, n_cond = mantel(
            x_cond, y_cond, method='pearson',
            permutations=self.n_perms, seed=self.seed
        )
        
        # Results should be identical
        self.assertAlmostEqual(stat_full, stat_cond, places=10)
        self.assertAlmostEqual(p_full, p_cond, places=10)
        self.assertEqual(n_full, n_cond)

    def test_small_matrices_spearman(self):
        """Test small 3x3 matrices with Spearman correlation."""
        # Full form
        x_full = DistanceMatrix(self.small_x)
        y_full = DistanceMatrix(self.small_y)
        stat_full, p_full, n_full = mantel(
            x_full, y_full, method='spearman',
            permutations=self.n_perms, seed=self.seed
        )
        
        # Condensed form
        x_cond = DistanceMatrix(self.small_x, condensed=True)
        y_cond = DistanceMatrix(self.small_y, condensed=True)
        stat_cond, p_cond, n_cond = mantel(
            x_cond, y_cond, method='spearman',
            permutations=self.n_perms, seed=self.seed
        )
        
        # Results should be identical
        self.assertAlmostEqual(stat_full, stat_cond, places=10)
        self.assertAlmostEqual(p_full, p_cond, places=10)
        self.assertEqual(n_full, n_cond)

    def test_mixed_formats_x_condensed_y_full(self):
        """Test with x condensed and y full."""
        x_cond = DistanceMatrix(self.small_x, condensed=True)
        y_full = DistanceMatrix(self.small_y)
        stat_mixed, p_mixed, n_mixed = mantel(
            x_cond, y_full, method='pearson',
            permutations=self.n_perms, seed=self.seed
        )
        
        # Compare to both condensed
        x_cond2 = DistanceMatrix(self.small_x, condensed=True)
        y_cond = DistanceMatrix(self.small_y, condensed=True)
        stat_cond, p_cond, n_cond = mantel(
            x_cond2, y_cond, method='pearson',
            permutations=self.n_perms, seed=self.seed
        )
        
        self.assertAlmostEqual(stat_mixed, stat_cond, places=10)
        self.assertAlmostEqual(p_mixed, p_cond, places=10)
        self.assertEqual(n_mixed, n_cond)

    def test_mixed_formats_x_full_y_condensed(self):
        """Test with x full and y condensed."""
        x_full = DistanceMatrix(self.small_x)
        y_cond = DistanceMatrix(self.small_y, condensed=True)
        stat_mixed, p_mixed, n_mixed = mantel(
            x_full, y_cond, method='pearson',
            permutations=self.n_perms, seed=self.seed
        )
        
        # Compare to both full
        x_full2 = DistanceMatrix(self.small_x)
        y_full = DistanceMatrix(self.small_y)
        stat_full, p_full, n_full = mantel(
            x_full2, y_full, method='pearson',
            permutations=self.n_perms, seed=self.seed
        )
        
        self.assertAlmostEqual(stat_mixed, stat_full, places=10)
        self.assertAlmostEqual(p_mixed, p_full, places=10)
        self.assertEqual(n_mixed, n_full)

    def test_alternative_hypotheses_two_sided(self):
        """Test two-sided alternative with condensed matrices."""
        x_full = DistanceMatrix(self.small_x)
        y_full = DistanceMatrix(self.small_y)
        stat_full, p_full, _ = mantel(
            x_full, y_full, alternative='two-sided',
            permutations=self.n_perms, seed=self.seed
        )
        
        x_cond = DistanceMatrix(self.small_x, condensed=True)
        y_cond = DistanceMatrix(self.small_y, condensed=True)
        stat_cond, p_cond, _ = mantel(
            x_cond, y_cond, alternative='two-sided',
            permutations=self.n_perms, seed=self.seed
        )
        
        self.assertAlmostEqual(stat_full, stat_cond, places=10)
        self.assertAlmostEqual(p_full, p_cond, places=10)

    def test_alternative_hypotheses_greater(self):
        """Test greater alternative with condensed matrices."""
        x_full = DistanceMatrix(self.small_x)
        y_full = DistanceMatrix(self.small_y)
        stat_full, p_full, _ = mantel(
            x_full, y_full, alternative='greater',
            permutations=self.n_perms, seed=self.seed
        )
        
        x_cond = DistanceMatrix(self.small_x, condensed=True)
        y_cond = DistanceMatrix(self.small_y, condensed=True)
        stat_cond, p_cond, _ = mantel(
            x_cond, y_cond, alternative='greater',
            permutations=self.n_perms, seed=self.seed
        )
        
        self.assertAlmostEqual(stat_full, stat_cond, places=10)
        self.assertAlmostEqual(p_full, p_cond, places=10)

    def test_alternative_hypotheses_less(self):
        """Test less alternative with condensed matrices."""
        x_full = DistanceMatrix(self.small_x)
        y_full = DistanceMatrix(self.small_y)
        stat_full, p_full, _ = mantel(
            x_full, y_full, alternative='less',
            permutations=self.n_perms, seed=self.seed
        )
        
        x_cond = DistanceMatrix(self.small_x, condensed=True)
        y_cond = DistanceMatrix(self.small_y, condensed=True)
        stat_cond, p_cond, _ = mantel(
            x_cond, y_cond, alternative='less',
            permutations=self.n_perms, seed=self.seed
        )
        
        self.assertAlmostEqual(stat_full, stat_cond, places=10)
        self.assertAlmostEqual(p_full, p_cond, places=10)

    def test_zero_permutations(self):
        """Test with zero permutations (no significance testing)."""
        x_full = DistanceMatrix(self.small_x)
        y_full = DistanceMatrix(self.small_y)
        stat_full, p_full, _ = mantel(
            x_full, y_full, permutations=0
        )
        
        x_cond = DistanceMatrix(self.small_x, condensed=True)
        y_cond = DistanceMatrix(self.small_y, condensed=True)
        stat_cond, p_cond, _ = mantel(
            x_cond, y_cond, permutations=0
        )
        
        # Correlation should be identical
        self.assertAlmostEqual(stat_full, stat_cond, places=10)
        # P-values should both be NaN
        self.assertTrue(np.isnan(p_full))
        self.assertTrue(np.isnan(p_cond))

    def test_many_permutations(self):
        """Test with many permutations to ensure statistical stability."""
        x_full = DistanceMatrix(self.medium_x)
        y_full = DistanceMatrix(self.medium_y)
        stat_full, p_full, _ = mantel(
            x_full, y_full, permutations=999, seed=self.seed
        )
        
        x_cond = DistanceMatrix(self.medium_x, condensed=True)
        y_cond = DistanceMatrix(self.medium_y, condensed=True)
        stat_cond, p_cond, _ = mantel(
            x_cond, y_cond, permutations=999, seed=self.seed
        )
        
        self.assertAlmostEqual(stat_full, stat_cond, places=10)
        self.assertAlmostEqual(p_full, p_cond, places=10)

    def test_negative_correlation(self):
        """Test matrices with negative correlation."""
        # Create matrices with negative correlation
        x_data = [[0, 1, 5],
                  [1, 0, 4],
                  [5, 4, 0]]
        y_data = [[0, 5, 1],
                  [5, 0, 2],
                  [1, 2, 0]]
        
        x_full = DistanceMatrix(x_data)
        y_full = DistanceMatrix(y_data)
        stat_full, p_full, _ = mantel(
            x_full, y_full, permutations=self.n_perms, seed=self.seed
        )
        
        x_cond = DistanceMatrix(x_data, condensed=True)
        y_cond = DistanceMatrix(y_data, condensed=True)
        stat_cond, p_cond, _ = mantel(
            x_cond, y_cond, permutations=self.n_perms, seed=self.seed
        )
        
        # Verify negative correlation
        self.assertLess(stat_full, 0)
        self.assertLess(stat_cond, 0)
        # Verify they match
        self.assertAlmostEqual(stat_full, stat_cond, places=10)
        self.assertAlmostEqual(p_full, p_cond, places=10)

    def test_perfect_correlation(self):
        """Test identical matrices (perfect correlation)."""
        x_full = DistanceMatrix(self.small_x)
        y_full = DistanceMatrix(self.small_x)  # Same as x
        stat_full, p_full, _ = mantel(
            x_full, y_full, permutations=self.n_perms, seed=self.seed
        )
        
        x_cond = DistanceMatrix(self.small_x, condensed=True)
        y_cond = DistanceMatrix(self.small_x, condensed=True)  # Same as x
        stat_cond, p_cond, _ = mantel(
            x_cond, y_cond, permutations=self.n_perms, seed=self.seed
        )
        
        # Should be perfect correlation
        self.assertAlmostEqual(stat_full, 1.0, places=10)
        self.assertAlmostEqual(stat_cond, 1.0, places=10)
        # Results should match
        self.assertAlmostEqual(stat_full, stat_cond, places=10)
        self.assertAlmostEqual(p_full, p_cond, places=10)

    def test_large_matrix(self):
        """Test with a larger matrix to ensure scalability."""
        # Create a 10x10 matrix
        np.random.seed(42)
        n = 10
        x_data = np.random.rand(n, n)
        x_data = (x_data + x_data.T) / 2  # Make symmetric
        np.fill_diagonal(x_data, 0)  # Make hollow
        
        y_data = np.random.rand(n, n)
        y_data = (y_data + y_data.T) / 2
        np.fill_diagonal(y_data, 0)
        
        x_full = DistanceMatrix(x_data)
        y_full = DistanceMatrix(y_data)
        stat_full, p_full, _ = mantel(
            x_full, y_full, permutations=99, seed=self.seed
        )
        
        x_cond = DistanceMatrix(x_data, condensed=True)
        y_cond = DistanceMatrix(y_data, condensed=True)
        stat_cond, p_cond, _ = mantel(
            x_cond, y_cond, permutations=99, seed=self.seed
        )
        
        self.assertAlmostEqual(stat_full, stat_cond, places=10)
        self.assertAlmostEqual(p_full, p_cond, places=10)

    def test_condensed_form_memory_advantage(self):
        """Verify that condensed form actually uses less memory."""
        n = 100
        np.random.seed(42)
        data = np.random.rand(n, n)
        data = (data + data.T) / 2
        np.fill_diagonal(data, 0)
        
        dm_full = DistanceMatrix(data)
        dm_cond = DistanceMatrix(data, condensed=True)
        
        # Full form should be n x n
        self.assertEqual(dm_full._data.shape, (n, n))
        # Condensed form should be n*(n-1)/2
        expected_cond_size = n * (n - 1) // 2
        self.assertEqual(dm_cond._data.shape, (expected_cond_size,))
        
        # Memory usage: condensed should be approximately half
        full_size = dm_full._data.nbytes
        cond_size = dm_cond._data.nbytes
        self.assertLess(cond_size, full_size / 2 + 1)  # +1 for rounding


class MantelArrayAPITests(TestCase, ArrayAPITestMixin):
    """mantel on DistanceMatrices backed by non-NumPy array-API buffers."""

    def setUp(self):
        def sym(seed):
            g = np.random.default_rng(seed)
            a = g.random((10, 10))
            a = (a + a.T) / 2.0
            np.fill_diagonal(a, 0.0)
            return a
        self.x = sym(2)
        self.y = sym(3)

    @array_backends("numpy", "jax", "torch", "cupy")
    def test_mantel_backends(self, xp, device):
        for method in ("pearson", "spearman"):
            r_ref, p_ref, _ = mantel(
                DistanceMatrix(self.x), DistanceMatrix(self.y),
                method=method, permutations=99, seed=0,
            )
            mx = DistanceMatrix(self.make_array(xp, device, self.x))
            my = DistanceMatrix(self.make_array(xp, device, self.y))
            r, p, _ = mantel(mx, my, method=method, permutations=99, seed=0)
            self.assertAlmostEqual(r, r_ref, places=10)
            self.assertAlmostEqual(p, p_ref, places=10)

    def _check_condensed(self, xp, device, engine):
        # Condensed on both sides, and condensed against full: the device
        # paths must expand the upper-triangle vector, not read it as a matrix.
        cx = DistanceMatrix(self.x).condensed_form()
        cy = DistanceMatrix(self.y).condensed_form()
        for method in ("pearson", "spearman"):
            r_ref, p_ref, _ = mantel(
                DistanceMatrix(self.x), DistanceMatrix(self.y),
                method=method, permutations=99, seed=0,
            )
            mx = DistanceMatrix(self.make_array(xp, device, cx), condensed=True)
            for my in (
                DistanceMatrix(self.make_array(xp, device, cy), condensed=True),
                DistanceMatrix(self.make_array(xp, device, self.y)),
            ):
                r, p, _ = mantel(
                    mx, my, method=method, permutations=99, seed=0, engine=engine
                )
                self.assertAlmostEqual(r, r_ref)
                self.assertAlmostEqual(p, p_ref)

    @array_backends("numpy", "jax", "torch", "cupy")
    def test_mantel_condensed_backends(self, xp, device):
        self._check_condensed(xp, device, None)

    @numba_code
    @array_backends("numpy", "jax", "torch", "cupy")
    def test_mantel_numba_engine_condensed_backends(self, xp, device):
        self._check_condensed(xp, device, "numba")

    @numba_code
    @array_backends("numpy", "jax", "torch", "cupy")
    def test_mantel_numba_engine_backends(self, xp, device):
        # `engine="numba"` on device-resident matrices is what routes to the
        # fused GPU kernel; on NumPy it exercises the CPU numba engine. Skipped
        # automatically where Numba or the device is unavailable.
        for method in ("pearson", "spearman"):
            r_ref, p_ref, _ = mantel(
                DistanceMatrix(self.x), DistanceMatrix(self.y),
                method=method, permutations=99, seed=0,
            )
            mx = DistanceMatrix(self.make_array(xp, device, self.x))
            my = DistanceMatrix(self.make_array(xp, device, self.y))
            r, p, _ = mantel(
                mx, my, method=method, permutations=99, seed=0, engine="numba"
            )
            # Default tolerance, as in the other engine="numba" tests: the fused
            # kernel sums in a different order than Cython, so r is not expected
            # to agree bit for bit.
            self.assertAlmostEqual(r, r_ref)
            self.assertAlmostEqual(p, p_ref)

    @numba_code
    @array_backends("numpy", "jax", "torch", "cupy")
    def test_mantel_numba_engine_alternative_backends(self, xp, device):
        # the fused kernel's stats feed a p-value formula with three branches
        # on `alternative`; only "two-sided" is exercised above.
        mx = DistanceMatrix(self.make_array(xp, device, self.x))
        my = DistanceMatrix(self.make_array(xp, device, self.y))
        for alternative in ("greater", "less"):
            r_ref, p_ref, _ = mantel(
                DistanceMatrix(self.x), DistanceMatrix(self.y),
                permutations=99, seed=0, alternative=alternative,
            )
            r, p, _ = mantel(
                mx, my, permutations=99, seed=0, alternative=alternative,
                engine="numba",
            )
            self.assertAlmostEqual(r, r_ref)
            self.assertAlmostEqual(p, p_ref)

    @numba_code
    @array_backends("jax", "torch", "cupy")
    def test_gpu_kernel_is_used_on_device_input(self, xp, device):
        # Result values cannot tell the GPU and array-API paths apart, so this asks
        # the kernel cache, which only a dispatch to the kernel populates, and checks
        # the backend was not marked unavailable, as a kernel that fails to compile
        # or launch would be. JAX has no Numba GPU path and is skipped; it is listed
        # because the harness errors on a GPU lane that runs no backend.
        if device == "cpu" or _get_backend_name(xp) == "jax":
            self.skipTest("needs a device-resident CuPy or PyTorch matrix")
        mantel_gpu._kernels.clear()
        mx = DistanceMatrix(self.make_array(xp, device, self.x))
        my = DistanceMatrix(self.make_array(xp, device, self.y))
        mantel(mx, my, permutations=9, seed=0, engine="numba")
        self.assertTrue(mantel_gpu._kernels, "dispatch never reached the GPU kernel")
        self.assertNotIn(_get_backend_name(xp), gpu_mod._unavailable)

    @numba_code
    @array_backends("numpy", "jax", "torch", "cupy")
    def test_mantel_numba_engine_float32_backends(self, xp, device):
        # the kernel's per-element math stays in the matrix dtype; float32 is
        # the common case on consumer GPUs and untested on this path otherwise.
        r_ref, p_ref, _ = mantel(
            DistanceMatrix(self.x), DistanceMatrix(self.y),
            permutations=99, seed=0,
        )
        mx = DistanceMatrix(self.make_array(xp, device, self.x, dtype=xp.float32))
        my = DistanceMatrix(self.make_array(xp, device, self.y, dtype=xp.float32))
        r, p, _ = mantel(mx, my, permutations=99, seed=0, engine="numba")
        # float32 input -> agreement at float32 precision, as in the CPU numba
        # float32 test: the kernel accumulates in float64 but reads float32.
        self.assertAlmostEqual(r, r_ref, places=5)
        self.assertAlmostEqual(p, p_ref)

    @array_backends("numpy", "jax", "torch", "cupy")
    def test_spearman_ties_backends(self, xp, device):
        # integer distances with repeats -> tied ranks, exercising the
        # average-tie ranking on the xp path (matches scipy rankdata 'average').
        def sym_int(seed):
            r = np.random.default_rng(seed)
            a = r.integers(1, 4, size=(8, 8)).astype(float)
            a = np.triu(a, 1)
            return a + a.T
        dx, dy = sym_int(11), sym_int(12)
        r_ref, p_ref, _ = mantel(
            DistanceMatrix(dx), DistanceMatrix(dy),
            method="spearman", permutations=99, seed=0,
        )
        mx = DistanceMatrix(self.make_array(xp, device, dx))
        my = DistanceMatrix(self.make_array(xp, device, dy))
        r, p, _ = mantel(mx, my, method="spearman", permutations=99, seed=0)
        self.assertAlmostEqual(r, r_ref, places=10)
        self.assertAlmostEqual(p, p_ref, places=10)

    @array_backends("numpy", "jax", "torch", "cupy")
    def test_kendalltau_backends(self, xp, device):
        # kendalltau has no xp path; a non-NumPy buffer is host-converted.
        r_ref, p_ref, _ = mantel(DistanceMatrix(self.x), DistanceMatrix(self.y),
                                 method="kendalltau", permutations=99, seed=0)
        mx = DistanceMatrix(self.make_array(xp, device, self.x))
        my = DistanceMatrix(self.make_array(xp, device, self.y))
        r, p, _ = mantel(mx, my, method="kendalltau", permutations=99, seed=0)
        self.assertAlmostEqual(r, r_ref, places=10)
        self.assertAlmostEqual(p, p_ref, places=10)

    @array_backends("jax", "torch", "cupy")  # non-NumPy only, to force a mix
    def test_mixed_backend_warns_and_falls_back(self, xp, device):
        # a NumPy x with a non-NumPy y is a mixed backend: warn and fall back to
        # the NumPy path (matching the all-NumPy result) rather than hard-failing.
        mx = DistanceMatrix(self.x)
        my = DistanceMatrix(self.make_array(xp, device, self.y))
        with self.assertWarns(UserWarning):
            r, p, _ = mantel(mx, my, method="pearson", permutations=99, seed=0)
        r_ref, p_ref, _ = mantel(
            DistanceMatrix(self.x), DistanceMatrix(self.y),
            method="pearson", permutations=99, seed=0,
        )
        self.assertAlmostEqual(r, r_ref, places=10)
        self.assertAlmostEqual(p, p_ref, places=10)

    @array_backends("numpy", "jax", "torch", "cupy")
    def test_id_reorder_backends(self, xp, device):
        # ids in a different order are reordered on-device (via _order_dms),
        # matching the numpy path exactly.
        ids = [str(i) for i in range(10)]
        perm = [7, 2, 9, 0, 4, 1, 8, 3, 6, 5]
        ids_p = [ids[i] for i in perm]
        y_p = self.y[np.ix_(perm, perm)]
        r_ref, p_ref, _ = mantel(
            DistanceMatrix(self.x, ids), DistanceMatrix(y_p, ids_p),
            method="pearson", permutations=99, seed=0,
        )
        mx = DistanceMatrix(self.make_array(xp, device, self.x), ids=ids)
        my = DistanceMatrix(self.make_array(xp, device, y_p), ids=ids_p)
        r, p, _ = mantel(mx, my, method="pearson", permutations=99, seed=0)
        self.assertAlmostEqual(r, r_ref, places=10)
        self.assertAlmostEqual(p, p_ref, places=10)

    @array_backends("jax", "torch", "cupy")  # non-NumPy only
    def test_disjoint_ids_raise(self, xp, device):
        # fully disjoint ids raise (via _order_dms, same as the numpy path)
        mx = DistanceMatrix(self.make_array(xp, device, self.x),
                            ids=[str(i) for i in range(10)])
        my = DistanceMatrix(self.make_array(xp, device, self.y),
                            ids=['z' + str(i) for i in range(10)])
        with self.assertRaises(ValueError):
            mantel(mx, my, method="pearson", permutations=0)

    def test_mantel_stats_pearson_xp_numpy_backend(self):
        # NumPy is array-API compatible; call the array-API compute helper
        # directly with NumPy arrays (a normal mantel() with NumPy DMs takes the
        # host path, not the xp one) so the array-API path is exercised under
        # ordinary (NumPy-only) CI, matching the reference result.
        for spearman in (False, True):
            method = "spearman" if spearman else "pearson"
            r_ref, p_ref, _ = mantel(
                DistanceMatrix(self.x), DistanceMatrix(self.y),
                method=method, permutations=99, seed=0,
            )
            r, p, n = mantel_mod._mantel_stats_pearson_xp(
                self.x, self.y, 99, 0, "two-sided", spearman=spearman,
            )
            self.assertEqual(n, self.x.shape[0])
            self.assertAlmostEqual(r, r_ref, places=10)
            self.assertAlmostEqual(p, p_ref, places=10)

    def test_mantel_stats_pearson_xp_validation_numpy(self):
        # exercise the array-API validation/warning branches on NumPy input.
        with self.assertRaises(ValueError):  # shape mismatch
            mantel_mod._mantel_stats_pearson_xp(
                self.x, self.y[:9, :9], 0, get_rng(0), "two-sided")
        with self.assertRaises(ValueError):  # not square
            mantel_mod._mantel_stats_pearson_xp(
                np.zeros((3, 4)), np.zeros((3, 4)), 0, get_rng(0), "two-sided")
        with self.assertRaises(ValueError):  # fewer than 3 objects
            mantel_mod._mantel_stats_pearson_xp(
                np.zeros((2, 2)), np.zeros((2, 2)), 0, get_rng(0), "two-sided")
        # constant input -> ConstantInputWarning and a NaN statistic
        const = np.ones((5, 5))
        np.fill_diagonal(const, 0.0)
        with self.assertWarns(ConstantInputWarning):
            r, p, _ = mantel_mod._mantel_stats_pearson_xp(
                const, self.x[:5, :5], 0, get_rng(0), "two-sided")
        self.assertTrue(np.isnan(r))


class MantelGpuHostTests(TestCase):
    """Host-side logic of the GPU Mantel path, exercised without a GPU.

    The GPU kernel is validated on hardware separately; these cover the pieces
    that are the same regardless of where the matrix lives: the permutation order
    follows the CPU/array-API RNG order, and the fused per-permutation Pearson
    formulation reproduces the cython engine's statistic and p-value.
    """

    def setUp(self):
        rng = np.random.default_rng(11)
        a = rng.random((25, 25))
        a = (a + a.T) / 2.0
        np.fill_diagonal(a, 0.0)
        b = rng.random((25, 25))
        b = (b + b.T) / 2.0
        np.fill_diagonal(b, 0.0)
        self.x = DistanceMatrix(a)
        self.y = DistanceMatrix(b)

    def test_perm_order_matches_rng(self):
        # identity first, then permutations drawn with the same rng calls the
        # cython/xp paths make, so the p-value agrees.
        n, k = 25, 40
        order = _perm_order(n, k, get_rng(0))
        self.assertEqual(order.shape, (k + 1, n))
        np.testing.assert_array_equal(order[0], np.arange(n))
        rng = get_rng(0)
        for r in range(1, k + 1):
            np.testing.assert_array_equal(order[r], rng.permutation(n))

    def test_kernel_math_matches_cython(self):
        # Replicate on the host exactly what the GPU kernel computes (permuted,
        # on-the-fly-normalized Pearson over the upper triangle) and confirm the
        # assembled statistic and p-value match the cython engine.
        a, b = self.x.data, self.y.data
        n = a.shape[0]
        perms = 99
        iu0, iu1 = np.triu_indices(n, 1)
        x_flat, y_flat = a[iu0, iu1], b[iu0, iu1]
        xmean, ymean = x_flat.mean(), y_flat.mean()
        normxm = np.linalg.norm(x_flat - xmean)
        normym = np.linalg.norm(y_flat - ymean)
        ym_norm = (y_flat - ymean) / normym
        mul, add = 1.0 / normxm, -xmean / normxm

        order = _perm_order(n, perms, get_rng(0))
        stats = np.empty(perms + 1)
        for pi, perm in enumerate(order):
            s = 0.0
            for row in range(n - 1):
                vrow = perm[row]
                row_start = row * (n - 1) - ((row - 1) * row) // 2
                for icol in range(n - row - 1):
                    vcol = perm[icol + row + 1]
                    s += ym_norm[row_start + icol] * (a[vrow, vcol] * mul + add)
            stats[pi] = max(min(s, 1.0), -1.0)

        comp_stat, permuted = stats[0], stats[1:]
        count = (np.absolute(permuted) >= np.absolute(comp_stat)).sum()
        p_value = (count + 1) / (perms + 1)

        r_ref, p_ref, _ = mantel(self.x, self.y, method="pearson",
                                 permutations=perms, seed=0, engine="cython")
        self.assertAlmostEqual(comp_stat, r_ref, places=10)
        self.assertEqual(p_value, p_ref)

    def test_run_mantel_gpu_validation(self):
        # same validation as _mantel_stats_pearson_xp; a NumPy array reaches
        # these checks before ``gpu`` is touched, so ``None`` stands in for it.
        with self.assertRaises(ValueError):  # shape mismatch
            _run_mantel_gpu(None, self.x.data, self.y.data[:9, :9], 0,
                            get_rng(0), "two-sided")
        with self.assertRaises(ValueError):  # not square
            _run_mantel_gpu(None, np.zeros((3, 4)), np.zeros((3, 4)), 0,
                            get_rng(0), "two-sided")
        with self.assertRaises(ValueError):  # fewer than 3 objects
            _run_mantel_gpu(None, np.zeros((2, 2)), np.zeros((2, 2)), 0,
                            get_rng(0), "two-sided")
        const = np.ones((5, 5))
        np.fill_diagonal(const, 0.0)
        with self.assertWarns(ConstantInputWarning):
            r, p, _ = _run_mantel_gpu(None, const, self.x.data[:5, :5], 0,
                                      get_rng(0), "two-sided")
        self.assertTrue(np.isnan(r))
        self.assertTrue(np.isnan(p))

    def test_run_mantel_gpu_near_constant_and_no_permutations(self):
        # near-constant input warns but still returns a statistic; permutations=0
        # returns a NaN p-value. Both branches return before the kernel launch,
        # so ``gpu=None`` is never touched.
        rng = np.random.default_rng(0)
        near_const = np.full((5, 5), 1.0) + rng.random((5, 5)) * 1e-14
        near_const = (near_const + near_const.T) / 2.0
        np.fill_diagonal(near_const, 0.0)
        with self.assertWarns(NearConstantInputWarning):
            r, p, _ = _run_mantel_gpu(None, near_const, self.y.data[:5, :5], 0,
                                      get_rng(0), "two-sided")
        self.assertFalse(np.isnan(r))
        self.assertTrue(np.isnan(p))

        r, p, _ = _run_mantel_gpu(None, self.x.data, self.y.data, 0,
                                  get_rng(0), "two-sided")
        self.assertFalse(np.isnan(r))
        self.assertTrue(np.isnan(p))


if __name__ == '__main__':
    main()
