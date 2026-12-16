# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import unittest

import numpy as np
import numpy.testing as npt
from scipy.stats import ConstantInputWarning

from skbio import DistanceMatrix
from skbio.stats.distance import mantel
from skbio.stats.evolve import hommola_cospeciation
from skbio.stats.evolve import _hommola as hommola_mod
from skbio.stats.evolve._hommola import _gen_lists, _get_dist
from skbio.util._testing import ArrayAPITestMixin, array_backends


class HommolaCospeciationTests(unittest.TestCase):
    def setUp(self):
        # Test matrices, as presented in original paper by Hommola et al.
        self.hdist = np.array(
            [
                [0, 3, 8, 8, 9],
                [3, 0, 7, 7, 8],
                [8, 7, 0, 6, 7],
                [8, 7, 6, 0, 3],
                [9, 8, 7, 3, 0],
            ]
        )
        self.pdist = np.array(
            [
                [0, 5, 8, 8, 8],
                [5, 0, 7, 7, 7],
                [8, 7, 0, 4, 4],
                [8, 7, 4, 0, 2],
                [8, 7, 4, 2, 0],
            ]
        )
        self.interact = np.array(
            [
                [1, 0, 0, 0, 0],
                [0, 1, 0, 0, 0],
                [0, 0, 1, 0, 0],
                [0, 0, 0, 1, 0],
                [0, 0, 0, 1, 1],
            ]
        )

        # Reduced-size host matrix for testing asymmetric interaction matrix
        self.hdist_4x4 = np.array(
            [[0, 3, 8, 8], [3, 0, 7, 7], [8, 7, 0, 6], [8, 7, 6, 0]]
        )
        self.interact_5x4 = np.array(
            [
                [1, 0, 0, 0],
                [0, 1, 0, 0],
                [0, 0, 1, 0],
                [0, 0, 0, 1],
                [0, 0, 0, 1],
            ]
        )

        # One to one interaction matrix for comparing against Mantel output
        self.interact_1to1 = np.array(
            [
                [1, 0, 0, 0, 0],
                [0, 1, 0, 0, 0],
                [0, 0, 1, 0, 0],
                [0, 0, 0, 1, 0],
                [0, 0, 0, 0, 1],
            ]
        )

        # interaction matrix yielding non-significant results.
        # this matrix was picked because it will generate an r value that's
        # less than a standard deviation away from the mean of the normal
        # distribution of r vals
        self.interact_ns = np.array(
            [
                [0, 0, 0, 1, 0],
                [0, 0, 0, 0, 1],
                [1, 0, 0, 0, 0],
                [1, 0, 0, 0, 0],
                [0, 0, 0, 0, 1],
            ]
        )

        # minimal size matrices for sanity checks of inputs
        self.h_dist_3x3 = np.array([[0, 1, 2], [1, 0, 1], [2, 1, 0]])
        self.h_dist_2x2 = np.array([[0, 3], [3, 0]])
        self.p_dist_3x3 = np.array([[0, 3, 2], [3, 0, 1], [2, 1, 0]])
        self.interact_3x3 = np.array([[0, 1, 1], [1, 0, 1], [0, 0, 1]])
        self.interact_3x2 = np.array([[0, 1], [1, 0], [1, 1]])
        self.interact_2x3 = np.array([[0, 1, 1], [1, 0, 1]])
        self.interact_zero = np.array([[0, 0, 0], [0, 0, 0], [0, 0, 0]])

    def test_hommola_cospeciation_sig(self):
        obs_r, obs_p, obs_perm_stats = hommola_cospeciation(
            self.hdist, self.pdist, self.interact, 9, seed=123
        )
        exp_p = 0.1
        exp_r = 0.8317096546324791
        exp_perm_stats = np.array(
            [
                -0.234008859,
                0.490495437,
                -0.116936751,
                -0.175562859,
                0.189925198,
                0.824737151,
                0.509368992,
                0.016431258,
                -0.260609898,
            ]
        )
        self.assertAlmostEqual(obs_p, exp_p)
        self.assertAlmostEqual(obs_r, exp_r)

        npt.assert_allclose(obs_perm_stats, exp_perm_stats)

    def test_hommola_cospeciation_asymmetric(self):
        obs_r, obs_p, obs_perm_stats = hommola_cospeciation(
            self.hdist_4x4, self.pdist, self.interact_5x4, 9, seed=123
        )
        exp_p = 0.1
        exp_r = 0.8573214099741122
        exp_perm_stats = np.array(
            [
                -0.0985138,
                0.05605763,
                -0.38783588,
                0.09342939,
                -0.28028816,
                -0.13080114,
                0.05910828,
                0.4286607,
                0.04082483,
            ]
        )
        self.assertAlmostEqual(obs_p, exp_p)
        self.assertAlmostEqual(obs_r, exp_r)

        npt.assert_allclose(obs_perm_stats, exp_perm_stats)

    def test_hommola_cospeciation_no_sig(self):
        obs_r, obs_p, obs_perm_stats = hommola_cospeciation(
            self.hdist, self.pdist, self.interact_ns, 9, seed=123
        )
        exp_p = 0.5
        exp_r = -0.01367939137911453
        exp_perm_stats = np.array(
            [
                0.49493401,
                -0.15686395,
                -0.40824829,
                -0.17739372,
                0.23529593,
                -0.13187609,
                0.23529593,
                -0.03137279,
                0.07664242,
            ]
        )
        self.assertAlmostEqual(obs_p, exp_p)
        self.assertAlmostEqual(obs_r, exp_r)
        npt.assert_allclose(obs_perm_stats, exp_perm_stats)

    def test_hommola_vs_mantel(self):
        # we don't compare p-values because the two methods use different
        # permutation strategies
        r_mantel, p_mantel, _ = mantel(
            self.hdist,
            self.pdist,
            method="pearson",
            permutations=0,
            alternative="greater",
        )
        r_hommola, p_hommola, _ = hommola_cospeciation(
            self.hdist, self.pdist, self.interact_1to1, permutations=0
        )

        self.assertAlmostEqual(r_hommola, r_mantel)
        npt.assert_equal(p_hommola, p_mantel)

    def test_zero_permutations(self):
        obs_r, obs_p, obs_perm_stats = hommola_cospeciation(
            self.hdist, self.pdist, self.interact, 0
        )

        exp_p = np.nan
        exp_r = 0.83170965463247915
        exp_perm_stats = np.array([])

        npt.assert_equal(obs_p, exp_p)
        self.assertAlmostEqual(obs_r, exp_r)
        npt.assert_equal(obs_perm_stats, exp_perm_stats)

    def test_get_dist(self):
        labels = np.array([0, 1, 1, 2, 3])
        k_labels, t_labels = _gen_lists(labels)
        dists = np.array([[0, 2, 6, 3], [2, 0, 5, 4], [6, 5, 0, 7], [3, 4, 7, 0]])
        index = np.array([2, 3, 1, 0])

        expected_vec = np.array([7, 7, 5, 6, 0, 4, 3, 4, 3, 2])
        actual_vec = _get_dist(k_labels, t_labels, dists, index)

        npt.assert_allclose(actual_vec, expected_vec)

    def test_gen_lists(self):
        exp_pars_k_labels = np.array([0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 3, 3, 4])
        exp_pars_t_labels = np.array([1, 2, 3, 4, 4, 2, 3, 4, 4, 3, 4, 4, 4, 4, 4])
        exp_host_k_labels = np.array([0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 3, 3, 3])
        exp_host_t_labels = np.array([1, 2, 3, 3, 4, 2, 3, 3, 4, 3, 3, 4, 3, 4, 4])

        pars, hosts = np.nonzero(self.interact)

        obs_pars_k_labels, obs_pars_t_labels = _gen_lists(pars)
        obs_hosts_k_labels, obs_hosts_t_labels = _gen_lists(hosts)

        npt.assert_allclose(exp_pars_k_labels, obs_pars_k_labels)
        npt.assert_allclose(exp_pars_t_labels, obs_pars_t_labels)
        npt.assert_allclose(exp_host_k_labels, obs_hosts_k_labels)
        npt.assert_allclose(exp_host_t_labels, obs_hosts_t_labels)

    def test_dm_too_small(self):
        with self.assertRaises(ValueError):
            hommola_cospeciation(self.h_dist_2x2, self.p_dist_3x3, self.interact_3x3)

    def test_host_interaction_not_equal(self):
        with self.assertRaises(ValueError):
            hommola_cospeciation(self.h_dist_3x3, self.p_dist_3x3, self.interact_2x3)


class HommolaCospeciationArrayAPITests(unittest.TestCase, ArrayAPITestMixin):
    """hommola_cospeciation on array-API buffers and DistanceMatrix wrappers."""

    def setUp(self):
        self.hdist = np.array(
            [
                [0.0, 3.0, 8.0, 8.0, 9.0],
                [3.0, 0.0, 7.0, 7.0, 8.0],
                [8.0, 7.0, 0.0, 6.0, 7.0],
                [8.0, 7.0, 6.0, 0.0, 3.0],
                [9.0, 8.0, 7.0, 3.0, 0.0],
            ]
        )
        self.pdist = np.array(
            [
                [0.0, 5.0, 8.0, 8.0, 8.0],
                [5.0, 0.0, 7.0, 7.0, 7.0],
                [8.0, 7.0, 0.0, 4.0, 4.0],
                [8.0, 7.0, 4.0, 0.0, 2.0],
                [8.0, 7.0, 4.0, 2.0, 0.0],
            ]
        )
        self.interact = np.array(
            [
                [1, 0, 0, 0, 0],
                [0, 1, 0, 0, 0],
                [0, 0, 1, 0, 0],
                [0, 0, 0, 1, 0],
                [0, 0, 0, 1, 1],
            ],
            dtype=bool,
        )
        self.hdist_4x4 = np.array(
            [
                [0.0, 3.0, 8.0, 8.0],
                [3.0, 0.0, 7.0, 7.0],
                [8.0, 7.0, 0.0, 6.0],
                [8.0, 7.0, 6.0, 0.0],
            ]
        )
        self.interact_5x4 = np.array(
            [
                [1, 0, 0, 0],
                [0, 1, 0, 0],
                [0, 0, 1, 0],
                [0, 0, 0, 1],
                [0, 0, 0, 1],
            ],
            dtype=bool,
        )
        self.ref_sig = hommola_cospeciation(
            self.hdist, self.pdist, self.interact, permutations=9, seed=123
        )
        self.ref_asym = hommola_cospeciation(
            self.hdist_4x4, self.pdist, self.interact_5x4, permutations=9, seed=123
        )
        self.ref_zero = hommola_cospeciation(
            self.hdist, self.pdist, self.interact, permutations=0
        )

    @array_backends("numpy", "jax", "torch", "cupy")
    def test_hommola_backends(self, xp, device):
        h_arr = self.make_array(xp, device, self.hdist)
        p_arr = self.make_array(xp, device, self.pdist)
        i_arr = self.make_array(xp, device, self.interact, dtype=xp.bool)

        # Raw 2-D arrays on backend
        r, p, perms = hommola_cospeciation(
            h_arr, p_arr, i_arr, permutations=9, seed=123
        )
        self.assertAlmostEqual(r, self.ref_sig[0])
        self.assertAlmostEqual(p, self.ref_sig[1])
        npt.assert_allclose(perms, self.ref_sig[2])

        # DistanceMatrix wrappers (redundant and condensed) + Python list interaction
        h_dm = DistanceMatrix(h_arr)
        p_dm = DistanceMatrix(p_arr, condensed=True)
        r_dm, p_dm_val, perms_dm = hommola_cospeciation(
            h_dm, p_dm, self.interact.tolist(), permutations=9, seed=123
        )
        self.assertAlmostEqual(r_dm, self.ref_sig[0])
        self.assertAlmostEqual(p_dm_val, self.ref_sig[1])
        npt.assert_allclose(perms_dm, self.ref_sig[2])

        # Asymmetric float32 matrices with zero permutations
        h_f32 = DistanceMatrix(
            self.make_array(xp, device, self.hdist_4x4, dtype=xp.float32)
        )
        p_f32 = DistanceMatrix(
            self.make_array(xp, device, self.pdist, dtype=xp.float32)
        )
        i_asym = self.make_array(xp, device, self.interact_5x4, dtype=xp.bool)
        r0, p0, perms0 = hommola_cospeciation(h_f32, p_f32, i_asym, permutations=0)
        self.assertAlmostEqual(r0, self.ref_asym[0], places=6)
        self.assertTrue(np.isnan(p0))
        self.assertEqual(perms0.shape, (0,))

    def test_hommola_array_api_numpy_backend(self):
        # Exercise the array-API helper directly on NumPy inputs so the xp
        # code path is covered under NumPy-only test runs.
        r, p, perms = hommola_mod._hommola_array_api(
            self.hdist, self.pdist, self.interact, permutations=9, seed=123
        )
        self.assertAlmostEqual(r, self.ref_sig[0])
        self.assertAlmostEqual(p, self.ref_sig[1])
        npt.assert_allclose(perms, self.ref_sig[2])

        r_asym, p_asym, perms_asym = hommola_mod._hommola_array_api(
            DistanceMatrix(self.hdist_4x4),
            DistanceMatrix(self.pdist, condensed=True),
            self.interact_5x4,
            permutations=9,
            seed=123,
        )
        self.assertAlmostEqual(r_asym, self.ref_asym[0])
        self.assertAlmostEqual(p_asym, self.ref_asym[1])
        npt.assert_allclose(perms_asym, self.ref_asym[2])

        r0, p0, perms0 = hommola_mod._hommola_array_api(
            self.hdist, self.pdist, self.interact, permutations=0
        )
        self.assertAlmostEqual(r0, self.ref_zero[0])
        self.assertTrue(np.isnan(p0))
        self.assertEqual(perms0.shape, (0,))

        # Constant distance matrix triggers ConstantInputWarning and returns NaNs
        const = np.zeros((4, 4))
        with self.assertWarns(ConstantInputWarning):
            rc, pc, permsc = hommola_mod._hommola_array_api(
                const, self.hdist_4x4, np.ones((4, 4), dtype=bool), permutations=5
            )
        self.assertTrue(np.isnan(rc))
        self.assertTrue(np.isnan(pc))
        self.assertTrue(np.all(np.isnan(permsc)))


if __name__ == "__main__":
    unittest.main()
