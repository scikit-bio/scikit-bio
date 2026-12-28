# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from unittest import TestCase, main

import numpy as np
import numpy.testing as npt

from skbio.diversity.alpha import chao1, chao1_ci
from skbio.diversity.alpha._chao1 import _chao1_var


class Chao1Tests(TestCase):
    def setUp(self):
        self.counts = np.array([0, 1, 1, 4, 2, 5, 2, 4, 1, 2])
        self.no_singles = np.array([0, 2, 2, 4, 5, 0, 0, 0, 0, 0])
        self.no_doubles = np.array([0, 1, 1, 4, 5, 0, 0, 0, 0, 0])

    def test_chao1(self):
        self.assertEqual(chao1(self.counts), 9.75)
        self.assertEqual(chao1(self.counts, bias_corrected=False), 10.5)

        self.assertEqual(chao1(self.no_singles), 4)
        self.assertEqual(chao1(self.no_singles, bias_corrected=False), 4)

        self.assertEqual(chao1(self.no_doubles), 5)
        self.assertEqual(chao1(self.no_doubles, bias_corrected=False), 5)

    def test_chao1_ci(self):
        # Should match observed results from EstimateS. NOTE: EstimateS rounds
        # to 2 dp.
        obs = chao1_ci(self.counts)
        npt.assert_allclose(obs, (9.07, 17.45), rtol=0.01)

        obs = chao1_ci(self.counts, bias_corrected=False)
        npt.assert_allclose(obs, (9.17, 21.89), rtol=0.01)

        obs = chao1_ci(self.no_singles)
        npt.assert_allclose(obs, (4, 4.95), rtol=0.01)

        obs = chao1_ci(self.no_singles, bias_corrected=False)
        npt.assert_allclose(obs, (4, 4.95), rtol=0.01)

        obs = chao1_ci(self.no_doubles)
        npt.assert_allclose(obs, (4.08, 17.27), rtol=0.01)

        obs = chao1_ci(self.no_doubles, bias_corrected=False)
        npt.assert_allclose(obs, (4.08, 17.27), rtol=0.01)

        # edge case (sobs == chao1)
        obs = chao1_ci([1, 2, 3])
        npt.assert_allclose(obs, (3, 3))

    def test_chao1_var(self):
        # Should match observed results from EstimateS.NOTE: EstimateS reports
        # sd, not var, and rounds to 2 dp.
        obs = _chao1_var(self.counts)
        npt.assert_allclose(obs, 1.42 ** 2, rtol=0.01)

        obs = _chao1_var(self.counts, bias_corrected=False)
        npt.assert_allclose(obs, 2.29 ** 2, rtol=0.01)

        obs = _chao1_var(self.no_singles)
        self.assertAlmostEqual(obs, 0.39 ** 2, delta=0.01)

        obs = _chao1_var(self.no_singles, bias_corrected=False)
        self.assertAlmostEqual(obs, 0.39 ** 2, delta=0.01)

        obs = _chao1_var(self.no_doubles)
        self.assertAlmostEqual(obs, 2.17 ** 2, delta=0.01)

        obs = _chao1_var(self.no_doubles, bias_corrected=False)
        self.assertAlmostEqual(obs, 2.17 ** 2, delta=0.01)

    def test_chao1_var_uncorrected_exact(self):
        # Chao (1987) Eq. 2 / EstimateS Eq. 5: d * (0.5*r^2 + r^3 + 0.25*r^4)
        # For self.counts: s=3, d=3, r=1 -> var = 3 * 1.75 = 5.25 (sd = 2.2913)
        self.assertAlmostEqual(
            _chao1_var(self.counts, bias_corrected=False), 5.25, places=12
        )
        # High singleton-to-doubleton ratio: s=20, d=1, r=20 -> 48200.0
        high_r_counts = [1] * 20 + [2] + [10] * 10
        var_obs = _chao1_var(high_r_counts, bias_corrected=False)
        self.assertAlmostEqual(var_obs, 48200.0, places=12)

        obs_ci = chao1_ci(high_r_counts, bias_corrected=False)
        t_val = 200.0
        k_val = np.exp(1.96 * np.sqrt(np.log(1 + 48200.0 / t_val**2)))
        npt.assert_allclose(obs_ci, (31 + t_val / k_val, 31 + t_val * k_val))

    def test_chao1_var_no_int64_overflow(self):
        # Large singleton/doubleton counts must not silently overflow int64
        # (s^4 * d exceeds int64 max at s >= 55,109 for d=1; 4*(d+1)^4 at d >= 38,967).
        counts_many_s = np.array([1] * 60000 + [2], dtype=np.int64)
        var_bc = _chao1_var(counts_many_s, bias_corrected=True)
        s, d = 60000.0, 1.0
        expected_bc = (
            s * (s - 1) / (2 * (d + 1))
            + (s * (2 * s - 1) ** 2) / (4 * (d + 1) ** 2)
            + (s**2 * d * (s - 1) ** 2) / (4 * (d + 1) ** 4)
        )
        npt.assert_allclose(var_bc, expected_bc, rtol=1e-12)
        lo, hi = chao1_ci(counts_many_s, bias_corrected=True)
        self.assertTrue(np.isfinite(lo) and np.isfinite(hi) and lo < hi)

        # No doubletons: s^4 term must not overflow int64
        counts_no_d = np.array([1] * 60000, dtype=np.int64)
        var_nd = _chao1_var(counts_no_d, bias_corrected=True)
        c_nd = chao1(counts_no_d, bias_corrected=True)
        expected_nd = s * (s - 1) / 2 + s * (2 * s - 1) ** 2 / 4 - s**4 / (4 * c_nd)
        npt.assert_allclose(var_nd, expected_nd, rtol=1e-12)
        lo_nd, hi_nd = chao1_ci(counts_no_d, bias_corrected=True)
        self.assertTrue(np.isfinite(lo_nd) and np.isfinite(hi_nd) and lo_nd < hi_nd)

        # Large doubleton count: 4 * (d + 1)^4 denominator must not overflow int64
        counts_many_d = np.array([1] * 10 + [2] * 40000, dtype=np.int64)
        var_md = _chao1_var(counts_many_d, bias_corrected=True)
        s2, d2 = 10.0, 40000.0
        expected_md = (
            s2 * (s2 - 1) / (2 * (d2 + 1))
            + (s2 * (2 * s2 - 1) ** 2) / (4 * (d2 + 1) ** 2)
            + (s2**2 * d2 * (s2 - 1) ** 2) / (4 * (d2 + 1) ** 4)
        )
        npt.assert_allclose(var_md, expected_md, rtol=1e-12)


if __name__ == '__main__':
    main()
