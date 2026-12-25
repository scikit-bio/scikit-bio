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

from skbio.diversity.alpha import ace


class AceTests(unittest.TestCase):
    def test_ace(self):
        npt.assert_almost_equal(ace(np.array([2, 0])), 1.0)
        npt.assert_almost_equal(ace(np.array([12, 0, 9])), 2.0)
        npt.assert_almost_equal(ace(np.array([12, 2, 8])), 3.0)
        npt.assert_almost_equal(ace(np.array([12, 2, 1])), 4.0)
        npt.assert_almost_equal(ace(np.array([12, 1, 2, 1])), 7.0)
        npt.assert_almost_equal(ace(np.array([12, 3, 2, 1])), 4.6)
        npt.assert_almost_equal(ace(np.array([12, 3, 6, 1, 10])), 5.62749672)

        # Just return the number of taxa when all are abundant.
        npt.assert_almost_equal(ace(np.array([12, 12, 13, 14])), 4.0)

        # Border case: only singletons and 10-tons, no abundant taxa.
        npt.assert_almost_equal(ace([0, 1, 1, 0, 0, 10, 10, 1, 0, 0]),
                                9.35681818182)

    def test_ace_only_rare_singletons(self):
        with self.assertRaises(ValueError):
            ace([0, 0, 43, 0, 1, 0, 1, 42, 1, 43])

    def test_ace_large_counts(self):
        # Memory should not scale with the largest count (gh-2755). Before the
        # fix, a count of 10**10 required a ~75 GiB frequency table.
        counts = np.array([10**10, 5, 3, 1, 2, 1, 1, 7])
        exp = ace(np.array([12, 5, 3, 1, 2, 1, 1, 7]))
        npt.assert_almost_equal(ace(counts), exp)
        # S_abund = 1, S_rare = 7, F_1 = 3, N_rare = 20, C_ace = 0.85,
        # gamma^2 = 7 * 70 / (0.85 * 20 * 19) - 1, so ACE = 11.06009834...
        npt.assert_almost_equal(ace(counts), 11.06009834)

        # All taxa abundant.
        self.assertEqual(ace(np.array([10**12, 10**10, 11])), 3)

    def test_ace_rare_threshold(self):
        counts = np.array([12, 3, 6, 1, 10])
        npt.assert_almost_equal(ace(counts, rare_threshold=10), 5.62749672)
        # With a threshold of 5, the counts 6, 10 and 12 become abundant:
        # S_abund = 3, S_rare = 2, F_1 = 1, N_rare = 4, C_ace = 0.75,
        # gamma^2 = 2 * 6 / (0.75 * 4 * 3) - 1 = 1/3, so
        # ACE = 3 + 2 / 0.75 + (1 / 0.75) * (1/3) = 55/9.
        npt.assert_almost_equal(ace(counts, rare_threshold=5), 55 / 9)

    def test_ace_float_counts(self):
        with self.assertRaises(TypeError):
            ace(np.array([1.5, 2.0, 3.0]))
        # Floats above the rare threshold must not slip through.
        with self.assertRaises(TypeError):
            ace(np.array([12.5, 20.0]))


if __name__ == '__main__':
    unittest.main()
