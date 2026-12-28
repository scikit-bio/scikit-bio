# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from unittest import main, TestCase

import numpy as np
import numpy.testing as npt
from scipy.spatial.distance import pdist

from skbio.diversity import beta_diversity, get_beta_diversity_metrics
from skbio.diversity.beta import chao_jaccard, chao_sorensen


class ChaoTests(TestCase):
    def _check(self, x, y, u, v):
        """Compare with U and V worked out by hand from Chao et al. (2005)."""
        jaccard, sorensen = 1 - u * v / (u + v - u * v), 1 - 2 * u * v / (u + v)
        for a, b in (x, y), (y, x):
            self.assertAlmostEqual(chao_jaccard(a, b), jaccard, places=12)
            self.assertAlmostEqual(chao_sorensen(a, b), sorensen, places=12)

    def test_unseen_shared_taxa(self):
        # n = 20, m = 40, the first four taxa are shared
        x = [6, 1, 2, 1, 0, 8, 0, 2]
        y = [5, 2, 1, 1, 30, 0, 1, 0]
        u = 10 / 20 + 39 / 40 * 2 / (2 * 1) * 3 / 20
        v = 9 / 40 + 19 / 20 * 2 / (2 * 1) * 3 / 40
        self._check(x, y, u, v)

    def test_no_doubletons(self):
        x, y = [5, 1, 14, 0], [3, 1, 0, 16]
        u = 6 / 20 + 19 / 20 * 1 / 2 * 1 / 20
        v = 4 / 20 + 19 / 20 * 1 / 2 * 1 / 20
        self._check(x, y, u, v)

    def test_capped_at_one(self):
        # U would be 1.148
        x, y = [10, 4, 1, 1, 2, 0], [8, 1, 2, 1, 0, 3]
        self._check(x, y, 1, 12 / 15 + 17 / 18 * 2 / 2 * 3 / 15)

    @np.errstate(all="raise")
    def test_special_cases(self):
        for func in chao_jaccard, chao_sorensen:
            self.assertEqual(func([3, 1, 0], [3, 1, 0]), 0)
            self.assertEqual(func([3, 1, 0], [0, 0, 2]), 1)
            self.assertEqual(func([3, 1, 0], [0, 0, 0]), 1)
            self.assertEqual(func([0, 0, 0], [0, 0, 0]), 0)
            # no overflow in small integer types
            x, y = [200, 100, 1, 1, 250, 250], [1, 1, 2, 2, 0, 0]
            self.assertEqual(func(np.uint8(x), np.uint8(y)), func(x, y))

    def test_validate(self):
        for func in chao_jaccard, chao_sorensen:
            with self.assertRaises(ValueError):
                func([1, -2], [1, 2])
            with self.assertRaises(ValueError):
                func([1, 2, 3], [1, 2])

    def test_beta_diversity(self):
        counts = np.array(
            [[6, 1, 2, 1, 0, 8], [5, 2, 1, 1, 30, 0], [0, 0, 0, 0, 4, 1], [0] * 6]
        )
        for func in chao_jaccard, chao_sorensen:
            name = func.__name__
            self.assertIn(name, get_beta_diversity_metrics())
            exp = [[func(x, y) for y in counts] for x in counts]
            obs = beta_diversity(name, counts, list("ABCD"))
            self.assertTupleEqual(obs.ids, tuple("ABCD"))
            npt.assert_allclose(obs.data, exp, atol=1e-15)
            obs = beta_diversity(name, counts, pairwise_func=pdist)
            npt.assert_allclose(obs.data, exp, atol=1e-15)
            with self.assertWarnsRegex(UserWarning, "much slower"):
                beta_diversity(func, counts)


if __name__ == "__main__":
    main()
