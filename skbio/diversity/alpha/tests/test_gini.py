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

from skbio.diversity.alpha import gini_index
from skbio.diversity.alpha._gini import (
    _lorenz_curve, _lorenz_curve_integrator)


class GiniTests(TestCase):
    def setUp(self):
        self.data = np.array([4.5, 6.7, 3.4, 15., 18., 3.5, 6.7, 14.1])
        self.lorenz_curve_points = (
            np.array([0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0]),
            np.array([0.047287899860917935, 0.095966620305980521,
                      0.15855354659248957, 0.2517385257301808,
                      0.34492350486787204, 0.541029207232267,
                      0.74965229485396379, 1.0]))

    def test_gini_index_bug_1844(self):
        exp = 0.0
        obs = gini_index([2, 2, 2, 2, 2])
        self.assertAlmostEqual(obs, exp)

    def test_gini_index(self):
        exp = 0.32771210013908214
        obs = gini_index(self.data, 'trapezoids')
        self.assertAlmostEqual(obs, exp)

        exp = 0.20271210013908214
        obs = gini_index(self.data, 'rectangles')
        self.assertAlmostEqual(obs, exp)

        # Raises error on negative data.
        with self.assertRaises(ValueError):
            gini_index([1.0, -3.1, 4.5])

    def test_gini_index_empty(self):
        # Undefined for a community with no individuals, like other metrics.
        for method in ('rectangles', 'trapezoids'):
            self.assertTrue(np.isnan(gini_index([], method)))
            self.assertTrue(np.isnan(gini_index([0, 0, 0], method)))
            self.assertTrue(np.isnan(gini_index([0.0], method)))

    def test_gini_index_ignores_zeros(self):
        for method in ('rectangles', 'trapezoids'):
            self.assertAlmostEqual(gini_index([0, 0, 5], method),
                                   gini_index([5], method))
            self.assertAlmostEqual(gini_index([0, 1, 0, 3], method),
                                   gini_index([1, 3], method))

    def test_gini_index_invalid_method(self):
        for counts in ([], [0], [1, 3]):
            with self.assertRaises(ValueError):
                gini_index(counts, 'brofist')

    def test_gini_index_data_alias(self):
        self.assertAlmostEqual(gini_index(data=[1, 3]), gini_index([1, 3]))

    def test_lorenz_curve(self):
        npt.assert_allclose(_lorenz_curve(self.data),
                                      self.lorenz_curve_points)

    def test_lorenz_curve_integrator(self):
        exp = 0.33614394993045893
        obs = _lorenz_curve_integrator(self.lorenz_curve_points, 'trapezoids')
        self.assertAlmostEqual(obs, exp)

        exp = 0.39864394993045893
        obs = _lorenz_curve_integrator(self.lorenz_curve_points, 'rectangles')
        self.assertAlmostEqual(obs, exp)

        # Raises error on invalid method.
        with self.assertRaises(ValueError):
            _lorenz_curve_integrator(self.lorenz_curve_points, 'brofist')


if __name__ == '__main__':
    main()
