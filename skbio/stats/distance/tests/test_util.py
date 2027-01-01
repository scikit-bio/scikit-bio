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

from skbio.stats.distance._utils import (
    _as_c_contiguous_symmetric,
    is_symmetric_and_hollow,
    is_symmetric,
    is_hollow,
    distmat_reorder,
    distmat_reorder_condensed,
)


class UtilsTests(TestCase):
    def test_is_symmetric_and_hollow(self):
        # a symmetric and hollow matrix
        data = np.array([
            [0, 1, 2, 3],
            [1, 0, 4, 5],
            [2, 4, 0, 6],
            [3, 5, 6, 0],
        ]).astype(float)
        obs = is_symmetric_and_hollow(data)
        exp = [True, True]
        self.assertListEqual(obs, exp)

        # convert matrix to F-contiguous order
        self.assertListEqual(is_symmetric_and_hollow(np.asfortranarray(data)), exp)

        # a symmetric but non-hollow matrix
        self.assertListEqual(is_symmetric_and_hollow(np.array([
            [1, 2, 3],
            [2, 4, 5],
            [3, 5, 6],
        ]).astype(float)), [True, False])

        # a hollow but asymmetric matrix
        self.assertListEqual(is_symmetric_and_hollow(np.array([
            [0, 1, 3],
            [2, 0, 5],
            [4, 6, 0],
        ]).astype(float)), [False, True])

        # an asymmetric and non-hollow matrix
        self.assertListEqual(is_symmetric_and_hollow(np.array([
            [1, 2, 3],
            [4, 5, 6],
            [7, 8, 9],
        ]).astype(float)), [False, False])

    def test_is_symmetric(self):
        self.assertTrue(is_symmetric(np.array([
            [1, 2, 3], [2, 4, 5], [3, 5, 6],
        ]).astype(float)))

        self.assertFalse(is_symmetric(np.array([
            [0, 1, 3], [2, 0, 5], [4, 6, 0],
        ]).astype(float)))

    def test_is_hollow(self):
        self.assertTrue(is_hollow(np.array([
            [0, 1, 3], [2, 0, 5], [4, 6, 0],
        ]).astype(float)))

        self.assertFalse(is_hollow(np.array([
            [1, 2, 3], [2, 4, 5], [3, 5, 6],
        ]).astype(float)))

    def test_distmat_reorder(self):
        mat = np.array([
            [0, 1, 2, 3],
            [1, 0, 4, 5],
            [2, 4, 0, 6],
            [3, 5, 6, 0],
        ]).astype(float)
        vec = np.array([1, 0, 3, 2])
        obs = distmat_reorder(mat, vec)
        exp = np.array([
            [0, 1, 5, 4],
            [1, 0, 3, 2],
            [5, 3, 0, 6],
            [4, 2, 6, 0],
        ]).astype(float)
        npt.assert_array_equal(obs, exp)

        # validation
        obs = distmat_reorder(mat, vec, validate=True)
        npt.assert_array_equal(obs, exp)

        # F-contiguous order
        obs = distmat_reorder(np.asfortranarray(mat), vec)
        npt.assert_array_equal(obs, exp)

        # partial and repeated elements
        obs = distmat_reorder(mat, [2, 1, 2])
        exp = np.array([
            [0, 4, 0],
            [4, 0, 4],
            [0, 4, 0],
        ]).astype(float)
        npt.assert_array_equal(obs, exp)

        # invalid order vectors
        with self.assertRaises(ValueError):
            distmat_reorder(mat, np.array([1, 100]), validate=True)

        with self.assertRaises(ValueError):
            distmat_reorder(mat, np.array([-1, 2, 3]), validate=True)

    def test_distmat_reorder_condensed(self):
        mat = np.array([
            [0, 1, 2, 3],
            [1, 0, 4, 5],
            [2, 4, 0, 6],
            [3, 5, 6, 0],
        ]).astype(float)
        vec = np.array([1, 0, 3, 2])
        obs = distmat_reorder_condensed(mat, vec)
        exp = np.array([1, 5, 4, 3, 2, 6]).astype(float)
        npt.assert_array_equal(obs, exp)

        # validation
        obs = distmat_reorder_condensed(mat, vec, validate=True)
        npt.assert_array_equal(obs, exp)

        # F-contiguous order
        obs = distmat_reorder_condensed(np.asfortranarray(mat), vec)
        npt.assert_array_equal(obs, exp)

        # partial and repeated elements
        obs = distmat_reorder_condensed(mat, [2, 1, 2])
        exp = np.array([4, 0, 4]).astype(float)
        npt.assert_array_equal(obs, exp)

    def test_as_c_contiguous_symmetric(self):
        mat = np.array([
            [0.0, 1.0, 2.0],
            [1.0, 0.0, 3.0],
            [2.0, 3.0, 0.0],
        ])
        res_c = _as_c_contiguous_symmetric(mat)
        self.assertIs(res_c, mat)

        f_mat = np.asfortranarray(mat)
        res_f = _as_c_contiguous_symmetric(f_mat)
        self.assertTrue(res_f.flags.c_contiguous)
        self.assertTrue(np.shares_memory(f_mat, res_f))
        npt.assert_array_equal(res_f, mat)

        buf = np.zeros((6, 6))
        buf[::2, ::2] = mat
        res_s = _as_c_contiguous_symmetric(buf[::2, ::2])
        self.assertTrue(res_s.flags.c_contiguous)
        npt.assert_array_equal(res_s, mat)

        c1d_buf = np.zeros(6)
        c1d_buf[::2] = [1.0, 2.0, 3.0]
        res_1d = _as_c_contiguous_symmetric(c1d_buf[::2])
        self.assertTrue(res_1d.flags.c_contiguous)
        npt.assert_array_equal(res_1d, [1.0, 2.0, 3.0])

        # Asymmetric F-contiguous still fails symmetry check accurately
        asym_f = np.asfortranarray([
            [0.0, 1.0, 3.0],
            [2.0, 0.0, 5.0],
            [4.0, 6.0, 0.0],
        ])
        self.assertListEqual(is_symmetric_and_hollow(asym_f), [False, True])
        self.assertListEqual(is_symmetric_and_hollow(buf[::2, ::2]), [True, True])

        # Read-only F-contiguous and C-contiguous must return writable copies
        ro_f = np.asfortranarray(mat)
        ro_f.setflags(write=False)
        res_ro_f = _as_c_contiguous_symmetric(ro_f)
        self.assertTrue(res_ro_f.flags.c_contiguous)
        self.assertTrue(res_ro_f.flags.writeable)
        self.assertFalse(np.shares_memory(ro_f, res_ro_f))
        npt.assert_array_equal(res_ro_f, mat)
        self.assertListEqual(is_symmetric_and_hollow(ro_f), [True, True])

        ro_c = mat.copy(order="C")
        ro_c.setflags(write=False)
        res_ro_c = _as_c_contiguous_symmetric(ro_c)
        self.assertTrue(res_ro_c.flags.c_contiguous)
        self.assertTrue(res_ro_c.flags.writeable)
        self.assertFalse(np.shares_memory(ro_c, res_ro_c))
        npt.assert_array_equal(res_ro_c, mat)
        self.assertListEqual(is_symmetric_and_hollow(ro_c), [True, True])


if __name__ == '__main__':
    main()
