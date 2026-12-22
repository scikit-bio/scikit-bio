# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from unittest import TestCase, main
import copy

import numpy as np
import numpy.testing as npt

from skbio.stats.ordination import corr, mean_and_std, e_matrix, f_matrix, \
    center_distance_matrix

from skbio.stats.ordination._utils import _e_matrix_inplace, _f_matrix_inplace
from skbio.util import numba_code


class TestUtils(TestCase):
    def setUp(self):
        self.x = np.array([[1, 2, 3], [4, 5, 6]])
        self.y = np.array([[1, 2, 3], [4, 5, 6], [7, 8, 9]])

        self.matrix = np.arange(1, 7).reshape(2, 3)
        self.matrix2 = np.arange(1, 10).reshape(3, 3)

        self.small_mat = np.array([[7, 5, 5], [4, 4, 9], [7, 5, 3]])
        self.dist_mat = np.asarray([[0., 7., 5., 5.], [7., 0., 4., 9.],
                                    [5., 4., 0., 3.], [5., 9., 3., 0.]],
                                   dtype=np.float64)
        self.dist_mat_fp32 = np.asarray([[0., 7., 5., 5.], [7., 0., 4., 9.],
                                         [5., 4., 0., 3.], [5., 9., 3., 0.]],
                                        dtype=np.float32)

    def test_mean_and_std(self):
        obs = mean_and_std(self.x)
        npt.assert_almost_equal((3.5, 1.707825127), obs)

        obs = mean_and_std(self.x, with_std=False)
        self.assertEqual((3.5, None), obs)

        obs = mean_and_std(self.x, ddof=2)
        npt.assert_almost_equal((3.5, 2.091650066), obs)

    def test_mean_and_std_weighted(self):
        # Equal weights must give the unweighted result.
        x = self.x.astype(float)
        for axis, w in ((None, np.ones(x.shape)), (0, np.ones(2)),
                        (1, np.ones(3))):
            for ddof in (0, 1):
                obs = mean_and_std(x, axis=axis, weights=w, ddof=ddof)
                npt.assert_allclose(obs[0], x.mean(axis=axis))
                npt.assert_allclose(obs[1], x.std(axis=axis, ddof=ddof))
        # Unequal weights along axis 0, against the weighted formulas.
        w = np.array([1.0, 3.0])
        avg = (w[:, None] * x).sum(axis=0) / w.sum()
        std = np.sqrt((w[:, None] * (x - avg) ** 2).sum(axis=0) / w.sum())
        obs = mean_and_std(x, axis=0, weights=w)
        npt.assert_allclose(obs[0], avg)
        npt.assert_allclose(obs[1], std)
        obs = mean_and_std(x, axis=0, weights=w, with_std=False)
        npt.assert_allclose(obs[0], avg)
        self.assertIsNone(obs[1])
        obs = mean_and_std(x, axis=0, weights=w, with_mean=False)
        self.assertIsNone(obs[0])
        npt.assert_allclose(obs[1], std)

    def test_mean_and_std_no_mean_no_std(self):
        with npt.assert_raises(ValueError):
            mean_and_std(self.x, with_mean=False, with_std=False)

    def test_corr(self):
        obs = corr(self.small_mat)
        npt.assert_almost_equal(np.array([[1, 1, -0.94491118],
                                          [1, 1, -0.94491118],
                                          [-0.94491118, -0.94491118, 1]]),
                                obs)

    def test_corr_shape_mismatch(self):
        with npt.assert_raises(ValueError):
            corr(self.x, self.y)

    def test_e_matrix(self):
        E = e_matrix(self.matrix)
        expected_E = np.array([[-0.5, -2., -4.5],
                               [-8., -12.5, -18.]])
        npt.assert_almost_equal(E, expected_E)

    def test_f_matrix(self):
        F = f_matrix(self.matrix2)
        expected_F = np.zeros((3, 3))
        # Note that `test_make_F_matrix` in cogent is wrong
        npt.assert_almost_equal(F, expected_F)

    def test_e_matrix_inplace(self):
        E = _e_matrix_inplace(self.matrix)
        expected_E = np.array([[-0.5, -2., -4.5],
                               [-8., -12.5, -18.]])
        npt.assert_almost_equal(E, expected_E)

    def test_f_matrix_inplace(self):
        F = _f_matrix_inplace(self.matrix2)
        expected_F = np.zeros((3, 3))
        npt.assert_almost_equal(F, expected_F)

    def test_center_distance_matrix_inplace(self):
        dm_expected = f_matrix(e_matrix(self.dist_mat))

        # make copy of matrix to test inplace centering
        matrix_copy = copy.deepcopy(self.dist_mat)
        dm_centered = center_distance_matrix(matrix_copy, inplace=False)

        # ensure that matrix_copy was NOT modified inplace
        self.assertTrue(np.array_equal(matrix_copy, self.dist_mat))

        # and ensure that the result of centering was correct
        npt.assert_almost_equal(dm_expected, dm_centered)

        # next, sort same matrix inplace
        matrix_copy2 = copy.deepcopy(self.dist_mat)
        dm_centered_inp = center_distance_matrix(matrix_copy2, inplace=True)

        # and ensure that the result of inplace centering was correct
        npt.assert_almost_equal(dm_expected, dm_centered_inp)

    def test_center_distance_matrix_inplace_non_c_contiguous(self):
        dm_expected = f_matrix(e_matrix(self.dist_mat))

        for layout in ("fortran", "strided"):
            with self.subTest(layout=layout):
                if layout == "fortran":
                    matrix = np.array(self.dist_mat, order="F")
                else:
                    backing = np.empty((8, 8), dtype=self.dist_mat.dtype)
                    matrix = backing[::2, ::2]
                    matrix[...] = self.dist_mat

                original = matrix.copy()

                # Non-in-place centering must leave the original unchanged.
                centered = center_distance_matrix(matrix, inplace=False)
                npt.assert_allclose(centered, dm_expected)
                npt.assert_array_equal(matrix, original)

                # In-place centering must modify and return the original view.
                result = center_distance_matrix(matrix, inplace=True)
                self.assertIs(result, matrix)
                self.assertTrue(np.shares_memory(result, matrix))
                npt.assert_allclose(matrix, dm_expected)
                npt.assert_allclose(result, dm_expected)

    def test_center_distance_matrix_inplace_read_only(self):
        for layout in ("c", "strided"):
            with self.subTest(layout=layout):
                if layout == "c":
                    matrix = np.array(self.dist_mat, order="C")
                else:
                    backing = np.empty((8, 8), dtype=self.dist_mat.dtype)
                    matrix = backing[::2, ::2]
                    matrix[...] = self.dist_mat

                matrix.setflags(write=False)
                original = matrix.copy()

                with self.assertRaisesRegex(
                    ValueError, "read-only.*in-place"
                ):
                    center_distance_matrix(matrix, inplace=True)

                npt.assert_array_equal(matrix, original)

    def test_center_distance_matrix_read_only_non_inplace(self):
        matrix = np.array(self.dist_mat, order="C")
        matrix.setflags(write=False)
        original = matrix.copy()

        expected = f_matrix(e_matrix(self.dist_mat))
        result = center_distance_matrix(matrix, inplace=False)

        npt.assert_allclose(result, expected)
        npt.assert_array_equal(matrix, original)
        self.assertFalse(matrix.flags.writeable)

    def test_center_distance_matrix_single(self):
        dm_expected = f_matrix(e_matrix(self.dist_mat_fp32))

        # make copy of matrix to test inplace centering
        matrix_copy = copy.deepcopy(self.dist_mat_fp32)
        dm_centered = center_distance_matrix(matrix_copy, inplace=False)

        # ensure that matrix_copy was NOT modified inplace
        self.assertTrue(np.array_equal(matrix_copy, self.dist_mat_fp32))

        # and ensure that the result of centering was correct
        npt.assert_almost_equal(dm_expected, dm_centered)

        # next, sort same matrix inplace
        matrix_copy2 = copy.deepcopy(self.dist_mat_fp32)
        dm_centered_inp = center_distance_matrix(matrix_copy2, inplace=True)

        # and ensure that the result of inplace centering was correct
        npt.assert_almost_equal(dm_expected, dm_centered_inp)

    @numba_code
    def test_center_distance_matrix_numba_matches_cython(self):
        # The numba and cython engines should produce the same centered matrix.
        # `big` is larger than the 24-wide centering tile and not a multiple of
        # 24, so it exercises the multi-block tiling and its partial final
        # block; both float64 and float32, in-place or not.
        rng = np.random.default_rng(0)
        big = rng.random((50, 50))
        big = (big + big.T) / 2.0
        np.fill_diagonal(big, 0.0)

        for base in (self.dist_mat, big):
            for dtype in (np.float64, np.float32):
                mat = base.astype(dtype)

                cy = center_distance_matrix(mat.copy(), engine="cython")
                nb = center_distance_matrix(mat.copy(), engine="numba")
                npt.assert_allclose(nb, cy, rtol=0, atol=1e-6)

                # in-place centering must match the out-of-place result
                nb_inplace = center_distance_matrix(
                    mat.copy(), inplace=True, engine="numba")
                npt.assert_array_equal(nb_inplace, nb)

    def test_center_distance_matrix_bad_engine(self):
        with npt.assert_raises(ValueError):
            center_distance_matrix(self.dist_mat.copy(), engine="nonsense")


if __name__ == '__main__':
    main()
