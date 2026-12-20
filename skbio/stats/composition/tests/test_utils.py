# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import warnings
from unittest import TestCase, main
from unittest.mock import patch

import numpy as np
import numpy.testing as npt
import pandas as pd
import pandas.testing as pdt

from skbio.stats.composition import _utils
from skbio.stats.composition._utils import (
    _check_grouping,
    _check_trt_ref_groups,
    _check_metadata,
    _build_dmatrix,
    _check_sig_test,
    _ALIASES,
    _FWER_METHODS,
    _INTEGER_N_TESTS,
    _METHODS,
    _accepts_fractional_n_tests,
    _adjust_pvalues,
    _hommel,
    _is_fwer_method,
)


def _hommel_quadratic(sp, total):
    """Hommel adjusted p-values by closed testing in quadratic time.

    The algorithm of R's `p.adjust` and statsmodels, as scikit-bio used it before
    the linear-time shortcut: the oracle for `_hommel`. `sp` is sorted, and `total`
    - len(sp) unobserved tests with p-value of one are appended.
    """
    n = sp.size
    if total > n:
        sp = np.pad(sp, (0, total - n), constant_values=1.0)
    adjusted = sp.copy()
    for m in range(sp.size, 1, -1):
        cim = np.min(m * sp[-m:] / np.arange(1, m + 1, dtype=float))
        np.maximum(adjusted[-m:], cim, out=adjusted[-m:])
        np.maximum(adjusted[:-m], np.minimum(m * sp[:-m], cim), out=adjusted[:-m])
    return np.minimum(adjusted[:n], 1)


class UtilsTests(TestCase):
    def test_check_grouping(self):
        matrix = np.array([[1, 2], [3, 4], [5, 6]])
        grouping = [0, 0, 1]
        obs = _check_grouping(grouping, matrix)
        npt.assert_array_equal(obs[0], [0, 1])
        npt.assert_array_equal(obs[1], grouping)

        grouping = [5, 2, 5]
        obs = _check_grouping(grouping, matrix)
        npt.assert_array_equal(obs[0], [2, 5])
        npt.assert_array_equal(obs[1], [1, 0, 1])

        grouping = ["b", "b", "a"]
        obs = _check_grouping(grouping, matrix)
        npt.assert_array_equal(obs[0], ["a", "b"])
        npt.assert_array_equal(obs[1], [1, 1, 0])

        grouping = pd.Series(grouping)
        obs = _check_grouping(grouping, matrix)
        npt.assert_array_equal(obs[0], ["a", "b"])
        npt.assert_array_equal(obs[1], [1, 1, 0])

        msg = "`table` contains sample IDs that are absent in `grouping`."
        samples = ["x", "y", "z"]
        with self.assertRaises(ValueError) as cm:
            _check_grouping(grouping, matrix, samples=samples)
        self.assertEqual(str(cm.exception), msg)

        grouping.index = ["x", "y", "z"]
        obs = _check_grouping(grouping, matrix, samples=samples)
        npt.assert_array_equal(obs[0], ["a", "b"])
        npt.assert_array_equal(obs[1], [1, 1, 0])

        msg = "Sample counts in `table` and `grouping` are not consistent."
        grouping = ["b", "c", "a", "b"]
        with self.assertRaises(ValueError) as cm:
            _check_grouping(grouping, matrix)
        self.assertEqual(str(cm.exception), msg)

        grouping = pd.Series(grouping)
        with self.assertRaises(ValueError) as cm:
            _check_grouping(grouping, matrix)
        self.assertEqual(str(cm.exception), msg)

        grouping.index = ["y", "z", "x", "w"]
        samples = ["x", "y", "z"]
        obs = _check_grouping(grouping, matrix, samples=samples)
        npt.assert_array_equal(obs[0], ["a", "b", "c"])
        npt.assert_array_equal(obs[1], [0, 1, 2])

        msg = "Cannot handle missing values in `grouping`."
        grouping = np.array([1.0, np.nan, 3.0])
        with self.assertRaises(ValueError) as cm:
            _check_grouping(grouping, matrix)
        self.assertEqual(str(cm.exception), msg)

        grouping = [1, None, 3]
        with self.assertRaises(ValueError) as cm:
            _check_grouping(grouping, matrix)
        self.assertEqual(str(cm.exception), msg)

        msg = "`grouping` must be convertible to a 1-D vector."
        grouping = np.array([["a", "b"], ["c", "g"], ["e", "d"]])
        with self.assertRaises(ValueError) as cm:
            _check_grouping(grouping, matrix)
        self.assertEqual(str(cm.exception), msg)

        grouping = 123
        with self.assertRaises(ValueError) as cm:
            _check_grouping(grouping, matrix)
        self.assertEqual(str(cm.exception), msg)

    def test_check_trt_ref_groups(self):
        # two groups
        grouping = ["B", "A", "B", "B", "A", "A", "A", "B"]
        groups, labels = _check_grouping(grouping, np.empty((8, 1)))

        obs = _check_trt_ref_groups("A", "B", groups, labels)
        npt.assert_array_equal(obs[0], [1, 4, 5, 6])
        npt.assert_array_equal(obs[1], [0, 2, 3, 7])

        obs = _check_trt_ref_groups("B", "A", groups, labels)
        npt.assert_array_equal(obs[0], [0, 2, 3, 7])
        npt.assert_array_equal(obs[1], [1, 4, 5, 6])

        # default groups
        obs = _check_trt_ref_groups(None, None, groups, labels)
        npt.assert_array_equal(obs[0], [1, 4, 5, 6])
        npt.assert_array_equal(obs[1], [0, 2, 3, 7])

        obs = _check_trt_ref_groups("A", None, groups, labels)
        npt.assert_array_equal(obs[0], [1, 4, 5, 6])
        npt.assert_array_equal(obs[1], [0, 2, 3, 7])

        obs = _check_trt_ref_groups("B", None, groups, labels)
        npt.assert_array_equal(obs[0], [0, 2, 3, 7])
        npt.assert_array_equal(obs[1], [1, 4, 5, 6])

        msg = "Treatment group C is not found in grouping."
        with self.assertRaises(ValueError) as cm:
            _check_trt_ref_groups("C", None, groups, labels)
        self.assertEqual(str(cm.exception), msg)

        msg = "Reference group D is not found in grouping."
        with self.assertRaises(ValueError) as cm:
            _check_trt_ref_groups("A", "D", groups, labels)
        self.assertEqual(str(cm.exception), msg)

        msg = "Treatment and reference groups must not be identical."
        with self.assertRaises(ValueError) as cm:
            _check_trt_ref_groups("A", "A", groups, labels)
        self.assertEqual(str(cm.exception), msg)
        with self.assertRaises(ValueError) as cm:
            _check_trt_ref_groups(None, "A", groups, labels)
        self.assertEqual(str(cm.exception), msg)

        # one group
        grouping = ["A", "A", "A", "A"]
        groups, labels = _check_grouping(grouping, np.empty((4, 1)))

        msg = "There must be at least two groups in grouping."
        with self.assertRaises(ValueError) as cm:
            _check_trt_ref_groups(None, None, groups, labels)
        self.assertEqual(str(cm.exception), msg)

        # three groups
        grouping = ["A", "C", "B", "B", "C", "A", "A", "C"]
        groups, labels = _check_grouping(grouping, np.empty((8, 1)))

        obs = _check_trt_ref_groups("A", "B", groups, labels)
        npt.assert_array_equal(obs[0], [0, 5, 6])
        npt.assert_array_equal(obs[1], [2, 3])

        obs = _check_trt_ref_groups("C", "A", groups, labels)
        npt.assert_array_equal(obs[0], [1, 4, 7])
        npt.assert_array_equal(obs[1], [0, 5, 6])

        obs = _check_trt_ref_groups("B", None, groups, labels)
        npt.assert_array_equal(obs[0], [2, 3])
        npt.assert_array_equal(obs[1], [0, 1, 4, 5, 6, 7])

        obs = _check_trt_ref_groups(None, "C", groups, labels)
        npt.assert_array_equal(obs[0], [0, 5, 6])
        npt.assert_array_equal(obs[1], [1, 4, 7])

        obs = _check_trt_ref_groups(None, None, groups, labels)
        npt.assert_array_equal(obs[0], [0, 5, 6])
        npt.assert_array_equal(obs[1], [1, 2, 3, 4, 7])

    def test_check_metadata(self):
        mat = np.empty(12).reshape(3, 4)
        df = pd.DataFrame(
            [("Alice", 20, 28.0), ("Bob", 32, 33.0), ("Carol", 25, 26.5)],
            columns=["name", "age", "bmi"],
        )
        obs = _check_metadata(df, mat)
        self.assertIs(obs, df)

        lst = [("Alice", 20, 28.0), ("Bob", 32, 33.0), ("Carol", 25, 26.5)]
        obs = _check_metadata(lst, mat)
        self.assertIsInstance(obs, pd.DataFrame)

        dic = {
            "name": ["Alice", "Bob", "Carol"],
            "age": [20, 32, 25],
            "bmi": [28.0, 33.0, 26.5],
        }
        obs = _check_metadata(dic, mat)
        self.assertIsInstance(obs, pd.DataFrame)

        arr = np.array(
            [("Alice", 20, 28.0), ("Bob", 32, 33.0), ("Carol", 25, 26.5)],
            dtype=[("name", "U10"), ("age", "i4"), ("bmi", "f4")],
        )
        obs = _check_metadata(arr, mat)
        self.assertIsInstance(obs, pd.DataFrame)

        msg = "Metadata must be a pandas DataFrame"
        with self.assertRaisesRegex(TypeError, msg):
            _check_metadata(42, mat)
        with self.assertRaisesRegex(TypeError, msg):
            _check_metadata("hello", mat)

        msg = "Sample counts in table and metadata are not consistent."
        with self.assertRaises(ValueError) as cm:
            _check_metadata(df, mat.reshape(4, 3))
        self.assertEqual(str(cm.exception), msg)

        df.index = ["a", "b", "c"]
        obs = _check_metadata(df, mat)
        self.assertIs(obs, df)

        # check sample IDs
        samples = ["a", "b", "c"]
        obs = _check_metadata(df, mat, samples=samples)
        self.assertIs(obs, df)

        # reorder samples
        samples = ["b", "c", "a"]
        obs = _check_metadata(df, mat, samples=samples)
        self.assertIsNot(obs, df)
        pdt.assert_index_equal(obs.index, pd.Index(samples))

        # filter and reorder samples
        samples = ["c", "b"]
        obs = _check_metadata(df, mat, samples=samples)
        self.assertIsNot(obs, df)
        pdt.assert_index_equal(obs.index, pd.Index(samples))

        msg = "Metadata contains sample IDs that are absent in the table."
        samples = ["a", "b", "x"]
        with self.assertRaises(ValueError) as cm:
            _check_metadata(df, mat, samples=samples)
        self.assertEqual(str(cm.exception), msg)

        msg = "Cannot handle missing values in metadata."
        df = pd.DataFrame(np.array([1.0, np.nan, 2.0]).reshape(3, -1))
        with self.assertRaises(ValueError) as cm:
            _check_metadata(df, mat)
        self.assertEqual(str(cm.exception), msg)
        df = pd.DataFrame(np.array([1.0, None, 2.0]).reshape(3, -1))
        with self.assertRaises(ValueError) as cm:
            _check_metadata(df, mat)
        self.assertEqual(str(cm.exception), msg)

    def test_build_dmatrix(self):
        meta = pd.DataFrame(
            {
                "num": [1, 2, 3],  # as continuous
                "str": ["orange", "apple", "pear"],  # sorted alphabetically
                "num_str": ["1", "2", "3"],  # categorical
                "bool": [True, False, True],  # categorical
                "cat": pd.Categorical(
                    ["red", "blue", "blue"], categories=["red", "blue"], ordered=True
                ),
            }
        )  # no sorting
        obs = _build_dmatrix("num + str + num_str + bool + cat", meta)
        exp_covars = [
            "Intercept",
            "str[T.orange]",
            "str[T.pear]",
            "num_str[T.2]",
            "num_str[T.3]",
            "bool[T.True]",
            "cat[T.blue]",
            "num",
        ]  # continuous variable moves after categorical
        exp_mat = np.array(
            [
                [1, 1, 0, 0, 0, 1, 0, 1],
                [1, 0, 0, 1, 0, 0, 1, 2],
                [1, 0, 1, 0, 1, 1, 1, 3],
            ],
            dtype=float,
        )
        self.assertListEqual(obs.design_info.column_names, exp_covars)
        npt.assert_array_equal(obs, exp_mat)

        # specify data type
        obs = _build_dmatrix("num", meta, dtype=np.float32)
        self.assertEqual(obs.dtype, np.float32)
        npt.assert_array_equal(obs, [[1, 1], [1, 2], [1, 3]])

    def test_check_sig_test(self):
        from scipy.stats import ttest_ind, mannwhitneyu, f_oneway, kruskal

        obs = _check_sig_test(ttest_ind)
        self.assertIs(obs, ttest_ind)

        obs = _check_sig_test("ttest_ind")
        self.assertIs(obs, ttest_ind)

        obs = _check_sig_test(f_oneway)
        self.assertIs(obs, f_oneway)

        obs = _check_sig_test("f_oneway")
        self.assertIs(obs, f_oneway)

        msg = 'Function "not_a_test" does not exist under scipy.stats.'
        with self.assertRaises(ValueError) as cm:
            _check_sig_test("not_a_test")
        self.assertEqual(str(cm.exception), msg)

        msg = "`sig_test` must be a function or a string."
        with self.assertRaises(TypeError) as cm:
            _check_sig_test(123)
        self.assertEqual(str(cm.exception), msg)

        msg = (
            '"mannwhitneyu" is a two-way statistical test whereas 3 sample '
            "groups were provided."
        )
        with self.assertRaises(ValueError) as cm:
            _check_sig_test(mannwhitneyu, n_groups=3)
        self.assertEqual(str(cm.exception), msg)

        obs = _check_sig_test(mannwhitneyu, n_groups=2)
        obs = _check_sig_test(kruskal, n_groups=5)


class AdjustPvaluesTests(TestCase):
    def test_methods(self):
        pval = np.array([0.04, 0.01, 0.03, 0.2])
        original = pval.copy()
        for method in ("holm", "holm-bonferroni", "HOLM"):
            obs = _adjust_pvalues(pval, method)
            npt.assert_allclose(obs, [0.09, 0.04, 0.09, 0.2])
        for method in ("bh", "benjamini-hochberg", "BH"):
            obs = _adjust_pvalues(pval, method)
            npt.assert_allclose(obs, [0.16 / 3, 0.04, 0.16 / 3, 0.2])
        npt.assert_array_equal(_adjust_pvalues(pval), obs)
        npt.assert_array_equal(pval, original)
        self.assertFalse(np.shares_memory(obs, pval))

    def test_bonferroni_and_by(self):
        pval = np.array([0.04, 0.01, 0.03, 0.2])
        for method in ("bonferroni", "bonf", "BONFERRONI"):
            npt.assert_allclose(_adjust_pvalues(pval, method), [0.16, 0.04, 0.12, 0.8])
        # H_4 = 25/12; scale the BH values by this factor.
        for method in ("by", "benjamini-yekutieli", "BY"):
            npt.assert_allclose(
                _adjust_pvalues(pval, method), [1 / 9, 1 / 12, 1 / 9, 5 / 12]
            )

    def test_ties_and_bounds(self):
        for method in ("holm", "bh", "bonf", "by"):
            obs = _adjust_pvalues([1, 0.5, 0, 0.5], method)
            exp = [1, 2 / 3, 0, 2 / 3] if method == "bh" else [1, 1, 0, 1]
            npt.assert_allclose(obs, exp)
            npt.assert_array_equal(_adjust_pvalues(np.zeros(5), method), 0)
            npt.assert_array_equal(_adjust_pvalues(np.ones(5), method), 1)

    def test_nan(self):
        # Expected results match R p.adjust with its default comparison count.
        pval = np.array(
            [
                [0.01, np.nan, 0.4],
                [np.nan, np.nan, 0.2],
                [0.04, np.nan, np.nan],
                [np.nan, np.nan, 0.1],
            ]
        )
        original = pval.copy()
        for method in ("holm", "bh"):
            exp = np.array(
                [
                    [0.02, np.nan, 0.4],
                    [np.nan, np.nan, 0.4],
                    [0.04, np.nan, np.nan],
                    [np.nan, np.nan, 0.3],
                ]
            )
            if method == "bh":
                exp[1, 2] = 0.3
            npt.assert_allclose(_adjust_pvalues(pval, method), exp)
            npt.assert_array_equal(pval, original)
            obs = _adjust_pvalues([np.nan, 0.04, np.nan], method)
            npt.assert_array_equal(obs, [np.nan, 0.04, np.nan])

    def test_axes(self):
        from statsmodels.stats.multitest import multipletests

        rng = np.random.default_rng(42)
        pval = rng.random((3, 4, 5)) ** 4
        pval[0, 1, 2] = np.nan
        original = pval.copy()
        for method, sm_method in (
            ("holm", "holm"),
            ("bh", "fdr_bh"),
            ("bonferroni", "bonferroni"),
            ("by", "fdr_by"),
        ):
            for axis in range(3):
                exp = np.empty_like(pval)
                data = np.moveaxis(pval, axis, -1)
                result = np.moveaxis(exp, axis, -1)
                for idx in np.ndindex(data.shape[:-1]):
                    col = data[idx]
                    valid = ~np.isnan(col)
                    result[idx] = np.nan
                    result[idx][valid] = multipletests(col[valid], method=sm_method)[1]
                for ax in (axis, axis - 3, np.int64(axis)):
                    obs = _adjust_pvalues(pval, method, axis=ax)
                    npt.assert_allclose(obs, exp, rtol=1e-14, atol=0)
                view = pval.transpose(2, 1, 0)[::-1]
                out = np.empty_like(pval).transpose(2, 1, 0)[::-1]
                obs = _adjust_pvalues(view, method, axis=2 - axis, out=out)
                self.assertIs(obs, out)
                npt.assert_allclose(
                    obs, exp.transpose(2, 1, 0)[::-1], rtol=1e-14, atol=0
                )
        npt.assert_array_equal(pval, original)

    def test_axis_none(self):
        pval = np.array([[0.04, 0.01], [0.03, 0.2]])
        exp = [[0.09, 0.04], [0.09, 0.2]]
        npt.assert_allclose(_adjust_pvalues(pval, "holm", axis=None), exp)
        for value in (0.04, np.nan):
            obs = _adjust_pvalues(value, axis=None)
            self.assertEqual(obs.shape, ())
            npt.assert_array_equal(obs, value)
        out = np.array(0.04)
        self.assertIs(_adjust_pvalues(out, axis=None, out=out), out)
        npt.assert_array_equal(out, 0.04)
        pval[0, 0] = np.nan
        exp = [[np.nan, 0.03], [0.06, 0.2]]
        npt.assert_allclose(_adjust_pvalues(pval, "holm", axis=None), exp)

    def test_empty_and_singleton(self):
        for method in ("holm", "bh", "bonferroni", "by"):
            for shape in ((0,), (0, 3), (3, 0), (2, 0, 4)):
                pval = np.empty(shape)
                for axis in (*range(len(shape)), None):
                    obs = _adjust_pvalues(pval, method, axis=axis)
                    npt.assert_array_equal(obs, pval)
            pval = np.array([[0.01, np.nan, 0.8]])
            npt.assert_array_equal(_adjust_pvalues(pval, method), pval)
            out = np.empty_like(pval)
            self.assertIs(_adjust_pvalues(pval, method, out=out), out)
            npt.assert_array_equal(out, pval)

    def test_dtypes(self):
        for dtype in (np.float16, np.float32, np.float64, np.longdouble):
            pval = np.array([0.04, 0.01, 0.03, 0.2], dtype=dtype)
            for method in ("holm", "bh", "bonferroni", "by"):
                obs = _adjust_pvalues(pval, method)
                self.assertEqual(obs.dtype, dtype)
                exp = _adjust_pvalues(pval.astype(np.float64), method)
                # The reference is limited to float64 even for longdouble.
                tol = 2 * max(np.finfo(dtype).eps, np.finfo(np.float64).eps)
                npt.assert_allclose(obs, exp, rtol=tol)

        # Non-floating point data types are prohibited.
        msg = "`pval` must have a floating-point data type."
        for dtype in (np.int8, np.uint64):
            with self.assertRaises(TypeError) as cm:
                _adjust_pvalues(np.array([0, 1, 1], dtype=dtype))
            self.assertEqual(str(cm.exception), msg)

        # Low-precision output must not overflow during intermediate scaling.
        for method in ("holm", "bh", "bonferroni", "by"):
            with np.errstate(over="raise", invalid="raise"):
                obs = _adjust_pvalues(np.ones(70000, dtype=np.float16), method)
            npt.assert_array_equal(obs, 1)

    def test_layouts_and_out(self):
        pval = np.array(
            [
                [0.04, np.nan, 0.1],
                [0.01, 0.04, 0.4],
                [0.03, 0.01, 0.2],
                [0.2, 0.2, np.nan],
            ]
        )
        for method in ("holm", "bh", "bonferroni", "by"):
            for p in (
                pval.copy(),
                np.asfortranarray(pval),
                pval.T,
                pval[::-1, ::-1],
                pval[::2, ::2],
            ):
                original = p.copy()
                for axis in (0, 1, None):
                    exp = _adjust_pvalues(p.copy(), method, axis=axis)
                    npt.assert_allclose(_adjust_pvalues(p, method, axis=axis), exp)
                    # Use a strided buffer so reshaping it would silently copy.
                    backing = np.full((p.shape[0] * 2, p.shape[1] * 2), -1.0)
                    out = backing[::2, ::-2]
                    obs = _adjust_pvalues(p, method, axis=axis, out=out)
                    self.assertIs(obs, out)
                    npt.assert_allclose(out, exp)
                    npt.assert_array_equal(backing[1::2], -1)
                    npt.assert_array_equal(p, original)
                    work = p.copy(order="K")
                    self.assertIs(
                        _adjust_pvalues(work, method, axis=axis, out=work), work
                    )
                    npt.assert_allclose(work, exp)
        # Exact aliasing also works on a reversed, noncontiguous input.
        work = pval.copy()[::-1, ::-1]
        exp = _adjust_pvalues(work)
        _adjust_pvalues(work, out=work)
        npt.assert_allclose(work, exp)
        pval.flags.writeable = False
        npt.assert_allclose(_adjust_pvalues(pval), _adjust_pvalues(pval.copy()))
        pval = np.array([0.01, 0.04], dtype=np.float32)
        out = np.empty_like(pval)
        self.assertIs(_adjust_pvalues(pval, out=out), out)
        npt.assert_allclose(out, [0.02, 0.04])

    def test_varying_family_sizes(self):
        from statsmodels.stats.multitest import multipletests

        pval = np.tile([0.04, 0.01, 0.03, 0.2, 0.6], (6, 1)).T
        pval[:2, 1] = np.nan
        pval[:4, 2] = np.nan
        pval[:, 3] = np.nan
        pval[::2, 4] = np.nan
        for method, sm_method in (
            ("holm", "holm"),
            ("bh", "fdr_bh"),
            ("bonferroni", "bonferroni"),
            ("by", "fdr_by"),
        ):
            exp = np.full_like(pval, np.nan)
            for col in range(pval.shape[1]):
                valid = ~np.isnan(pval[:, col])
                if valid.any():
                    values = pval[valid, col]
                    exp[valid, col] = multipletests(values, method=sm_method)[1]
            npt.assert_allclose(_adjust_pvalues(pval, method), exp)
            work = pval.copy()
            _adjust_pvalues(work, method, out=work)
            npt.assert_allclose(work, exp)

    def test_n_tests(self):
        from statsmodels.stats.multitest import multipletests

        pval = np.array(
            [[0.01, 0.4, np.nan], [0.04, np.nan, np.nan], [0.2, 0.01, np.nan]]
        )
        original = pval.copy()
        for method, sm_method in (
            ("bonf", "bonferroni"),
            ("holm", "holm"),
            ("bh", "fdr_bh"),
            ("by", "fdr_by"),
            ("sidak", "sidak"),
            ("hommel", "hommel"),
        ):
            for axis in (0, 1, None):
                for n_tests in (5, 10, 10.0):
                    exp = np.full_like(pval, np.nan)
                    if axis is None:
                        families = [(pval.ravel(), exp.reshape(-1))]
                    else:
                        families = zip(
                            np.moveaxis(pval, axis, -1), np.moveaxis(exp, axis, -1)
                        )
                    for col, dest in families:
                        valid = ~np.isnan(col)
                        n = valid.sum()
                        if n:
                            padded = np.pad(
                                col[valid], (0, int(n_tests) - n), constant_values=1.0
                            )
                            dest[valid] = multipletests(padded, method=sm_method)[1][:n]
                    obs = _adjust_pvalues(pval, method, axis=axis, n_tests=n_tests)
                    npt.assert_allclose(obs, exp, rtol=1e-14, atol=0)
                    work = pval.copy()
                    self.assertIs(
                        _adjust_pvalues(
                            work, method, axis=axis, n_tests=n_tests, out=work
                        ),
                        work,
                    )
                    npt.assert_allclose(work, exp, rtol=1e-14, atol=0)
        npt.assert_array_equal(pval, original)

    def test_n_tests_fractional(self):
        # R: p.adjust(c(.01, .02, .03), method, n = 7.5).
        # BY uses sum(1 / (1:7.5)) = H_7, not a continuous harmonic number.
        expected = {
            "bonf": [0.075, 0.15, 0.225],
            "holm": [0.075, 0.13, 0.165],
            "bh": [0.075] * 3,
            "by": [0.1944642857142857] * 3,
            # R's "hochberg": (n + 1 - i) * p, step-up.
            "simes-hochberg": [0.075, 0.13, 0.165],
            # 1 - (1 - p) ^ m, with m = 7.5, 6.5, 5.5 for Holm-Sidak (step-down).
            "sidak": [1 - 0.99**7.5, 1 - 0.98**7.5, 1 - 0.97**7.5],
            "holm-sidak": [1 - 0.99**7.5, 1 - 0.98**6.5, 1 - 0.97**5.5],
        }
        aliases = {
            "bonf": "b",
            "holm": "h",
            "bh": "fdr_bh",
            "by": "fdr_by",
            "simes-hochberg": "hochberg",
            "sidak": "s",
            "holm-sidak": "hs",
        }
        for method, exp in expected.items():
            for name in (method, aliases[method]):
                pval = np.array([[0.03, np.nan, 0.01, 0.02]])
                target = np.array([[exp[2], np.nan, exp[0], exp[1]]])
                for axis in (1, None):
                    work = pval.copy()
                    obs = _adjust_pvalues(work, name, axis=axis, n_tests=7.5, out=work)
                    self.assertIs(obs, work)
                    npt.assert_allclose(obs, target, rtol=1e-14)
        for method in ("hommel", "ho"):
            with self.assertRaisesRegex(ValueError, "Fractional `n_tests`"):
                _adjust_pvalues(np.array([0.01]), method, n_tests=7.5)

    def test_n_tests_fractional_scope(self):
        # Fractional sizes are a formal device for an inflated family size (as in
        # the mdFDR correction of ANCOM-BC2), valid for methods whose adjusted
        # p-values only grow with the size. Hommel's procedure and the adaptive
        # two-stage and GBS procedures require an integer number of tests.
        integer_only = (
            "hommel",
            "ho",
            "fdr_tsbh",
            "fdr_2sbh",
            "fdr_tsbky",
            "fdr_2sbky",
            "fdr_twostage",
            "fdr_gbs",
            "FDR_GBS",
        )
        fractional_ok = (
            "bonf",
            "holm",
            "bh",
            "by",
            "sidak",
            "holm-sidak",
            "hochberg",
            "h",
            "fdr_bh",
            "hs",
            "sh",
        )
        pval = np.array([0.001, 0.008, 0.039, 0.041, 0.042, 0.06])
        for method in integer_only:
            self.assertFalse(_accepts_fractional_n_tests(method), method)
            for n_tests in (7.5, 6.5, np.float32(8.25)):
                with self.assertRaisesRegex(
                    ValueError, "Fractional `n_tests` .* requires an integer"
                ):
                    _adjust_pvalues(pval, method, n_tests=n_tests)
            # whole numbers in any type are fine and equal the integer size
            exp = _adjust_pvalues(pval, method, n_tests=9)
            for n_tests in (9.0, np.float32(9), np.int64(9)):
                npt.assert_array_equal(
                    _adjust_pvalues(pval, method, n_tests=n_tests), exp
                )
        for method in fractional_ok:
            self.assertTrue(_accepts_fractional_n_tests(method), method)
            # adjusted p-values never decrease as the size grows, so any size at
            # least as large as the true one is conservative
            prev = _adjust_pvalues(pval, method, n_tests=6)
            for n_tests in (6.5, 7, 7.25, 9.9, 10, 100.5):
                cur = _adjust_pvalues(pval, method, n_tests=n_tests)
                self.assertTrue((cur >= prev - 1e-15).all(), (method, n_tests))
                prev = cur
        self.assertTrue(_accepts_fractional_n_tests(None))

    def test_general_function_keeps_all_methods(self):
        # Restrictions on the methods of specific analyses (e.g., the mdFDR
        # correction of ANCOM-BC2, which needs an FWER method) do not apply here.
        pval = np.array([0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205])
        everything = (
            "bonf",
            "holm",
            "bh",
            "by",
            "sidak",
            "holm-sidak",
            "hochberg",
            "hommel",
            "fdr_tsbh",
            "fdr_tsbky",
            "fdr_gbs",
        )
        for method in everything:
            for n_tests in (None, 8, 12):
                obs = _adjust_pvalues(pval, method, n_tests=n_tests)
                self.assertTrue(((obs >= 0) & (obs <= 1)).all(), (method, n_tests))
                if method not in ("fdr_tsbh", "fdr_tsbky", "fdr_gbs"):
                    # adaptive methods may go below the raw p-values
                    self.assertTrue((obs >= pval).all(), (method, n_tests))
        # which of them control the family wise error rate
        fwer = (
            "bonf",
            "bonferroni",
            "holm",
            "holm-bonferroni",
            "hochberg",
            "simes-hochberg",
            "sidak",
            "holm-sidak",
            "hommel",
            "b",
            "h",
            "s",
            "hs",
            "sh",
            "ho",
            "HOLM",
        )
        for method in fwer:
            self.assertTrue(_is_fwer_method(method), method)
        for method in (
            "bh",
            "by",
            "fdr_bh",
            "fdr_tsbh",
            "fdr_tsbky",
            "fdr_gbs",
            "nope",
            None,
            5,
        ):
            self.assertFalse(_is_fwer_method(method), method)

    def test_bonferroni_and_sidak_elementwise(self):
        # These two are computed on the whole array at once. Check them against
        # the formulas applied family by family, for any axis, NaNs (including whole
        # families), explicit sizes, layouts and output buffers.
        rng = np.random.default_rng(12)
        base = rng.uniform(0, 0.3, size=(6, 5, 4))
        base[rng.random(base.shape) < 0.2] = np.nan
        base[:, 2, 1] = np.nan  # a whole family along axis 1
        base[1, :, 3] = np.nan  # a whole family along axis 0 and 1 slices
        base[0, 0, 0] = 1.0
        base[2, 3, 2] = 0.0

        def expected(pval, method, axis, n_tests):
            out = np.full(pval.shape, np.nan)
            moved = np.moveaxis(pval, axis, -1)
            res = np.moveaxis(out, axis, -1)
            for idx in np.ndindex(moved.shape[:-1]):
                col = moved[idx]
                valid = ~np.isnan(col)
                if not valid.any():
                    continue
                m = valid.sum() if n_tests is None else n_tests
                if method == "bonferroni":
                    res[idx][valid] = np.minimum(col[valid] * m, 1)
                else:
                    res[idx][valid] = 1 - (1 - col[valid]) ** m
            return out

        for method in ("bonferroni", "sidak"):
            for axis in (0, 1, 2, -1):
                for n_tests in (None, 8, 9.5):
                    exp = expected(base, method, axis, n_tests)
                    for layout in (np.ascontiguousarray, np.asfortranarray):
                        pval = layout(base)
                        original = pval.copy()
                        obs = _adjust_pvalues(pval, method, axis=axis, n_tests=n_tests)
                        npt.assert_allclose(obs, exp, rtol=1e-12, atol=1e-15)
                        npt.assert_array_equal(pval, original)  # input untouched
                        # in place, and into a strided buffer
                        work = pval.copy()
                        res = _adjust_pvalues(
                            work, method, axis=axis, n_tests=n_tests, out=work
                        )
                        self.assertIs(res, work)
                        npt.assert_array_equal(work, obs)
                        buf = np.zeros((12, 10, 8))
                        strided = buf[::2, ::2, ::2]
                        res = _adjust_pvalues(
                            pval, method, axis=axis, n_tests=n_tests, out=strided
                        )
                        self.assertIs(res, strided)
                        npt.assert_array_equal(strided, obs)
            # one family for the whole array
            exp = expected(base.reshape(-1), method, 0, None).reshape(base.shape)
            obs = _adjust_pvalues(base, method, axis=None)
            npt.assert_allclose(obs, exp, rtol=1e-12, atol=1e-15)

    def test_elementwise_methods_keep_extended_precision(self):
        # For long double p-values, the product and the exponential must not be
        # calculated in float64, as before they were computed on the whole array.
        pval = np.array(
            [0.1234567890123456789, 0.3, 0.0000345678901234567891], dtype=np.longdouble
        )
        total = np.float64(7)
        obs = _adjust_pvalues(pval, "bonferroni", n_tests=7)
        npt.assert_array_equal(obs, np.minimum(pval * total, 1))
        obs = _adjust_pvalues(pval, "sidak", n_tests=7)
        npt.assert_array_equal(obs, -np.expm1(total * np.log1p(-pval)))
        self.assertEqual(obs.dtype, np.longdouble)
        if np.finfo(np.longdouble).eps < np.finfo(np.float64).eps:  # extended precision
            lo = _adjust_pvalues(pval.astype(np.float64), "bonferroni", n_tests=7)
            self.assertTrue(
                (
                    obs != _adjust_pvalues(pval.astype(np.float64), "sidak", n_tests=7)
                ).any()
            )
            self.assertTrue(
                (_adjust_pvalues(pval, "bonferroni", n_tests=7) != lo).any()
            )

    def test_pvalue_range(self):
        # Values outside [0, 1] (including infinities) are rejected for every method,
        # wherever they are, and nothing is written. NaN, 0 and 1 are valid.
        msg = "`pval` must be in the range [0, 1] (or NaN)."
        for method in sorted(_METHODS):
            for bad in (-1e-12, -np.inf, 1 + 1e-12, 2.0, np.inf):
                for pos in (0, 3):
                    pval = np.array([0.01, 0.2, np.nan, 0.5])
                    pval[pos] = bad
                    out = np.full(4, -7.0)
                    with self.assertRaises(ValueError) as cm:
                        _adjust_pvalues(pval, method, out=out)
                    self.assertEqual(str(cm.exception), msg)
                    npt.assert_array_equal(out, -7.0)
            obs = _adjust_pvalues(np.array([0.0, np.nan, 1.0, 0.5]), method)
            self.assertTrue(np.isnan(obs[1]))
            self.assertTrue(((obs[[0, 2, 3]] >= 0) & (obs[[0, 2, 3]] <= 1)).all())
        # A bad value in a different family still fails the whole call.
        with self.assertRaises(ValueError):
            _adjust_pvalues(np.array([[0.1, 0.2], [0.3, 1.5]]), "holm", axis=1)
        # All-NaN input is fine; no correction skips the check.
        self.assertTrue(np.isnan(_adjust_pvalues(np.full(3, np.nan))).all())
        npt.assert_array_equal(_adjust_pvalues([2.0, 0.1], None), [2.0, 0.1])

    def test_out_validation(self):
        pval = np.array([0.01, 0.04, 0.03])
        for out, exc in (
            (np.empty(2), ValueError),
            (np.empty((3, 1)), ValueError),
            (np.empty(3, dtype=np.float32), ValueError),
            (np.empty(3, dtype=np.int64), ValueError),
            ([0.0, 0.0, 0.0], TypeError),
        ):
            for method in ("bh", "bonf", None):
                with self.assertRaises(exc):
                    _adjust_pvalues(pval, method, out=out)
        # Even for empty input and for a failed call, valid arguments stay untouched.
        with self.assertRaises(ValueError):
            _adjust_pvalues(np.empty(0), out=np.empty(1))
        out = np.empty(3)
        self.assertIs(_adjust_pvalues(pval, out=out), out)

    def test_lfdr_values(self):
        # Worked by hand: the slope of the least concave majorant of the empirical cdf
        # on each block of p-values, and the local FDR is 1 / slope, capped at one.
        # [0.2, 0.2, 0.4]: 2 of 3 in (0, 0.2] (slope 10 / 3), 1 in (0.2, 0.4] (5 / 3).
        npt.assert_allclose(_adjust_pvalues([0.2, 0.2, 0.4], "lfdr"), [0.3, 0.3, 0.6])
        # A single p-value, and all ones: the density cannot exceed one beyond them.
        npt.assert_allclose(_adjust_pvalues([0.3], "lfdr"), [0.3])
        npt.assert_array_equal(_adjust_pvalues([1.0, 1.0], "lfdr"), [1, 1])
        # An increasing density is pooled into one block: 4 of 4 in (0, 0.8].
        npt.assert_allclose(_adjust_pvalues([0.2, 0.4, 0.6, 0.8], "lfdr"), [0.8] * 4)
        # Unobserved tests have p-values of one. [0.01, 0.02, 0.03] among 5: the
        # first three in (0, 0.03] have a slope of 3 / (5 * 0.03).
        npt.assert_allclose(
            _adjust_pvalues([0.01, 0.02, 0.03], "lfdr", n_tests=5), [0.05] * 3
        )
        # Order and NaN do not matter, and a zero has a local FDR of zero (statsmodels
        # raises an error for it): 2 of 5 at zero, then 3 in (0, 0.01], and so on.
        pval = np.array([0.9, np.nan, 0.0, 0.2, 0.01, 0.0])
        obs = _adjust_pvalues(pval, "lfdr")
        npt.assert_allclose(obs, [1, np.nan, 0, 0.95, 0.05, 0])
        # The local FDR does not decrease with the p-value.
        rng = np.random.default_rng(5)
        for _ in range(50):
            p = rng.beta(0.4, 2, size=int(rng.integers(2, 80)))
            q = _adjust_pvalues(p, "lfdr")
            self.assertTrue((np.diff(q[np.argsort(p)]) >= -1e-15).all())
            self.assertTrue(((q >= 0) & (q <= 1)).all())

    def test_lfdr_matches_statsmodels(self):
        from statsmodels.stats.multitest import multipletests, multitest_methods_names

        if "lfdr" not in multitest_methods_names:
            self.skipTest("statsmodels without lfdr (needs SciPy 1.12)")
        rng = np.random.default_rng(1)
        for _ in range(300):
            n = int(rng.integers(1, 50))
            kind = int(rng.integers(0, 5))
            p = [
                rng.uniform(0, 1, n),
                rng.uniform(0, 0.05, n) ** 2 + 1e-12,
                np.round(rng.uniform(0.05, 1, n), 1),  # ties
                rng.choice([0.2, 0.5, 1.0], n),
                np.sort(rng.beta(0.3, 2, n)) + 1e-9,
            ][kind].clip(1e-12, 1)
            pad = int(rng.choice([0, 0, 1, 3, 40]))
            exp = multipletests(np.r_[p, np.ones(pad)], method="lfdr")[1][:n]
            for name in ("lfdr", "LFDR"):
                obs = _adjust_pvalues(p, name, n_tests=n + pad if pad else None)
                npt.assert_allclose(obs, exp, rtol=1e-11, atol=1e-14)
        # Along an axis, with NaNs, as the families are corrected independently.
        pval = rng.uniform(0, 1, size=(12, 5))
        pval[rng.random(pval.shape) < 0.2] = np.nan
        obs = _adjust_pvalues(pval, "lfdr", axis=0)
        for j in range(5):
            valid = ~np.isnan(pval[:, j])
            npt.assert_allclose(
                obs[valid, j], multipletests(pval[valid, j], method="lfdr")[1]
            )
            self.assertTrue(np.isnan(obs[~valid, j]).all())

    def test_lfdr_large_families(self):
        # Many distinct p-values are pruned in bulk before the sequential pooling. The
        # result must be that of the sequential pooling alone, and of statsmodels.
        from unittest import mock

        from skbio.stats.composition import _utils

        rng = np.random.default_rng(7)
        n = 1500
        i = np.arange(1, n + 1)
        families = {
            "uniform": rng.uniform(0, 1, n),
            "signal": np.r_[rng.beta(0.3, 3, n // 5), rng.uniform(0, 1, n - n // 5)],
            "ties": np.round(rng.beta(0.5, 2, n), 2) + 1e-3,
            "mass at one": np.r_[rng.uniform(0, 1, 1000), np.ones(500)],
            "increasing density": np.sqrt(rng.uniform(0, 1, n)),
            # Strictly decreasing density, then a mass at one: bulk pruning removes
            # one vertex per round, and must hand over to the sequential pooling.
            "cascade": np.r_[(i / n) ** 2 * 0.999, np.ones(n)],
            "zeros": np.r_[np.zeros(100), rng.uniform(0, 1, n)],
        }
        for name, pval in families.items():
            pval = rng.permutation(pval)
            obs = _adjust_pvalues(pval, "lfdr")
            with mock.patch.object(_utils, "_LFDR_PRUNE_MIN", 10**12):
                exp = _adjust_pvalues(pval, "lfdr")  # no bulk pruning
            npt.assert_allclose(obs, exp, rtol=1e-12, atol=1e-15, err_msg=name)
            if name != "zeros":  # statsmodels raises an error for them
                from statsmodels.stats.multitest import multipletests

                exp = multipletests(pval, method="lfdr")[1]
                npt.assert_allclose(obs, exp, rtol=1e-11, atol=1e-14, err_msg=name)

    def test_lfdr_scope(self):
        # Like the other adaptive methods, it takes an integer number of tests, and
        # it does not control the family-wise error rate, so it is not for mdFDR.
        with self.assertRaises(ValueError):
            _adjust_pvalues([0.01, 0.2], "lfdr", n_tests=2.5)
        self.assertFalse(_accepts_fractional_n_tests("lfdr"))
        self.assertFalse(_is_fwer_method("lfdr"))
        # It does not depend on alpha, and it keeps the data type.
        pval = np.array([0.01, 0.04, 0.2, 0.7], dtype=np.float32)
        obs = _adjust_pvalues(pval, "lfdr", alpha=0.01)
        npt.assert_array_equal(obs, _adjust_pvalues(pval, "lfdr", alpha=0.2))
        self.assertEqual(obs.dtype, np.float32)

    def test_method_names_and_aliases(self):
        # Every accepted name resolves once to one of the canonical names, which
        # are the only ones the code dispatches on.
        self.assertTrue(set(_ALIASES.values()) <= _METHODS)
        self.assertFalse(set(_ALIASES) & _METHODS)  # no name is both
        self.assertTrue(_INTEGER_N_TESTS <= _METHODS)
        self.assertTrue(_FWER_METHODS <= _METHODS)
        rng = np.random.default_rng(4)
        pval = rng.uniform(0, 0.3, size=(12, 3))
        pval[rng.random(pval.shape) < 0.15] = np.nan
        for alias, method in _ALIASES.items():
            exp = _adjust_pvalues(pval, method, n_tests=14)
            for name in (alias, alias.upper(), alias.title()):
                npt.assert_array_equal(_adjust_pvalues(pval, name, n_tests=14), exp)
            self.assertEqual(_is_fwer_method(alias), _is_fwer_method(method), alias)
            self.assertEqual(
                _accepts_fractional_n_tests(alias),
                _accepts_fractional_n_tests(method),
                alias,
            )
        # every canonical method is implemented and leaves its input untouched
        for method in sorted(_METHODS):
            orig = pval.copy()
            obs = _adjust_pvalues(pval, method)
            npt.assert_array_equal(pval, orig)
            self.assertEqual(np.isnan(obs).sum(), np.isnan(pval).sum())
            valid = obs[~np.isnan(obs)]
            self.assertTrue(((valid >= 0) & (valid <= 1)).all())
        # a method listed but not implemented is an error, not another algorithm
        with patch.object(_utils, "_METHODS", _METHODS | {"new-method"}):
            with self.assertRaisesRegex(NotImplementedError, "new-method"):
                _adjust_pvalues(np.array([0.01, 0.02]), "new-method")

    def test_aliases_mean_what_they_say(self):
        # The test above only shows that an alias equals its target. Check the
        # targets independently: statsmodels defines most aliases, and the longer
        # names it does not know are listed here.
        from statsmodels.stats.multitest import multipletests

        long_names = {
            "bonferroni": "bonf",
            "holm-bonferroni": "holm",
            "simes-hochberg": "hochberg",
            "benjamini-hochberg": "bh",
            "benjamini-yekutieli": "by",
        }
        rng = np.random.default_rng(8)
        pval = np.r_[rng.uniform(0, 0.02, 5), rng.uniform(0, 1, 12)]
        for alias, method in _ALIASES.items():
            obs = _adjust_pvalues(pval, alias)
            if alias in long_names:
                self.assertEqual(method, long_names[alias])
                exp = _adjust_pvalues(pval, long_names[alias])
            else:
                exp = multipletests(pval, method=alias, maxiter=1)[1]
            npt.assert_allclose(obs, exp, rtol=1e-12, atol=0, err_msg=alias)
        self.assertEqual(set(long_names) - set(_ALIASES), set())
        # the canonical names, by the names statsmodels gives them
        sm_names = {
            "bonf": "bonferroni",
            "hochberg": "simes-hochberg",
            "bh": "fdr_bh",
            "by": "fdr_by",
        }
        for method in sorted(_METHODS):
            exp = multipletests(pval, method=sm_names.get(method, method), maxiter=1)[1]
            npt.assert_allclose(
                _adjust_pvalues(pval, method), exp, rtol=1e-12, atol=0, err_msg=method
            )

    def test_methods_are_documented(self):
        # Adding a method requires documenting it in the description of the
        # parameter and in the shared section of the module.
        import skbio.stats.composition as composition

        for method in sorted(_METHODS):
            self.assertIn(f'"{method}"', _adjust_pvalues.__doc__, method)
            self.assertIn(f'"{method}"', composition.__doc__, method)

    def test_unknown_method_with_n_tests(self):
        with self.assertRaisesRegex(ValueError, "not an available"):
            _adjust_pvalues(np.array([0.01, 0.02]), "nope", n_tests=2.5)

    def test_n_tests_counts_and_clipping(self):
        pval = np.array([np.nan, 0.01, np.nan, 0.04, np.nan])
        for method in ("bonf", "holm", "bh", "by", "sidak"):
            # The specified count need only cover nonmissing entries.
            obs = _adjust_pvalues(pval, method, n_tests=2)
            npt.assert_allclose(obs, _adjust_pvalues(pval, method), rtol=1e-14)
            obs = _adjust_pvalues(np.array([0.6, 0.8]), method, n_tests=5)
            if method != "sidak":
                npt.assert_array_equal(obs, [1.0, 1.0])
            obs = _adjust_pvalues(np.array([np.nan, np.nan]), method, n_tests=0)
            npt.assert_array_equal(obs, [np.nan, np.nan])
            npt.assert_array_equal(_adjust_pvalues(np.array([]), method, n_tests=5), [])
        npt.assert_array_equal(_adjust_pvalues(pval, None, n_tests=10), pval)
        npt.assert_allclose(_adjust_pvalues(np.array([0.04]), "by", n_tests=1), [0.04])

    def test_n_tests_undersized(self):
        # A declared family smaller than the observed one made the step factors
        # zero or negative: e.g., Hochberg gave [-0.2, -0.2, -0.2].
        pval = np.array([0.02, 0.04, 0.2])
        methods = (
            "bonf",
            "holm",
            "bh",
            "by",
            "sidak",
            "holm-sidak",
            "hochberg",
            "hommel",
            "fdr_tsbh",
            "fdr_tsbky",
            "fdr_gbs",
        )
        msg = r"at least the number of non-NaN p-values .* largest family has 3"
        for method in methods:
            for n_tests in (1, 2, 2.5, 0):
                if n_tests == 2.5 and not _accepts_fractional_n_tests(method):
                    continue  # rejected for being fractional (tested separately)
                with self.assertRaisesRegex(ValueError, msg):
                    _adjust_pvalues(pval, method, n_tests=n_tests)
            # exactly the family size is the smallest valid declaration
            obs = _adjust_pvalues(pval, method, n_tests=3)
            npt.assert_allclose(obs, _adjust_pvalues(pval, method), rtol=1e-12)
            self.assertTrue(((obs >= 0) & (obs <= 1)).all())

    def test_n_tests_counts_non_nan_per_family(self):
        # The family is its non-NaN p-values along `axis`, not the axis length.
        pval = np.array(
            [
                [0.01, 0.2, 0.3],
                [0.02, np.nan, 0.4],
                [0.03, 0.5, np.nan],
                [np.nan, np.nan, np.nan],
                [np.nan, np.nan, np.nan],
            ]
        )
        for method in ("holm", "hochberg", "fdr_tsbh", "hommel"):
            # columns hold 3, 2 and 2 valid values among 5 rows
            obs = _adjust_pvalues(pval, method, n_tests=3)
            self.assertEqual(np.isnan(obs).sum(), np.isnan(pval).sum())
            with self.assertRaisesRegex(ValueError, "largest family has 3"):
                _adjust_pvalues(pval, method, n_tests=2)
            # rows: the largest family has 3 valid values, among the 3 columns
            with self.assertRaisesRegex(ValueError, "largest family has 3"):
                _adjust_pvalues(pval.T, method, axis=0, n_tests=2)
            obs = _adjust_pvalues(pval.T, method, axis=0, n_tests=3)
            self.assertEqual(obs.shape, pval.T.shape)
            # one family for the whole array, with 7 valid values
            with self.assertRaisesRegex(ValueError, "largest family has 7"):
                _adjust_pvalues(pval, method, axis=None, n_tests=6)
            _adjust_pvalues(pval, method, axis=None, n_tests=7)

    def test_n_tests_nonfinite_or_invalid(self):
        pval = np.array([0.02, 0.04, 0.2])
        msg = "finite, non-negative number"
        for method in (
            "bonf",
            "holm",
            "bh",
            "by",
            "sidak",
            "hochberg",
            "hommel",
            "fdr_tsbh",
            "fdr_gbs",
        ):
            for n_tests in (
                np.nan,
                np.inf,
                -np.inf,
                -1,
                -0.5,
                np.float32("nan"),
                True,
                "5",
                [3],
                np.array([3, 3]),
            ):
                with self.assertRaisesRegex(ValueError, msg):
                    _adjust_pvalues(pval, method, n_tests=n_tests)
            # valid NumPy numbers are accepted
            for n_tests in (np.int64(5), np.float32(5), np.float64(5.5)):
                if n_tests != int(n_tests) and not _accepts_fractional_n_tests(method):
                    continue
                _adjust_pvalues(pval, method, n_tests=n_tests)

    def test_n_tests_zero_and_empty_families(self):
        # Zero is valid only when no family has a p-value to correct: previously
        # it returned raw p-values for non-empty families, skipping correction.
        for method in ("holm", "bh", "hochberg", "hommel", "fdr_tsbh"):
            obs = _adjust_pvalues(np.full(3, np.nan), method, n_tests=0)
            self.assertTrue(np.isnan(obs).all())
            obs = _adjust_pvalues(np.full((3, 2), np.nan), method, n_tests=0)
            self.assertTrue(np.isnan(obs).all())
            npt.assert_array_equal(_adjust_pvalues(np.array([]), method, n_tests=0), [])
            mixed = np.array([[np.nan, 0.01], [np.nan, 0.5]])
            with self.assertRaisesRegex(ValueError, "largest family has 2"):
                _adjust_pvalues(mixed, method, n_tests=0)
            # an all-NaN family next to others stays NaN, with a valid size
            obs = _adjust_pvalues(mixed, method, n_tests=2)
            self.assertTrue(np.isnan(obs[:, 0]).all())
            self.assertFalse(np.isnan(obs[:, 1]).any())
        # without correction, `n_tests` is ignored
        pval = np.array([0.02, 0.04, 0.2])
        npt.assert_array_equal(_adjust_pvalues(pval, None, n_tests=0), pval)
        npt.assert_array_equal(_adjust_pvalues(pval, None, n_tests=-1), pval)

    def test_n_tests_error_leaves_input_unchanged(self):
        # A rejected call must not modify `pval`, even if it is also `out`.
        pval = np.array([[0.01, 0.2], [0.02, 0.3], [0.03, np.nan]])
        original = pval.copy()
        for n_tests in (2, 0, np.nan):
            with self.assertRaises(ValueError):
                _adjust_pvalues(pval, "bh", n_tests=n_tests, out=pval)
            npt.assert_array_equal(pval, original)

    def test_gbs_formula(self):
        # Gavrilov-Benjamini-Sarkar step-down: the running maximum of
        # (n_tests + 1 - i) / i * p / (1 - p) over the sorted p-values, capped at 1,
        # evaluated here in exact rational arithmetic.
        from fractions import Fraction

        rng = np.random.default_rng(3)
        for n, n_tests in (
            (1, None),
            (2, None),
            (7, None),
            (7, 20),
            (30, 45),
            (200, None),
        ):
            pval = rng.uniform(0, 0.5, n) ** 2
            pval[rng.random(n) < 0.1] = 0.0
            pval[rng.random(n) < 0.1] = 1.0
            sp = np.sort(pval)
            total = Fraction(n if n_tests is None else n_tests)
            exp, best = [], Fraction(0)
            for i, p in enumerate(sp, 1):
                p = Fraction(p)
                term = (total + 1 - i) / i * p / (1 - p) if p != 1 else Fraction(10**9)
                best = max(best, term)
                exp.append(float(min(best, 1)))
            obs = _adjust_pvalues(pval, "fdr_gbs", n_tests=n_tests)
            npt.assert_allclose(
                obs[np.argsort(pval, kind="stable")], exp, rtol=1e-14, atol=0
            )
            self.assertTrue((np.diff(obs[np.argsort(pval)]) >= 0).all())
        # the dtype of the input is preserved
        for dtype in (np.float32, np.float16):
            obs = _adjust_pvalues(np.array([0.01, 0.2, 0.9], dtype=dtype), "fdr_gbs")
            self.assertEqual(obs.dtype, dtype)

    def test_gbs_precision_large_family(self):
        # In a large family, the first factor (n + 1 - i) / i is small and must be
        # exact for i close to n: writing it as (n + 1) / i - 1 subtracts nearly
        # equal numbers and gives a relative error of about 1e-16 * n in the last
        # adjusted p-value here, which it decides alone.
        from fractions import Fraction

        n = 100_000
        rng = np.random.default_rng(1)
        pval = np.r_[rng.uniform(0, 1e-9, n - 1), 0.99999]
        exp = Fraction(1, n) * Fraction(0.99999) / (1 - Fraction(0.99999))
        obs = _adjust_pvalues(pval, "fdr_gbs")[-1]
        npt.assert_allclose(obs, float(exp), rtol=1e-14, atol=0)

    def test_hommel_matches_quadratic(self):
        # The shortcut must be exact: compare with closed testing in quadratic
        # time on structured and random p-values, with ties, zeros, ones, and
        # unobserved tests. Warnings (e.g., from division by zero) are errors.
        rng = np.random.default_rng(2024)

        def draw(n):
            kind = rng.integers(0, 9)
            if kind == 0:
                return rng.uniform(0, 1, n)
            if kind == 1:
                return rng.uniform(0, 0.05, n) ** 2
            if kind == 2:  # many ties, zeros and ones
                return np.round(rng.uniform(0, 1, n), 1)
            if kind == 3:  # a few strong signals
                return np.r_[
                    rng.uniform(0, 0.01, n // 2), rng.uniform(0, 1, n - n // 2)
                ]
            if kind == 4:
                return rng.integers(0, 3, n) / 2.0
            if kind == 5:
                return rng.beta(0.3, 2, n)
            if kind == 6:
                return np.zeros(n)
            if kind == 7:
                return np.ones(n)
            return np.r_[np.zeros(n // 3), rng.uniform(0, 1, n - n // 3)]

        sizes = (1, 2, 3, 4, 5, 8, 13, 30, 60, 150, 400)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            for _ in range(600):
                n = int(rng.choice(sizes))
                sp = np.sort(draw(n))
                pad = int(rng.choice([0, 0, 0, 1, 2, 7, 60, 300]))
                exp = _hommel_quadratic(sp, n + pad)
                obs = _hommel(sp, n + pad)
                npt.assert_allclose(
                    obs,
                    exp,
                    rtol=1e-11,
                    atol=1e-14,
                    err_msg=f"n={n}, pad={pad}, p={sp}",
                )
                self.assertTrue(((obs >= 0) & (obs <= 1)).all())
                self.assertTrue((np.diff(obs) >= -1e-12).all())  # monotone in p
                self.assertTrue((obs >= sp - 1e-15).all())  # never below raw p

    def test_hommel_large_family(self):
        rng = np.random.default_rng(5)
        sp = np.sort(np.r_[rng.uniform(0, 0.01, 300), rng.uniform(0, 1, 2700)])
        npt.assert_allclose(
            _hommel(sp, sp.size), _hommel_quadratic(sp, sp.size), rtol=1e-11, atol=1e-14
        )

    def test_hommel_single_and_unobserved_tests(self):
        # a lone test is unadjusted
        npt.assert_array_equal(_hommel(np.array([0.03]), 1), [0.03])
        # one observed test among others with p = 1: Bonferroni-like, capped at one
        for total in (2, 10, 1000):
            npt.assert_allclose(
                _hommel(np.array([0.0004]), total),
                _hommel_quadratic(np.array([0.0004]), total),
            )
        # unobserved tests are never materialized: a trillion tests are instant,
        # and give results between those of fewer tests and Bonferroni's
        pval = np.array([1e-15, 3e-14, 5e-14, 2e-9, 0.4])
        few = _adjust_pvalues(pval, "hommel", n_tests=1000)
        huge = _adjust_pvalues(pval, "hommel", n_tests=10**12)
        self.assertTrue((huge >= few).all())
        self.assertTrue((huge <= np.minimum(1, pval * 1e12) + 1e-12).all())
        self.assertTrue(((huge >= 0) & (huge <= 1)).all())
        # matching the quadratic algorithm at a size it can handle
        npt.assert_allclose(
            _adjust_pvalues(pval, "hommel", n_tests=900),
            _hommel_quadratic(np.sort(pval), 900),
            rtol=1e-11,
        )

    def test_hommel_order_and_nan(self):
        # unsorted input, NaNs and several families: the shortcut works on the
        # sorted valid p-values of each family
        rng = np.random.default_rng(11)
        pval = rng.uniform(0, 0.3, size=(40, 3))
        pval[rng.random(pval.shape) < 0.2] = np.nan
        obs = _adjust_pvalues(pval, "hommel", axis=0)
        for col in range(3):
            valid = ~np.isnan(pval[:, col])
            order = np.argsort(pval[valid, col])
            exp = np.full(valid.sum(), np.nan)
            sp = pval[valid, col][order]
            exp[order] = _hommel_quadratic(sp, sp.size)
            npt.assert_allclose(obs[valid, col], exp, rtol=1e-11, atol=1e-14)
            self.assertTrue(np.isnan(obs[~valid, col]).all())

    def test_n_tests_large(self):
        # Native methods must not allocate arrays proportional to n_tests.
        n_tests = 10**12
        pval = np.array([0.01, 0.02, 0.03]) / n_tests
        harmonic = np.log(n_tests) + np.euler_gamma + 0.5 / n_tests
        expected = {
            "bonf": [0.01, 0.02, 0.03],
            "holm": pval * (n_tests - np.arange(3)),
            "bh": np.full(3, 0.01),
            "by": np.full(3, 0.01 * harmonic),
        }
        for method, exp in expected.items():
            npt.assert_allclose(
                _adjust_pvalues(pval, method, n_tests=n_tests), exp, rtol=1e-14, atol=0
            )

    def test_sidak_nan(self):
        from statsmodels.stats.multitest import multipletests

        pval = np.array(
            [[0.01, np.nan, 0.03], [np.nan, np.nan, 0.2], [0.04, np.nan, 0.5]]
        )
        original = pval.copy()
        for method in ("sidak", "holm-sidak"):
            exp = np.full_like(pval, np.nan)
            for col in (0, 2):
                valid = ~np.isnan(pval[:, col])
                exp[valid, col] = multipletests(pval[valid, col], method=method)[1]
            npt.assert_allclose(_adjust_pvalues(pval, method), exp)
            work = pval.copy()
            self.assertIs(_adjust_pvalues(work, method, out=work), work)
            npt.assert_allclose(work, exp)
            npt.assert_array_equal(pval, original)
        npt.assert_array_equal(
            _adjust_pvalues(np.empty((0, 2)), "sidak"), np.empty((0, 2))
        )

    def test_no_adjustment(self):
        pval = np.array([[0.01, np.nan], [0.04, 0.2]])
        obs = _adjust_pvalues(pval, None)
        npt.assert_array_equal(obs, pval)
        self.assertFalse(np.shares_memory(obs, pval))
        out = np.empty_like(pval)
        self.assertIs(_adjust_pvalues(pval, None, out=out), out)
        npt.assert_array_equal(out, pval)
        self.assertIs(_adjust_pvalues(pval, None, out=pval), pval)

    def test_other_methods(self):
        # Reference values from statsmodels' `multipletests` (alpha=0.05); for
        # Hommel also R's `p.adjust`. Stage 1 of the two-stage methods rejects 2.
        pval = np.array(
            [0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.212, 0.216]
        )
        expected = {
            "hommel": [0.01, 0.072, 0.185, 0.185, 0.185] + [0.216] * 5,
            "fdr_tsbh": [
                0.008,
                0.032,
                0.0672,
                0.0672,
                0.0672,
                0.08,
                0.08457142857142858,
                0.1728,
                0.1728,
                0.1728,
            ],
            "fdr_tsbky": [
                0.0084,
                0.0336,
                0.07056,
                0.07056,
                0.07056,
                0.084,
                0.0888,
                0.18144,
                0.18144,
                0.18144,
            ],
            "fdr_gbs": [0.01001001001001001, 0.036290322580645164]
            + [0.10822060353798127] * 8,
        }
        aliases = {
            "hommel": "ho",
            "fdr_tsbh": "fdr_2sbh",
            "fdr_tsbky": "fdr_twostage",
            "fdr_gbs": "FDR_GBS",
        }
        perm = np.random.default_rng(0).permutation(pval.size)
        for method, exp in expected.items():
            exp = np.array(exp)
            for name in (method, aliases[method]):
                npt.assert_allclose(_adjust_pvalues(pval, name), exp, rtol=1e-12)
                # order-invariant, NaN-preserving, 2-D
                col = np.r_[pval[perm], np.nan]
                obs = _adjust_pvalues(np.column_stack([col, col]), name)
                npt.assert_allclose(obs[:-1, 0], exp[perm], rtol=1e-12)
                npt.assert_array_equal(obs[:, 0], obs[:, 1])
                self.assertTrue(np.isnan(obs[-1]).all())

    def test_two_stage_rejection_at_threshold(self):
        # A p-value exactly at the stage-one BH threshold, alpha / fact / total, is
        # a rejection. Counting rejections from the adjusted p-values misses it,
        # since p * total rounds to just above alpha / fact; the estimated null
        # count would then be 11 instead of 10.
        for method, fact in (("fdr_tsbh", 1.0), ("fdr_tsbky", 1.05)):
            pval = np.array([0.05 / fact / 11] + [0.5] * 10)
            obs = _adjust_pvalues(pval, method)
            exp = np.r_[pval[0] * 11, [0.5] * 10] * (10 / 11) * fact
            npt.assert_allclose(obs, exp)
        # the reported case
        obs = _adjust_pvalues([0.004545454545454546] + [0.5] * 10, "fdr_tsbh")
        npt.assert_allclose(obs, [0.05 / 1.1] + [0.5 / 1.1] * 10)
        self.assertLess(obs[0], 0.05)

    def test_two_stage_alpha(self):
        # The two-stage methods depend on the FDR level, as in statsmodels.
        from statsmodels.stats.multitest import multipletests

        rng = np.random.default_rng(7)
        pvals = [
            np.array([0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.212]),
            np.r_[rng.uniform(0, 0.02, 12), rng.uniform(0, 1, 30)],
            np.sort(rng.uniform(0, 0.3, 25) ** 2),
        ]
        for method, aliases in (
            ("fdr_tsbh", ("fdr_2sbh",)),
            ("fdr_tsbky", ("fdr_2sbky", "fdr_twostage")),
        ):
            for alpha in (0.01, 0.05, 0.1, 0.25, 0.5):
                for pval in pvals:
                    exp = multipletests(pval, alpha=alpha, method=method, maxiter=1)[1]
                    for name in (method,) + aliases:
                        obs = _adjust_pvalues(pval, name, alpha=alpha)
                        npt.assert_allclose(obs, exp, rtol=1e-12, atol=1e-15)
                    # NaNs and the family axis keep working with alpha
                    both = np.stack([pval, pval], axis=1)
                    obs = _adjust_pvalues(both, method, alpha=alpha, axis=0)
                    npt.assert_allclose(obs[:, 1], exp, rtol=1e-12, atol=1e-15)
        # alpha changes the result through the stage-one rejection count r1: stage two
        # multiplies the BH values by (n - r1) / n, unless every test is rejected.
        pval = np.array(
            [0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.212, 0.216]
        )
        bh = _adjust_pvalues(pval, "bh")
        for alpha, r1 in ((0.01, 1), (0.05, 2)):
            obs = _adjust_pvalues(pval, "fdr_tsbh", alpha=alpha)
            npt.assert_allclose(obs, bh * (10 - r1) / 10)
        # all ten rejected at stage one: BH values
        npt.assert_allclose(_adjust_pvalues(pval, "fdr_tsbh", alpha=0.3), bh)
        # default is 0.05
        npt.assert_array_equal(
            _adjust_pvalues(pval, "fdr_tsbh"),
            _adjust_pvalues(pval, "fdr_tsbh", alpha=0.05),
        )

    def test_alpha_ignored_by_other_methods(self):
        pval = np.array([0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205])
        for method in (
            "bonf",
            "holm",
            "bh",
            "by",
            "sidak",
            "holm-sidak",
            "hochberg",
            "hommel",
            "fdr_gbs",
        ):
            npt.assert_array_equal(
                _adjust_pvalues(pval, method, alpha=0.3), _adjust_pvalues(pval, method)
            )

    def test_alpha_validation(self):
        pval = np.array([0.01, 0.02, 0.5])
        for method in ("fdr_tsbh", "fdr_tsbky", "fdr_2sbh", "FDR_TWOSTAGE"):
            for alpha in (0, 1, -0.1, 1.5, np.nan, np.inf, "0.05", None, True, [0.05]):
                with self.assertRaisesRegex(ValueError, "`alpha` must be a number"):
                    _adjust_pvalues(pval, method, alpha=alpha)
            # integer-like and NumPy numbers within (0, 1) are accepted
            for alpha in (np.float32(0.1), np.float64(0.2), 0.999):
                _adjust_pvalues(pval, method, alpha=alpha)
        # nothing to correct: no validation needed
        _adjust_pvalues(pval, None, alpha=5)

    def test_unknown_method(self):
        msg = "'hello' is not an available multiple testing correction method."
        with self.assertRaisesRegex(ValueError, msg):
            _adjust_pvalues(np.array([0.1, 0.2]), "hello")


if __name__ == "__main__":
    main()
