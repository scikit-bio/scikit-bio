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

from skbio import DistanceMatrix
from skbio.stats.distance import anosim
from skbio.stats.distance import _anosim as anosim_mod
from skbio.util._testing import ArrayAPITestMixin, array_backends


class TestANOSIM(TestCase):
    """All results were verified with R (vegan::anosim)."""

    def setUp(self):
        # Distance matrices with and without ties in the ranks, with 2 groups
        # of equal size.
        dm_ids = ["s1", "s2", "s3", "s4"]
        self.grouping_equal = ["Control", "Control", "Fast", "Fast"]
        self.df = pd.read_csv(
            io.StringIO(
                "ID,Group\ns2,Control\ns3,Fast\ns4,Fast\ns5,Control\ns1,Control"
            ),
            index_col=0,
        )

        self.dm_ties = DistanceMatrix(
            [[0, 1, 1, 4], [1, 0, 3, 2], [1, 3, 0, 3], [4, 2, 3, 0]], dm_ids
        )

        self.dm_no_ties = DistanceMatrix(
            [[0, 1, 5, 4], [1, 0, 3, 2], [5, 3, 0, 3], [4, 2, 3, 0]], dm_ids
        )

        self.dm_condensed = DistanceMatrix(
            [[0, 1, 5, 4], [1, 0, 3, 2], [5, 3, 0, 3], [4, 2, 3, 0]],
            dm_ids,
            condensed=True,
        )

        # Test with 3 groups of unequal size. This data also generates a
        # negative R statistic.
        self.grouping_unequal = [
            "Control",
            "Treatment1",
            "Treatment2",
            "Treatment1",
            "Control",
            "Control",
        ]

        # Equivalent grouping but with different labels -- groups should be
        # assigned different integer labels but results should be the same.
        self.grouping_unequal_relabeled = ["z", 42, "abc", 42, "z", "z"]

        self.dm_unequal = DistanceMatrix(
            [
                [0.0, 1.0, 0.1, 0.5678, 1.0, 1.0],
                [1.0, 0.0, 0.002, 0.42, 0.998, 0.0],
                [0.1, 0.002, 0.0, 1.0, 0.123, 1.0],
                [0.5678, 0.42, 1.0, 0.0, 0.123, 0.43],
                [1.0, 0.998, 0.123, 0.123, 0.0, 0.5],
                [1.0, 0.0, 1.0, 0.43, 0.5, 0.0],
            ],
            ["s1", "s2", "s3", "s4", "s5", "s6"],
        )

        # Expected series index is the same across all tests.
        self.exp_index = [
            "method name",
            "test statistic name",
            "sample size",
            "number of groups",
            "test statistic",
            "p-value",
            "number of permutations",
        ]

        # Stricter series equality testing than the default.
        self.assert_series_equal = partial(
            assert_series_equal, check_index_type=True, check_series_type=True
        )

    def test_ties(self):
        # Ensure we get the same results if we rerun the method using the same
        # inputs. Also ensure we get the same results if we run the method
        # using a grouping vector or a data frame with equivalent groupings.
        exp = pd.Series(
            index=self.exp_index,
            data=["ANOSIM", "R", 4, 2, 0.25, 0.68, 999],
            name="ANOSIM results",
        )

        for _ in range(2):
            obs = anosim(self.dm_ties, self.grouping_equal, seed=42)
            self.assert_series_equal(obs, exp)

        for _ in range(2):
            obs = anosim(self.dm_ties, self.df, column="Group", seed=42)
            self.assert_series_equal(obs, exp)

    def test_no_ties(self):
        exp = pd.Series(
            index=self.exp_index,
            data=["ANOSIM", "R", 4, 2, 0.625, 0.345, 999],
            name="ANOSIM results",
        )
        obs = anosim(self.dm_no_ties, self.grouping_equal, seed=42)
        self.assert_series_equal(obs, exp)

    def test_no_ties_condensed(self):
        exp = pd.Series(
            index=self.exp_index,
            data=["ANOSIM", "R", 4, 2, 0.625, 0.345, 999],
            name="ANOSIM results",
        )
        obs = anosim(self.dm_condensed, self.grouping_equal, seed=42)
        self.assert_series_equal(obs, exp)

    def test_no_permutations(self):
        exp = pd.Series(
            index=self.exp_index,
            data=["ANOSIM", "R", 4, 2, 0.625, np.nan, 0],
            name="ANOSIM results",
        )
        obs = anosim(self.dm_no_ties, self.grouping_equal, permutations=0)
        self.assert_series_equal(obs, exp)

    def test_no_permutations_condensed(self):
        exp = pd.Series(
            index=self.exp_index,
            data=["ANOSIM", "R", 4, 2, 0.625, np.nan, 0],
            name="ANOSIM results",
        )
        obs = anosim(self.dm_condensed, self.grouping_equal, permutations=0)
        self.assert_series_equal(obs, exp)

    def test_unequal_group_sizes(self):
        exp = pd.Series(
            index=self.exp_index,
            data=["ANOSIM", "R", 6, 3, -0.363636, 0.87, 999],
            name="ANOSIM results",
        )

        obs = anosim(self.dm_unequal, self.grouping_unequal, seed=42)
        self.assert_series_equal(obs, exp)

        obs = anosim(self.dm_unequal, self.grouping_unequal_relabeled, seed=42)
        self.assert_series_equal(obs, exp)

    def test_invalid_input(self):
        with self.assertRaisesRegex(TypeError, "Input must be a DistanceMatrix."):
            anosim(self.dm_ties.data, self.grouping_equal)


class ANOSIMArrayAPITests(TestCase, ArrayAPITestMixin):
    """anosim on a DistanceMatrix backed by a non-NumPy array-API buffer."""

    def setUp(self):
        dm_ids = ["s1", "s2", "s3", "s4"]
        self.grouping_equal = ["Control", "Control", "Fast", "Fast"]
        self.df = pd.read_csv(
            io.StringIO(
                "ID,Group\ns2,Control\ns3,Fast\ns4,Fast\ns5,Control\ns1,Control"
            ),
            index_col=0,
        )

        self.ties_arr = np.array(
            [
                [0.0, 1.0, 1.0, 4.0],
                [1.0, 0.0, 3.0, 2.0],
                [1.0, 3.0, 0.0, 3.0],
                [4.0, 2.0, 3.0, 0.0],
            ]
        )
        self.no_ties_arr = np.array(
            [
                [0.0, 1.0, 5.0, 4.0],
                [1.0, 0.0, 3.0, 2.0],
                [5.0, 3.0, 0.0, 3.0],
                [4.0, 2.0, 3.0, 0.0],
            ]
        )
        self.unequal_arr = np.array(
            [
                [0.0, 1.0, 0.1, 0.5678, 1.0, 1.0],
                [1.0, 0.0, 0.002, 0.42, 0.998, 0.0],
                [0.1, 0.002, 0.0, 1.0, 0.123, 1.0],
                [0.5678, 0.42, 1.0, 0.0, 0.123, 0.43],
                [1.0, 0.998, 0.123, 0.123, 0.0, 0.5],
                [1.0, 0.0, 1.0, 0.43, 0.5, 0.0],
            ]
        )
        self.grouping_unequal = [
            "Control",
            "Treatment1",
            "Treatment2",
            "Treatment1",
            "Control",
            "Control",
        ]

        self.dm_ties = DistanceMatrix(self.ties_arr, dm_ids)
        self.dm_no_ties = DistanceMatrix(self.no_ties_arr, dm_ids)
        self.dm_unequal = DistanceMatrix(
            self.unequal_arr, ["s1", "s2", "s3", "s4", "s5", "s6"]
        )

        self.ref_ties = anosim(
            self.dm_ties, self.grouping_equal, permutations=99, seed=42
        )
        self.ref_no_ties = anosim(
            self.dm_no_ties, self.grouping_equal, permutations=99, seed=42
        )
        self.ref_unequal = anosim(
            self.dm_unequal, self.grouping_unequal, permutations=99, seed=42
        )
        self.ref_zero_perm = anosim(
            self.dm_no_ties, self.grouping_equal, permutations=0
        )

        self.assert_series_equal = partial(
            assert_series_equal, check_index_type=True, check_series_type=True
        )

    @array_backends("numpy", "jax", "torch", "cupy")
    def test_anosim_backends(self, xp, device):
        dm_ties = DistanceMatrix(
            self.make_array(xp, device, self.ties_arr), self.dm_ties.ids
        )
        res = anosim(dm_ties, self.grouping_equal, permutations=99, seed=42)
        self.assert_series_equal(res, self.ref_ties)

        res_df = anosim(dm_ties, self.df, column="Group", permutations=99, seed=42)
        self.assert_series_equal(res_df, self.ref_ties)

        dm_cond = DistanceMatrix(
            self.make_array(xp, device, self.no_ties_arr),
            self.dm_no_ties.ids,
            condensed=True,
        )
        res_cond = anosim(dm_cond, self.grouping_equal, permutations=99, seed=42)
        self.assert_series_equal(res_cond, self.ref_no_ties)

        dm_uneq = DistanceMatrix(
            self.make_array(xp, device, self.unequal_arr), self.dm_unequal.ids
        )
        res_uneq = anosim(dm_uneq, self.grouping_unequal, permutations=99, seed=42)
        self.assert_series_equal(res_uneq, self.ref_unequal)

        dm_f32 = DistanceMatrix(
            self.make_array(xp, device, self.no_ties_arr, dtype=xp.float32),
            self.dm_no_ties.ids,
        )
        res_f32 = anosim(dm_f32, self.grouping_equal, permutations=0)
        self.assert_series_equal(res_f32, self.ref_zero_perm)

    def test_anosim_array_api_numpy_backend(self):
        # Exercise the array-API helper directly on NumPy inputs so the xp
        # code path is covered under NumPy-only test runs.
        res_dm = anosim_mod._anosim_array_api(
            self.dm_ties, self.grouping_equal, None, 99, 42
        )
        self.assert_series_equal(res_dm, self.ref_ties)

        res_2d = anosim_mod._anosim_array_api(
            self.ties_arr,
            self.grouping_equal,
            None,
            99,
            42,
            ids=self.dm_ties.ids,
        )
        self.assert_series_equal(res_2d, self.ref_ties)

        res_df = anosim_mod._anosim_array_api(
            self.ties_arr, self.df, "Group", 99, 42, ids=self.dm_ties.ids
        )
        self.assert_series_equal(res_df, self.ref_ties)

        res_cond = anosim_mod._anosim_array_api(
            self.dm_no_ties.condensed_form(),
            self.grouping_equal,
            None,
            99,
            42,
            ids=self.dm_no_ties.ids,
        )
        self.assert_series_equal(res_cond, self.ref_no_ties)

        res_uneq = anosim_mod._anosim_array_api(
            self.unequal_arr,
            self.grouping_unequal,
            None,
            99,
            42,
            ids=self.dm_unequal.ids,
        )
        self.assert_series_equal(res_uneq, self.ref_unequal)

        res_zero = anosim_mod._anosim_array_api(
            self.no_ties_arr,
            self.grouping_equal,
            None,
            0,
            None,
            ids=self.dm_no_ties.ids,
        )
        self.assert_series_equal(res_zero, self.ref_zero_perm)


if __name__ == "__main__":
    main()
