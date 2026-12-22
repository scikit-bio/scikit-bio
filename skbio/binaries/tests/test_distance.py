# ----------------------------------------------------------------------------
# Copyright (c) 2026--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import ctypes
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch

import numpy as np

from skbio.binaries import _distance


class PermanovaLayoutTests(TestCase):
    def setUp(self):
        self.expected = np.array(
            [
                [0.0, 1.0, 2.0],
                [1.0, 0.0, 3.0],
                [2.0, 3.0, 0.0],
            ],
            dtype=np.float64,
        )
        self.grouping = np.array([0, 0, 1], dtype=np.uint32)

    def _call_permanova(self, data):
        captured = {}

        def fake_binary_function(*args):
            address = ctypes.cast(args[1], ctypes.c_void_p).value
            buffer_type = ctypes.c_double * data.size
            buffer = buffer_type.from_address(address)

            captured["address"] = address
            captured["data"] = (
                np.ctypeslib.as_array(buffer)
                .reshape(data.shape)
                .copy()
            )

            ctypes.cast(
                args[5], ctypes.POINTER(ctypes.c_double)
            ).contents.value = 2.5
            ctypes.cast(
                args[6], ctypes.POINTER(ctypes.c_double)
            ).contents.value = 0.05

        dll = SimpleNamespace(skbb_permanova_fp64=fake_binary_function)

        with (
            patch.object(
                _distance, "_skbb_get_api_version", return_value=1
            ),
            patch.object(
                _distance, "py_to_bin_random_seed", return_value=42
            ),
            patch.object(_distance, "_get_skbb_dll", return_value=dll),
        ):
            result = _distance.permanova(
                data,
                self.grouping,
                permutations=99,
                seed=42,
            )

        return captured, result

    def test_c_contiguous_array_is_not_copied(self):
        data = self.expected.copy()
        captured, result = self._call_permanova(data)

        self.assertEqual(captured["address"], data.ctypes.data)
        np.testing.assert_array_equal(captured["data"], self.expected)
        self.assertEqual(result, (2.5, 0.05))

    def test_fortran_contiguous_array_is_copied(self):
        data = np.asfortranarray(self.expected)
        self.assertFalse(data.flags.c_contiguous)

        captured, result = self._call_permanova(data)

        self.assertNotEqual(captured["address"], data.ctypes.data)
        np.testing.assert_array_equal(captured["data"], self.expected)
        self.assertEqual(result, (2.5, 0.05))

    def test_strided_array_is_copied(self):
        backing = np.empty((3, 6), dtype=np.float64)
        data = backing[:, ::2]
        data[:] = self.expected
        self.assertFalse(data.flags.c_contiguous)

        captured, result = self._call_permanova(data)

        self.assertNotEqual(captured["address"], data.ctypes.data)
        np.testing.assert_array_equal(captured["data"], self.expected)
        self.assertEqual(result, (2.5, 0.05))

    def test_readonly_c_contiguous_array_is_not_copied(self):
        data = self.expected.copy()
        data.setflags(write=False)

        captured, result = self._call_permanova(data)

        self.assertEqual(captured["address"], data.ctypes.data)
        np.testing.assert_array_equal(captured["data"], self.expected)
        self.assertEqual(result, (2.5, 0.05))
