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

from skbio.binaries import _ordination


class PcoaFsvdLayoutTests(TestCase):
    def setUp(self):
        self.expected = np.array(
            [
                [0.0, 1.0, 2.0],
                [1.0, 0.0, 3.0],
                [2.0, 3.0, 0.0],
            ],
            dtype=np.float64,
        )

    def _call_pcoa(self, data, inplace=False):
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
            if inplace:
                buffer[0] = 99.0

        dll = SimpleNamespace(
            skbb_pcoa_fsvd_fp64=fake_binary_function,
            skbb_pcoa_fsvd_inplace_fp64=fake_binary_function,
        )

        with (
            patch.object(_ordination, "_skbb_get_api_version", return_value=1),
            patch.object(_ordination, "_get_skbb_dll", return_value=dll),
        ):
            _ordination.pcoa_fsvd(data, dimensions=1, inplace=inplace)

        return captured

    def test_c_contiguous_array_is_not_copied(self):
        data = self.expected.copy()

        obs = self._call_pcoa(data)

        self.assertEqual(obs["address"], data.ctypes.data)
        np.testing.assert_array_equal(obs["data"], self.expected)

    def test_readonly_c_contiguous_array_is_copied(self):
        data = self.expected.copy()
        data.setflags(write=False)

        obs = self._call_pcoa(data, inplace=False)

        self.assertTrue(data.flags.c_contiguous)
        self.assertFalse(data.flags.writeable)
        self.assertNotEqual(obs["address"], data.ctypes.data)
        np.testing.assert_array_equal(obs["data"], self.expected)
        np.testing.assert_array_equal(data, self.expected)

    def test_fortran_contiguous_array_is_copied(self):
        data = np.asfortranarray(self.expected)

        self.assertTrue(data.flags.f_contiguous)
        self.assertFalse(data.flags.c_contiguous)

        obs = self._call_pcoa(data)

        self.assertNotEqual(obs["address"], data.ctypes.data)
        np.testing.assert_array_equal(obs["data"], self.expected)

    def test_strided_array_is_copied(self):
        backing = np.empty((3, 6), dtype=np.float64)
        data = backing[:, ::2]
        data[:] = self.expected

        self.assertFalse(data.flags.c_contiguous)

        obs = self._call_pcoa(data)

        self.assertNotEqual(obs["address"], data.ctypes.data)
        np.testing.assert_array_equal(obs["data"], self.expected)

    def test_readonly_array_raises_for_inplace_operation(self):
        data = self.expected.copy()
        data.setflags(write=False)
        original = data.copy()

        with self.assertRaisesRegex(ValueError, "read-only"):
            self._call_pcoa(data, inplace=True)

        self.assertFalse(data.flags.writeable)
        np.testing.assert_array_equal(data, original)

    def test_c_contiguous_array_is_updated_for_inplace_operation(self):
        data = self.expected.copy()

        obs = self._call_pcoa(data, inplace=True)

        self.assertEqual(obs["address"], data.ctypes.data)
        self.assertEqual(data[0, 0], 99.0)


    def test_fortran_array_is_updated_for_inplace_operation(self):
        data = np.asfortranarray(self.expected)

        obs = self._call_pcoa(data, inplace=True)

        self.assertNotEqual(obs["address"], data.ctypes.data)
        self.assertEqual(data[0, 0], 99.0)

    def test_strided_array_is_updated_for_inplace_operation(self):
        backing = np.empty((3, 6), dtype=np.float64)
        data = backing[:, ::2]
        data[:] = self.expected

        obs = self._call_pcoa(data, inplace=True)

        self.assertNotEqual(obs["address"], data.ctypes.data)
        self.assertEqual(data[0, 0], 99.0)


if __name__ == "__main__":
    import unittest

    unittest.main()
