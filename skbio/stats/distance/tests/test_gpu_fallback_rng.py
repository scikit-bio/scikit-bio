# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from contextlib import nullcontext
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import Mock, patch

import numpy as np
import numpy.testing as npt
from scipy.spatial.distance import pdist, squareform

from skbio import DistanceMatrix
from skbio.stats.distance import mantel, permanova
from skbio.stats.distance import _mantel, _mantel_gpu, _permanova, _permanova_gpu
from skbio.util import numba_code


def _seed_and_next_draw(kind):
    if kind == "generator":
        rng = np.random.Generator(np.random.MT19937(42))
        return rng, rng.random
    if kind == "randomstate":
        rng = np.random.RandomState(42)
        return rng, rng.random_sample
    if kind == "global":
        np.random.seed(42)
        return None, np.random.random
    return 42, lambda: None


class TestGpuFallbackRng(TestCase):
    def test_success_commits_rng_state_and_releases_lock(self):
        self._check_rng_transaction(succeeds=True)

    def test_failure_preserves_rng_state_and_releases_lock(self):
        self._check_rng_transaction(succeeds=False)

    def _check_rng_transaction(self, succeeds):
        from skbio.stats.distance._gpu import _GpuAttemptSeed

        rng = np.random.default_rng(42)
        reference = np.random.default_rng(42)
        attempt = _GpuAttemptSeed(rng)
        lock = rng.bit_generator.lock
        outcome = (
            nullcontext()
            if succeeds
            else self.assertRaisesRegex(RuntimeError, "GPU failed")
        )
        with outcome, attempt.attempt():
            trial = attempt.get_rng()
            npt.assert_array_equal(trial.permutation(20), reference.permutation(20))
            # NumPy may use a reentrant lock. Release and immediately restore
            # this acquisition to observe ownership without a competing thread.
            lock.release()
            self.assertTrue(lock.acquire(blocking=False))
            if not succeeds:
                raise RuntimeError("GPU failed")

        with self.assertRaises(RuntimeError):
            lock.release()
        if not succeeds:
            reference = np.random.default_rng(42)
            self.assertIs(attempt.for_fallback(), rng)
        self.assertEqual(rng.random(), reference.random())

    def test_gpu_failure_replays_permutations(self):
        for method in ("mantel", "permanova"):
            for kind in ("integer", "generator", "randomstate", "global"):
                with self.subTest(method=method, seed=kind):
                    self._check_fallback(method, kind)

    def _check_fallback(self, method, kind):
        data = np.random.default_rng(23)
        x = DistanceMatrix(squareform(pdist(data.normal(size=(20, 3)))))
        if method == "mantel":
            y = DistanceMatrix(squareform(pdist(data.normal(size=(20, 3)))))
            module, kernel_module, stat, args = _mantel, _mantel_gpu, mantel, (x, y)
        else:
            grouping = np.repeat(np.arange(4), 5)
            module, kernel_module, stat, args = (
                _permanova,
                _permanova_gpu,
                permanova,
                (x, grouping),
            )

        # Exercise the device dispatch and actual host-side permutation preparation
        # with NumPy inputs, then fail before a GPU or optional Numba import is needed.
        array_api = Mock(wraps=module._aac)
        array_api.is_numpy_array.return_value = False
        gpu = Mock(return_value=None)
        compile_kernel = Mock(side_effect=RuntimeError("injected build failure"))
        mark_unavailable = Mock()
        options = {"permutations": 99, "engine": "numba"}
        global_state = np.random.get_state()
        with (
            patch.multiple(
                module,
                _aac=array_api,
                _resolve_engine=Mock(return_value="numba"),
                _numba_gpu_module_for=gpu,
                _mark_gpu_unavailable=mark_unavailable,
            ),
            patch.object(kernel_module, "_get_kernel", compile_kernel),
        ):
            try:
                seed, draw = _seed_and_next_draw(kind)
                expected = stat(*args, seed=seed, **options)
                expected_draw = draw()

                gpu.return_value = object()
                seed, draw = _seed_and_next_draw(kind)
                actual = stat(*args, seed=seed, **options)
                actual_draw = draw()
            finally:
                np.random.set_state(global_state)

        compile_kernel.assert_called_once()
        mark_unavailable.assert_called_once()
        if method == "mantel":
            npt.assert_array_equal(actual, expected)
        else:
            self.assertTrue(actual.equals(expected))
        self.assertEqual(actual_draw, expected_draw)

    @numba_code
    def test_permdisp_gpu_failure_replays_permutations(self):
        from skbio.stats.distance import _permdisp, _permdisp_gpu, permdisp

        data = np.random.default_rng(23)
        dm = DistanceMatrix(squareform(pdist(data.normal(size=(20, 3)))))
        grouping = np.repeat(np.arange(4), 5)
        options = {"permutations": 19, "engine": "numba", "test": "centroid"}

        array_api = Mock(wraps=_permdisp._aac)
        array_api.is_numpy_array.return_value = False
        gpu = Mock(return_value=None)
        failure = RuntimeError("injected failure after permutation batch")
        order = Mock(side_effect=failure)
        mark_unavailable = Mock()
        kernel = SimpleNamespace(centroid=None, median=None)
        with (
            patch.multiple(
                _permdisp,
                _aac=array_api,
                _numba_gpu_module_for=gpu,
                _mark_gpu_unavailable=mark_unavailable,
            ),
            patch.multiple(
                _permdisp_gpu, _get_kernel=Mock(return_value=kernel), _group_order=order
            ),
        ):
            expected_seed = np.random.default_rng(42)
            expected = permdisp(dm, grouping, seed=expected_seed, **options)

            gpu.return_value = SimpleNamespace(
                __name__="fake", to_device=lambda data: data
            )
            actual_seed = np.random.default_rng(42)
            actual = permdisp(dm, grouping, seed=actual_seed, **options)

        order.assert_called_once()
        mark_unavailable.assert_called_once()
        self.assertTrue(actual.equals(expected))
        self.assertEqual(actual_seed.random(), expected_seed.random())
