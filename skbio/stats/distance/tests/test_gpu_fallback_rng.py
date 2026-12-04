# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from contextlib import nullcontext
from unittest import TestCase

import numpy as np
import numpy.testing as npt

from skbio.stats.distance._gpu import _get_gpu_rng, _GpuAttemptSeed
from skbio.stats.distance._mantel_gpu import _perm_order
from skbio.stats.distance._permanova_gpu import _permutation_batch
from skbio.stats.distance._permdisp_gpu import _permutation_chunks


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

    def test_failure_replays_host_permutations(self):
        self.addCleanup(np.random.set_state, np.random.get_state())
        grouping = np.repeat(np.arange(4, dtype=np.int64), 5)
        permutations = 19

        def mantel_order(seed):
            return _perm_order(grouping.size, permutations, _get_gpu_rng(seed))

        def permanova_batch(seed):
            return _permutation_batch(grouping, permutations, seed)

        def permdisp_chunks(seed):
            blocks = _permutation_chunks(grouping, permutations, seed, chunk=7)
            return np.concatenate([block for _, block in blocks])

        for draw_order in (mantel_order, permanova_batch, permdisp_chunks):
            for kind in ("integer", "generator", "randomstate", "global"):
                with self.subTest(helper=draw_order.__name__, seed=kind):
                    self._check_host_replay(draw_order, kind)

    def _check_host_replay(self, draw_order, kind):
        seed, next_draw = _seed_and_next_draw(kind)
        expected_order = draw_order(seed)
        expected_next_draw = next_draw()

        seed, next_draw = _seed_and_next_draw(kind)
        attempt = _GpuAttemptSeed(seed)
        # The GPU paths prepare these permutations on the host. A failure
        # after that preparation should let the fallback draw them again.
        with self.assertRaisesRegex(RuntimeError, "GPU failed"), attempt.attempt():
            trial_order = draw_order(attempt)
            raise RuntimeError("GPU failed")

        npt.assert_array_equal(trial_order, expected_order)
        npt.assert_array_equal(draw_order(attempt.for_fallback()), expected_order)
        self.assertEqual(next_draw(), expected_next_draw)
