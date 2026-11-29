# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

"""Shared helpers for the single-source Numba CUDA/HIP GPU backends.

The permutation-test statistics (PERMANOVA, Mantel, PERMDISP) each ship a fused
kernel that compiles through ``numba_cuda_mlir.cuda`` or ``numba.cuda`` on NVIDIA
and ``numba.hip`` on AMD. This module holds the piece they share: choosing the
Numba GPU module for a given device-resident array, and a correctness-first
fallback whenever the fused kernel is unavailable or fails to build on the running
stack.
"""

from contextlib import ExitStack, contextmanager
from copy import deepcopy
from warnings import warn

import array_api_compat as _aac

from skbio.util import get_rng
from skbio.util._array import _get_backend_name

# One thread block per permutation; _TPB threads walk the columns (the tile width
# used by scikit-bio-binaries).
_TPB = 128

# Backend names whose fused Numba GPU kernel failed to build or run in this
# process. Populated by ``_mark_gpu_unavailable`` so that later calls skip the
# kernel and take their fallback instead of retrying a failing compilation.
_unavailable = set()


class _GpuAttemptSeed:
    """Advance the resolved RNG only when the GPU attempt succeeds."""

    def __init__(self, seed):
        self._seed = seed
        self._rng = None
        self._trial = None
        self._locks = ExitStack()

    @contextmanager
    def attempt(self):
        with self._locks:
            yield
            if self._trial is not None:
                self._rng.bit_generator.state = self._trial.bit_generator.state

    def get_rng(self):
        if self._trial is None:
            self._rng = get_rng(self._seed)
            # Serialize snapshot and commit with other consumers. The trial has
            # its own lock, so its permutation draws can run while this is held.
            self._locks.enter_context(self._rng.bit_generator.lock)
            self._trial = deepcopy(self._rng)
        return self._trial

    def for_fallback(self):
        # Reuse the resolved RNG to avoid a second draw from legacy state.
        return self._seed if self._rng is None else self._rng


def _get_gpu_rng(seed):
    if isinstance(seed, _GpuAttemptSeed):
        return seed.get_rng()
    return get_rng(seed)


def _numba_gpu_module_for(arr):
    """Return the Numba GPU module for ``arr``'s device, or None.

    CUDA-built CuPy and PyTorch map to ``numba_cuda_mlir.cuda`` if it is installed,
    and to ``numba.cuda`` otherwise; ROCm-built CuPy and PyTorch map to
    ``numba.hip`` (both report the same array-API namespace, so the build's own
    flag disambiguates them). Returns None for any other namespace (e.g. JAX,
    Dask), an unavailable backend, when Numba GPU support is not installed, or when
    this backend's fused kernel has already failed once in this process (see
    :func:`_mark_gpu_unavailable`); the caller then takes its fallback.

    Parameters
    ----------
    arr : array
        A non-NumPy, array-API-compatible buffer (the DistanceMatrix data).

    Returns
    -------
    module or None
        The Numba GPU module usable on this array's device, else None.
    """
    name = _get_backend_name(_aac.array_namespace(arr))
    if name in _unavailable:
        return None
    if name == "cupy":
        import cupy

        # cuPy reports the same namespace for CUDA and ROCm builds; the build's
        # own is_hip flag disambiguates them (ROCm -> numba.hip).
        want = "hip" if getattr(cupy.cuda.runtime, "is_hip", False) else "cuda"
    elif name == "torch":
        import torch

        # torch reports the same namespace for CUDA and ROCm builds; the build's
        # own hip version tag disambiguates them (ROCm -> numba.hip).
        want = "hip" if torch.version.hip is not None else "cuda"
    else:
        return None

    if want == "cuda":
        # numba-cuda is in maintenance mode and does not support NumPy 2.5, so its
        # successor, numba-cuda-mlir, is preferred when it is installed.
        mod = _available_module("numba_cuda_mlir", "cuda")
        if mod is not None:
            return mod
    return _available_module("numba", want)


def _available_module(package, name):
    """Return ``package.name`` if it imports and reports a usable GPU, else None."""
    try:
        mod = getattr(__import__(package, fromlist=[name]), name)
    except Exception:
        return None
    try:
        return mod if mod.is_available() else None
    except Exception:
        return None


def _mark_gpu_unavailable(arr):
    """Record that ``arr``'s backend cannot run the fused kernel this process.

    Called by the statistic dispatchers when the fused kernel raises (for example
    a numba-hip build that fails to compile on the running ROCm stack). Warns once
    per backend, then routes that backend to its fallback from then on. That is
    the array-API path for permanova and mantel; permdisp has no array-API path,
    so it falls back to the host Numba engine.
    """
    name = _get_backend_name(_aac.array_namespace(arr))
    if name not in _unavailable:
        _unavailable.add(name)
        warn(
            f"The Numba GPU kernel could not be used for the '{name}' backend on "
            "this system; using the fallback path instead.",
            UserWarning,
        )


def _get_kernel(cache, builder, gpu, backend_name):
    """Return the compiled kernel for a Numba GPU module, building it once.

    ``cache`` is a per-statistic dict (key -> compiled kernel); ``builder``
    compiles the kernel for a given Numba GPU module.
    """
    if backend_name not in cache:
        cache[backend_name] = builder(gpu)
    return cache[backend_name]
