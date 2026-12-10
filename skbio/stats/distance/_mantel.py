# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from __future__ import annotations

from itertools import combinations
from math import sqrt
from warnings import warn
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
import scipy.special
from scipy.spatial.distance import squareform
from scipy.stats import kendalltau, ConstantInputWarning, NearConstantInputWarning

from ._cutils import mantel_perm_pearsonr_cy, mantel_perm_pearsonr_condensed_cy
from ._gpu import _GpuAttemptSeed, _numba_gpu_module_for, _mark_gpu_unavailable
from ._mantel_gpu import _run_mantel_gpu
from skbio.stats.distance import DistanceMatrix
from skbio.util import get_rng
from skbio.util._array import ingest_array, _get_array
from skbio.util._decorator import array_api_doc
from skbio._config import _resolve_engine

import array_api_compat as _aac

try:
    from numba import njit, prange

    NUMBA_AVAILABLE = True
except ImportError:
    NUMBA_AVAILABLE = False

if TYPE_CHECKING:  # pragma: no cover
    from collections.abc import Sequence
    from ._base import DistanceMatrix
    from numpy.typing import ArrayLike
    from skbio.util._typing import SeedLike


if NUMBA_AVAILABLE:

    @njit(parallel=True)
    def _mantel_perm_pearsonr_nb(
        x_data, perm_order, xmean, normxm, ym_normalized, permuted_stats
    ):
        """Fused permute, normalize, and Pearson correlation for Mantel test.

        Replaces the following Python code::

            def _mantel_perm_pearsonr_one(x_flat, xmean, normxm, ym_normalized):
                xm_normalized = (x_flat - xmean) / normxm
                one_stat = np.dot(xm_normalized, ym_normalized)
                one_stat = max(min(one_stat, 1.0), -1.0)
                return one_stat

            permuted_stats = np.array([
                _mantel_perm_pearsonr_one(
                    distmat_reorder_condensed(x._data, perm_order[p]), ...
                ) for p in range(permutations)
            ])

        Takes a pre-computed permutation order matrix and normalizes values on
        the fly using mul and add (derived from xmean and normxm) instead of
        materializing the full permuted matrix. Each permutation is independent
        and computed in parallel via prange.

        Parameters
        ----------
        x_data : 2D array_like
            Full distance matrix (n x n).
        perm_order : 2D array_like
            Permutation index array (n_perm x n). Each row is a permutation
            of range(n) specifying the reordering of rows and columns.
        xmean : float
            Mean of the condensed form of x.
        normxm : float
            Norm of (x_flat - xmean).
        ym_normalized : 1D array_like
            (y_flat - ymean) / normym, pre-normalized.
        permuted_stats : 1D array_like
            Output array (n_perm,) to write correlation coefficients into.

        """
        n = x_data.shape[0]
        n_perm = perm_order.shape[0]
        mul = 1.0 / normxm
        add = -xmean / normxm

        for p in prange(n_perm):
            my_ps = 0.0
            for row in range(n - 1):
                vrow = perm_order[p, row]
                row_start = row * (n - 1) - ((row - 1) * row) // 2
                for icol in range(n - row - 1):
                    col = icol + row + 1
                    yval = ym_normalized[row_start + icol]
                    xval = x_data[vrow, perm_order[p, col]] * mul + add
                    my_ps = yval * xval + my_ps

            if my_ps > 1.0:
                my_ps = 1.0
            elif my_ps < -1.0:
                my_ps = -1.0
            permuted_stats[p] = my_ps

    @njit(parallel=True)
    def _mantel_perm_pearsonr_condensed_nb(
        x_data, perm_order, xmean, normxm, ym_normalized, permuted_stats
    ):
        """Fused permute, normalize, and Pearson for condensed Mantel test.

        Same as _mantel_perm_pearsonr_nb but accepts x_data in condensed
        form (1D array of length n*(n-1)/2) instead of the full 2D matrix.

        Rows of x are unpacked into a dense panel a few at a time. For each
        permutation, only the positions whose permuted row falls in the
        panel are summed. The inverse of the permutations is held as int32,
        which adds half the size of perm_order.

        Parameters
        ----------
        x_data : 1D array_like
            Condensed distance matrix (lower triangle only).
        perm_order : 2D array_like
            Permutation index array (n_perm x n).
        xmean : float
            Mean of the condensed form of x.
        normxm : float
            Norm of (x_flat - xmean).
        ym_normalized : 1D array_like
            (y_flat - ymean) / normym, pre-normalized.
        permuted_stats : 1D array_like
            Output array (n_perm,) to write correlation coefficients into.

        """
        n_perm = perm_order.shape[0]
        n = perm_order.shape[1]
        mul = 1.0 / normxm
        add = -xmean / normxm

        # Position of each row of x in each permutation. Stored as int32 to
        # keep the extra memory at 4 * n_perm * n bytes (n is far below 2**31).
        inv = np.empty((n_perm, n), dtype=np.int32)
        for p in prange(n_perm):
            for i in range(n):
                inv[p, perm_order[p, i]] = i

        # Rows of x unpacked per pass; any value gives the same result. Of 32,
        # 128 and 512, 32 was fastest for n from 2000 to 10000 on 16 cores.
        # The panel holds panel_rows * n values.
        panel_rows = 32
        panel = np.empty((panel_rows, n), dtype=x_data.dtype)
        acc = np.zeros(n_perm)

        for a0 in range(0, n, panel_rows):
            a1 = min(a0 + panel_rows, n)
            for a in prange(a0, a1):
                r = a - a0
                for c in range(n):
                    if c < a:
                        panel[r, c] = x_data[c * n + a - ((c + 2) * (c + 1)) // 2]
                    elif c > a:
                        panel[r, c] = x_data[a * n + c - ((a + 2) * (a + 1)) // 2]
                    else:
                        panel[r, c] = 0.0

            for p in prange(n_perm):
                my_ps = acc[p]
                for a in range(a0, a1):
                    row = np.int64(inv[p, a])
                    if row < n - 1:
                        row_start = row * (n - 1) - ((row - 1) * row) // 2
                        for icol in range(n - row - 1):
                            col = icol + row + 1
                            yval = ym_normalized[row_start + icol]
                            xval = panel[a - a0, perm_order[p, col]] * mul + add
                            my_ps = yval * xval + my_ps
                acc[p] = my_ps

        for p in range(n_perm):
            my_ps = acc[p]
            if my_ps > 1.0:
                my_ps = 1.0
            elif my_ps < -1.0:
                my_ps = -1.0
            permuted_stats[p] = my_ps

    @njit(parallel=True)
    def _mantel_perm_cross_nb(x_data, perm_order, y_flat, cross):
        """Exact int64 sums of x[perm] * y for each permutation.

        x_data is the full integer matrix and y_flat the condensed integer
        vector. The caller must have checked that no sum can overflow int64.
        """
        n_perm = perm_order.shape[0]
        n = perm_order.shape[1]

        for p in prange(n_perm):
            acc = np.int64(0)
            for row in range(n - 1):
                vrow = perm_order[p, row]
                row_start = row * (n - 1) - ((row - 1) * row) // 2
                for icol in range(n - row - 1):
                    col = icol + row + 1
                    xval = np.int64(x_data[vrow, perm_order[p, col]])
                    acc += xval * np.int64(y_flat[row_start + icol])
            cross[p] = acc

    @njit(parallel=True)
    def _mantel_perm_cross_condensed_nb(x_data, perm_order, y_flat, cross):
        """Same as _mantel_perm_cross_nb, with x_data in condensed form.

        Rows of x are unpacked into a dense panel as in
        _mantel_perm_pearsonr_condensed_nb.
        """
        n_perm = perm_order.shape[0]
        n = perm_order.shape[1]

        inv = np.empty((n_perm, n), dtype=np.int32)
        for p in prange(n_perm):
            for i in range(n):
                inv[p, perm_order[p, i]] = i

        # Same panel size as _mantel_perm_pearsonr_condensed_nb.
        panel_rows = 32
        panel = np.empty((panel_rows, n), dtype=x_data.dtype)
        cross[:] = 0

        for a0 in range(0, n, panel_rows):
            a1 = min(a0 + panel_rows, n)
            for a in prange(a0, a1):
                r = a - a0
                for c in range(n):
                    if c < a:
                        panel[r, c] = x_data[c * n + a - ((c + 2) * (c + 1)) // 2]
                    elif c > a:
                        panel[r, c] = x_data[a * n + c - ((a + 2) * (a + 1)) // 2]
                    else:
                        panel[r, c] = 0

            for p in prange(n_perm):
                acc = cross[p]
                for a in range(a0, a1):
                    row = np.int64(inv[p, a])
                    if row < n - 1:
                        row_start = row * (n - 1) - ((row - 1) * row) // 2
                        for icol in range(n - row - 1):
                            col = icol + row + 1
                            xval = np.int64(panel[a - a0, perm_order[p, col]])
                            acc += xval * np.int64(y_flat[row_start + icol])
                cross[p] = acc


@array_api_doc(backends=["numpy", "jax", "torch", "cupy"])
def mantel(
    x: DistanceMatrix | ArrayLike,
    y: DistanceMatrix | ArrayLike,
    method: str = "pearson",
    permutations: int = 999,
    alternative: str = "two-sided",
    strict: bool = True,
    lookup: dict[str, str] | None = None,
    seed: SeedLike | None = None,
    engine: str | None = None,
) -> tuple[float, float, int]:
    r"""Compute correlation between distance matrices using the Mantel test.

    The Mantel test compares two distance matrices by computing the correlation
    between the distances in the lower (or upper) triangular portions of the
    symmetric distance matrices. Correlation can be computed using Pearson's
    product-moment correlation coefficient or Spearman's rank correlation
    coefficient.

    As defined in [1]_, the Mantel test computes a test statistic :math:`r_M`
    given two symmetric distance matrices :math:`D_X` and :math:`D_Y`.
    :math:`r_M` is defined as

    .. math::

       r_M=\frac{1}{d-1}\sum_{i=1}^{n-1}\sum_{j=i+1}^{n}
       stand(D_X)_{ij}stand(D_Y)_{ij}

    where

    .. math::

       d=\frac{n(n-1)}{2}

    and :math:`n` is the number of rows/columns in each of the distance
    matrices. :math:`stand(D_X)` and :math:`stand(D_Y)` are distance matrices
    with their upper triangles containing standardized distances. Note that
    since :math:`D_X` and :math:`D_Y` are symmetric, the lower triangular
    portions of the matrices could equivalently have been used instead of the
    upper triangular portions (the current function behaves in this manner).

    If ``method='spearman'``, the above equation operates on ranked distances
    instead of the original distances.

    Statistical significance is assessed via a permutation test. The rows and
    columns of the first distance matrix (`x`) are randomly permuted a
    number of times (controlled via `permutations`). A correlation coefficient
    is computed for each permutation and the p-value is the proportion of
    permuted correlation coefficients that are equal to or more extreme
    than the original (unpermuted) correlation coefficient. Whether a permuted
    correlation coefficient is 'more extreme' than the original correlation
    coefficient depends on the alternative hypothesis (controlled via
    `alternative`).

    Parameters
    ----------
    x, y : DistanceMatrix or array_like
        Input distance matrices to compare. If `x` and `y` are both
        ``DistanceMatrix`` instances, they will be reordered based on matching
        IDs (see `strict` and `lookup` below for handling matching/mismatching
        IDs); thus they are not required to be in the same ID order. If `x` and
        `y` are ``array_like``, no reordering is applied and both matrices must
        have the same shape. In either case, `x` and `y` must be at least 3x3
        in size *after* reordering and matching of IDs.
    method : {'pearson', 'spearman','kendalltau'}
        Method used to compute the correlation between distance matrices.
    permutations : int, optional
        Number of times to randomly permute `x` when assessing statistical
        significance. Must be greater than or equal to zero. If zero,
        statistical significance calculations will be skipped and the p-value
        will be ``np.nan``.
    alternative : {'two-sided', 'greater', 'less'}
        Alternative hypothesis to use when calculating statistical
        significance. The default ``'two-sided'`` alternative hypothesis
        calculates the proportion of permuted correlation coefficients whose
        magnitude (i.e. after taking the absolute value) is greater than or
        equal to the absolute value of the original correlation coefficient.
        ``'greater'`` calculates the proportion of permuted coefficients that
        are greater than or equal to the original coefficient. ``'less'``
        calculates the proportion of permuted coefficients that are less than
        or equal to the original coefficient.
    strict : bool, optional
        If ``True``, raises a ``ValueError`` if IDs are found that do not exist
        in both distance matrices. If ``False``, any nonmatching IDs are
        discarded before running the test. See `n` (in Returns section below)
        for the number of matching IDs that were used in the test. This
        parameter is ignored if `x` and `y` are ``array_like``.
    lookup : dict, optional
        Maps each ID in the distance matrices to a new ID. Used to match up IDs
        across distance matrices prior to running the Mantel test. If the IDs
        already match between the distance matrices, this parameter is not
        necessary. This parameter is disallowed if `x` and `y` are
        ``array_like``.
    seed : int, Generator or RandomState, optional
        A user-provided random seed or random generator instance. See
        :func:`details <skbio.util.get_rng>`.

        .. versionadded:: 0.6.3
    engine : {'cython', 'numba', 'fast'}, optional
        Compute engine for permutation calculations with the 'pearson' and 'spearman'
        methods. Other methods are not impacted. If None (default), the global
        ``compute_engine`` setting will be used. 'fast' selects Numba if installed,
        otherwise Cython. See :ref:`compute_engines` for details and requirements.

        .. versionadded:: 0.7.4

    Returns
    -------
    corr_coeff : float
        Correlation coefficient of the test (depends on `method`).
    p_value : float
        p-value of the test.
    n : int
        Number of rows/columns in each of the distance matrices, after any
        reordering/matching of IDs. If ``strict=False``, nonmatching IDs may
        have been discarded from one or both of the distance matrices prior to
        running the Mantel test, so this value may be important as it indicates
        the *actual* size of the matrices that were compared.

    Raises
    ------
    ValueError
        If `x` and `y` are not at least 3x3 in size after reordering/matching
        of IDs, or an invalid `method`, number of `permutations`, or
        `alternative` are provided.
    TypeError
        If `x` and `y` are not both ``DistanceMatrix`` instances or
        ``array_like``.

    See Also
    --------
    DistanceMatrix
    scipy.stats.pearsonr
    scipy.stats.spearmanr
    pwmantel

    Notes
    -----
    The Mantel test was first described in [2]_. The general algorithm and
    interface are similar to ``vegan::mantel``, available in R's vegan
    package [3]_.

    This function uses parallel computation for improved performance. See the
    :ref:`parallelization guide <parallelization>` for information on controlling the
    number of threads used.

    On GPU-resident distance matrices with ``engine='numba'``, a fused GPU kernel
    runs on CuPy or PyTorch matrices, on both CUDA and ROCm devices. The exception
    is ROCm PyTorch on stacks where a Numba HIP kernel cannot be compiled after
    ROCm PyTorch has been imported in the same process; those matrices fall back
    to the array-API path, which runs on the device regardless. The result is
    identical across all paths.

    With ``engine='numba'``, GPU buffers must belong to the default device. On a
    system with several devices, the default must be changed to match the buffer
    ownership before this function is invoked, through ``select_device`` of the
    Numba GPU module in use: ``numba_cuda_mlir.cuda`` or ``numba.cuda`` on CUDA,
    ``numba.hip`` on ROCm.
    A mismatch is not reported when the kernel is launched, and on ROCm it has
    been observed to leave the GPU context unusable for the rest of the process.
    The array-API path, taken when ``engine='numba'`` is not requested, honors
    whichever device the input is on.

    With ``method='pearson'`` and ``engine='numba'``, NumPy arrays of 8, 16 or 32
    bit integers for both `x` and `y` are summed exactly in 64-bit integers. If a
    sum could exceed that range, the float64 computation is used instead.

    ``np.nan`` will be returned for the p-value if `permutations` is zero or if
    the correlation coefficient is ``np.nan``. The correlation coefficient will
    be ``np.nan`` if one or both of the inputs does not have any variation
    (i.e. the distances are all constant) and ``method='spearman'``.

    References
    ----------
    .. [1] Legendre, P. and Legendre, L. (2012) Numerical Ecology. 3rd English
       Edition. Elsevier.

    .. [2] Mantel, N. (1967). "The detection of disease clustering and a
       generalized regression approach". Cancer Research 27 (2): 209-220. PMID
       6018555.

    .. [3] http://cran.r-project.org/web/packages/vegan/index.html

    Examples
    --------
    Import the functionality we'll use in the following examples:

    >>> from skbio import DistanceMatrix
    >>> from skbio.stats.distance import mantel

    Define two 3x3 distance matrices:

    >>> x = DistanceMatrix([[0, 1, 2],
    ...                     [1, 0, 3],
    ...                     [2, 3, 0]])
    >>> y = DistanceMatrix([[0, 2, 7],
    ...                     [2, 0, 6],
    ...                     [7, 6, 0]])

    Compute the Pearson correlation between them and assess significance using
    a two-sided test with 999 permutations:

    >>> coeff, p_value, n = mantel(x, y)
    >>> print(round(coeff, 4))
    0.7559

    Thus, we see a moderate-to-strong positive correlation (:math:`r_M=0.7559`)
    between the two matrices.

    In the previous example, the distance matrices (``x`` and ``y``) have the
    same IDs, in the same order:

    >>> x.ids
    ('0', '1', '2')
    >>> y.ids
    ('0', '1', '2')

    If necessary, ``mantel`` will reorder the distance matrices prior to
    running the test. The function also supports a ``lookup`` dictionary that
    maps distance matrix IDs to new IDs, providing a way to match IDs between
    distance matrices prior to running the Mantel test.

    For example, let's reassign the distance matrices' IDs so that there are no
    matching IDs between them:

    >>> x.ids = ('a', 'b', 'c')
    >>> y.ids = ('d', 'e', 'f')

    If we rerun ``mantel``, we get the following error notifying us that there
    are nonmatching IDs (this is the default behavior with ``strict=True``):

    >>> mantel(x, y)
    Traceback (most recent call last):
        ...
    ValueError: IDs exist that are not in both distance matrices.

    If we pass ``strict=False`` to ignore/discard nonmatching IDs, we see that
    no matches exist between `x` and `y`, so the Mantel test still cannot be
    run:

    >>> mantel(x, y, strict=False)
    Traceback (most recent call last):
        ...
    ValueError: No matching IDs exist between the distance matrices.

    To work around this, we can define a ``lookup`` dictionary to specify how
    the IDs should be matched between distance matrices:

    >>> lookup = {'a': 'A', 'b': 'B', 'c': 'C',
    ...           'd': 'A', 'e': 'B', 'f': 'C'}

    ``lookup`` maps each ID to ``'A'``, ``'B'``, or ``'C'``. If we rerun
    ``mantel`` with ``lookup``, we get the same results as the original
    example where all distance matrix IDs matched:

    >>> coeff, p_value, n = mantel(x, y, lookup=lookup)
    >>> print(round(coeff, 4))
    0.7559

    ``mantel`` also accepts input that is ``array_like``. For example, if we
    redefine `x` and `y` as nested Python lists instead of ``DistanceMatrix``
    instances, we obtain the same result:

    >>> x = [[0, 1, 2],
    ...      [1, 0, 3],
    ...      [2, 3, 0]]
    >>> y = [[0, 2, 7],
    ...      [2, 0, 6],
    ...      [7, 6, 0]]
    >>> coeff, p_value, n = mantel(x, y)
    >>> print(round(coeff, 4))
    0.7559

    It is import to note that reordering/matching of IDs (and hence the
    ``strict`` and ``lookup`` parameters) do not apply when input is
    ``array_like`` because there is no notion of IDs.

    """
    if method in ("pearson", "spearman"):
        special = True
    elif method == "kendalltau":
        corr_func = kendalltau
        special = False  # set to true, if we have a dedicated implementation
    else:
        raise ValueError("Invalid correlation method '%s'." % method)

    engine = _resolve_engine(
        engine,
        ("cython", "numba"),
        fast="numba" if NUMBA_AVAILABLE else "cython",
    )

    if permutations < 0:
        raise ValueError(
            "Number of permutations must be greater than or equal to zero."
        )
    if alternative not in ("two-sided", "greater", "less"):
        raise ValueError("Invalid alternative hypothesis '%s'." % alternative)

    # A DistanceMatrix backed by a non-NumPy (e.g. GPU-resident) buffer is
    # dispatched to the backend-agnostic xp path for pearson/spearman so the
    # matrices stay on their device. kendalltau has no xp path and falls through
    # to the host/scipy route below, where _order_dms materializes on host.
    x_is_xp = isinstance(x, DistanceMatrix) and not _aac.is_numpy_array(x.data)
    y_is_xp = isinstance(y, DistanceMatrix) and not _aac.is_numpy_array(y.data)

    if special and (x_is_xp or y_is_xp):
        if not (x_is_xp and y_is_xp) or (
            _aac.array_namespace(x.data) is not _aac.array_namespace(y.data)
        ):
            # mixed or mismatched backends: fall back to the NumPy path below with
            # a warning rather than a hard failure.
            warn(
                "x and y are not both DistanceMatrix objects on the same array "
                "backend; falling back to the NumPy path.",
                UserWarning,
            )
        else:
            # both are non-NumPy DistanceMatrix objects on the same backend: align
            # ids exactly like the NumPy path; the reorder/filter stays on the
            # input's device (distmat_reorder is array-API aware).
            x, y = _order_dms(x, y, strict=strict, lookup=lookup)
            # Both paths below need the full matrices; a condensed one is
            # expanded on its own device.
            x_data, y_data = x.redundant_form(), y.redundant_form()
            # With engine="numba" and a matching Numba GPU backend, run the fused
            # GPU kernel on the device-resident matrices; otherwise take the
            # backend-agnostic array-API path.
            gpu = _numba_gpu_module_for(x_data) if engine == "numba" else None
            if gpu is not None:
                attempt_seed = _GpuAttemptSeed(seed)
                try:
                    with attempt_seed.attempt():
                        return _run_mantel_gpu(
                            gpu,
                            x_data,
                            y_data,
                            permutations,
                            attempt_seed,
                            alternative,
                            spearman=(method == "spearman"),
                        )
                except Exception:
                    # The fused kernel could not build/run on this stack; record
                    # it and fall back to the array-API path (correct anywhere).
                    seed = attempt_seed.for_fallback()
                    _mark_gpu_unavailable(x.data)
            return _mantel_stats_pearson_xp(
                x_data,
                y_data,
                permutations,
                seed,
                alternative,
                spearman=(method == "spearman"),
            )

    # Default NumPy path: reached for kendalltau (no xp path), when neither input
    # is a non-NumPy array, or when the inputs were not all on the same backend
    # (the fallback above). A non-NumPy DistanceMatrix is materialized on the host
    # here (SciPy's kendalltau is host-only, and _order_dms runs on host).
    if x_is_xp:
        x = DistanceMatrix(_get_array(x.data, to_numpy=True), x.ids)
    if y_is_xp:
        y = DistanceMatrix(_get_array(y.data, to_numpy=True), y.ids)

    # keep the integers, _order_dms casts them to float64
    int_xy = None
    if _is_small_int(x) and _is_small_int(y):
        int_xy = (x, y)

    x, y = _order_dms(x, y, strict=strict, lookup=lookup)

    n = x.shape[0]
    if n < 3:
        raise ValueError(
            "Distance matrices must have at least 3 matching IDs "
            "between them (i.e., minimum 3x3 in size)."
        )

    if special:
        if method == "pearson":
            orig_stat, comp_stat, permuted_stats = _mantel_stats_pearson(
                x, y, permutations, seed, engine, int_xy
            )
        else:
            orig_stat, comp_stat, permuted_stats = _mantel_stats_spearman(
                x, y, permutations, seed, engine
            )

    else:
        x_flat = x.condensed_form()
        y_flat = y.condensed_form()

        orig_stat = comp_stat = corr_func(x_flat, y_flat)[0]
        del x_flat

        permuted_stats = []
        if not (permutations == 0 or np.isnan(orig_stat)):
            # This path permutes inside the loop, so it needs one generator that
            # advances across iterations; a seed would repeat the same draw.
            rng = get_rng(seed)
            perm_gen = (
                corr_func(x.permute(condensed=True, seed=rng), y_flat)[0]
                for _ in range(permutations)
            )
            permuted_stats = np.fromiter(perm_gen, float, count=permutations)

        del y_flat

    if permutations == 0 or np.isnan(orig_stat):
        p_value = np.nan
    else:
        if alternative == "two-sided":
            count_better = (np.absolute(permuted_stats) >= np.absolute(comp_stat)).sum()
        elif alternative == "greater":
            count_better = (permuted_stats >= comp_stat).sum()
        else:
            count_better = (permuted_stats <= comp_stat).sum()

        p_value = (count_better + 1) / (permutations + 1)

    return orig_stat, p_value, n


def _upper_tri_xp(xp, n, device=None):
    """Row-major upper-triangle (i < j) index vectors, matching condensed order."""
    idx = xp.arange(n, device=device)
    ones = xp.ones(n, dtype=idx.dtype, device=device)
    ii = idx[:, None] * ones[None, :]
    jj = ones[:, None] * idx[None, :]
    mask = idx[:, None] < idx[None, :]
    return xp.astype(ii[mask], idx.dtype), xp.astype(jj[mask], idx.dtype)


def _xp_rank_average(xp, a):
    """Average-tie ranks, matching ``scipy.stats.rankdata`` (method='average')."""
    n = a.shape[0]
    dev = _device(a)
    sorter = xp.argsort(a, stable=True)
    inv = xp.argsort(sorter)  # inverse permutation without item assignment
    a_sorted = a[sorter]
    obs = xp.concat([xp.asarray([True], device=dev), a_sorted[1:] != a_sorted[:-1]])
    dense = xp.cumulative_sum(xp.astype(obs, xp.int64), axis=0)[inv]
    count_nz = xp.nonzero(obs)[0]
    count = xp.concat([count_nz, xp.asarray([n], dtype=count_nz.dtype, device=dev)])
    return 0.5 * (
        xp.astype(count[dense], xp.float64)
        + xp.astype(count[dense - 1], xp.float64)
        + 1.0
    )


def _mantel_stats_pearson_xp(x, y, permutations, seed, alternative, spearman=False):
    """Mantel pearson/spearman result in the ``xp`` namespace.

    Backend-agnostic equivalent of ``_mantel_stats_pearson``/``_spearman`` for
    full (non-condensed) array-API matrices. Matches the RNG usage of the NumPy
    path (identity permutation first, then ``permutations`` calls to
    ``rng.permutation(n)``) so p-values are reproducible and identical.

    Returns ``(orig_stat, p_value, n)``, matching ``mantel``'s return.
    """
    rng = get_rng(seed)
    xp, X, Y = ingest_array(x, y)
    if X.shape != Y.shape:
        raise ValueError("Distance matrices must have the same shape.")
    if (X.ndim != 2) or (X.shape[0] != X.shape[1]):
        raise ValueError("Distance matrix must be a square 2-D array.")
    n = X.shape[0]
    if n < 3:
        raise ValueError(
            "Distance matrices must have at least 3 matching IDs "
            "between them (i.e., minimum 3x3 in size)."
        )

    iu0, iu1 = _upper_tri_xp(xp, n, device=_device(X))
    x_flat = X[iu0, iu1]
    y_flat = Y[iu0, iu1]

    if spearman:
        x_flat = _xp_rank_average(xp, x_flat)
        y_flat = _xp_rank_average(xp, y_flat)
        # rebuild the ranked symmetric matrix so permuted pairs can be gathered
        # (one-time host assembly; on-device gather is a possible follow-up).
        xr = _get_array(x_flat, to_numpy=True)
        i0, j0 = _get_array(iu0, to_numpy=True), _get_array(iu1, to_numpy=True)
        full = np.zeros((n, n), dtype=np.float64)
        full[i0, j0] = xr
        full[j0, i0] = xr
        Xsrc = xp.asarray(full, device=_device(X))
    else:
        Xsrc = X

    # constant input -> correlation undefined (matches scipy/skbio behavior)
    if bool(xp.all(x_flat == x_flat[0])) or bool(xp.all(y_flat == y_flat[0])):
        warn(ConstantInputWarning())
        return np.nan, np.nan, n

    xmean = xp.mean(x_flat)
    normxm = xp.sqrt(xp.sum((x_flat - xmean) ** 2))
    ymean = xp.mean(y_flat)
    normym = xp.sqrt(xp.sum((y_flat - ymean) ** 2))
    ym_norm = (y_flat - ymean) / normym

    # near-constant input -> loss of precision in r (matches the NumPy path)
    threshold = 1e-13
    if (float(normxm) < threshold * abs(float(xmean))) or (
        float(normym) < threshold * abs(float(ymean))
    ):
        warn(NearConstantInputWarning())

    def _corr(cond):
        s = float(xp.sum(((cond - xmean) / normxm) * ym_norm))
        return max(min(s, 1.0), -1.0)

    orig_stat = _corr(x_flat)
    comp_stat = orig_stat
    permuted_stats = []
    if not (permutations == 0 or np.isnan(orig_stat)):
        # identity permutation gives comp_stat (matches perm_order[0] in the
        # NumPy path); the RNG is then consumed exactly `permutations` times.
        idx = xp.arange(n, device=_device(X))
        comp_stat = _corr(Xsrc[idx[iu0], idx[iu1]])
        permuted_stats = np.empty(permutations, dtype=np.float64)
        for k in range(permutations):
            pp = xp.asarray(rng.permutation(n), device=_device(X))
            permuted_stats[k] = _corr(Xsrc[pp[iu0], pp[iu1]])

    # p-value from the permutation distribution (matches the NumPy path exactly)
    if permutations == 0 or np.isnan(orig_stat):
        p_value = np.nan
    else:
        if alternative == "two-sided":
            count_better = (np.absolute(permuted_stats) >= np.absolute(comp_stat)).sum()
        elif alternative == "greater":
            count_better = (permuted_stats >= comp_stat).sum()
        else:
            count_better = (permuted_stats <= comp_stat).sum()
        p_value = (count_better + 1) / (permutations + 1)
    return orig_stat, p_value, n


def _device(arr):
    """Best-effort device of an array-API array (None if not exposed)."""
    return getattr(arr, "device", None)


def _mantel_stats_pearson_flat(x, y_flat, permutations, seed=None, engine=None):
    """Compute original and permuted stats using pearsonr.

    Parameters
    ----------
    x : DistanceMatrix
        Input distance matrix.
    y_flat: 1D array
        Compact representation of a distance matrix.
    permutations : int
        Number of times to randomly permute `x` when assessing statistical
        significance. Must be greater than or equal to zero. If zero,
        statistical significance calculations will be skipped and
        permuted_stats will be an empty array.
    seed : int, Generator or RandomState, optional
        A user-provided random seed or random generator instance.

    Returns
    -------
    orig_stat : 1D array_like
        Correlation coefficient of the test.
    comp_stat : 1D array_like
        Correlation coefficient to compare against permuted_stats, usually
        the same as orig_stat, but on certain architectures it will differ.
        This should be used for any p-value calculation as it will match the
        values for any "self-permutations" in the permuted_stats.
    permuted_stats : 1D array_like
        Permuted correlation coefficients of the test.

    """
    rng = get_rng(seed)
    x_flat = x.condensed_form()

    # If an input is constant, the correlation coefficient is not defined.
    if (x_flat == x_flat[0]).all() or (y_flat == y_flat[0]).all():
        warn(ConstantInputWarning())
        return np.nan, np.nan, []

    # inline pearsonr, condensed from scipy.stats.pearsonr
    xmean = x_flat.mean()
    xm = x_flat - xmean
    normxm = np.linalg.norm(xm)
    xm_normalized = xm / normxm
    del xm
    del x_flat

    ymean = y_flat.mean()
    ym = y_flat - ymean
    normym = np.linalg.norm(ym)
    ym_normalized = ym / normym
    del ym

    threshold = 1e-13
    if (normxm < threshold * abs(xmean)) or (normym < threshold * abs(ymean)):
        # If all the values in x (likewise y) are very close to the mean,
        # the loss of precision that occurs in the subtraction xm = x - xmean
        # might result in large errors in r.
        warn(NearConstantInputWarning())

    orig_stat = np.dot(xm_normalized, ym_normalized)

    # Presumably, if abs(orig_stat) > 1, then it is only some small artifact of
    # floating point arithmetic.
    orig_stat = max(min(orig_stat, 1.0), -1.0)

    mat_n = x.shape[0]
    # note: xmean and normxm do not change with permutations
    permuted_stats = []
    comp_stat = orig_stat
    if not (permutations == 0 or np.isnan(orig_stat)):
        # inline DistanceMatrix.permute, grouping them together
        x_data = x._data
        if not x_data.flags.c_contiguous:
            x_data = np.asarray(x_data, order="C")

        # compute all pearsonr permutations at once
        # create first the list of permutations
        perm_order = np.empty((permutations + 1, mat_n), dtype=np.intp)
        # first row/statistic will be comp_stat
        perm_order[0, :] = np.arange(mat_n)
        for row in range(1, permutations + 1):
            perm_order[row, :] = rng.permutation(mat_n)

        permuted_stats = np.empty(permutations + 1, dtype=x_data.dtype)
        if x._flags["CONDENSED"]:
            if engine == "numba":
                _mantel_perm_pearsonr_condensed_nb(
                    x_data, perm_order, xmean, normxm, ym_normalized, permuted_stats
                )
            else:
                mantel_perm_pearsonr_condensed_cy(
                    x_data, perm_order, xmean, normxm, ym_normalized, permuted_stats
                )
        else:
            if engine == "numba":
                _mantel_perm_pearsonr_nb(
                    x_data, perm_order, xmean, normxm, ym_normalized, permuted_stats
                )
            else:
                mantel_perm_pearsonr_cy(
                    x_data, perm_order, xmean, normxm, ym_normalized, permuted_stats
                )
        comp_stat = permuted_stats[0]
        permuted_stats = permuted_stats[1:]

    return orig_stat, comp_stat, permuted_stats


def _is_small_int(a):
    """Whether `a` is a plain, native NumPy array of 8, 16 or 32 bit integers."""
    return (
        type(a) is np.ndarray
        and a.dtype.kind in "iu"
        and a.dtype.itemsize <= 4
        and a.dtype.isnative
    )


def _mantel_stats_pearson_int(n, int_xy, permutations, seed=None):
    """Compute Pearson Mantel statistics with exact int64 accumulation.

    Only the sum of x[perm] * y changes with the permutation, so it is
    accumulated in int64. The rest is computed from Python integers.

    Parameters
    ----------
    n : int
        Number of objects.
    int_xy : tuple of ndarray
        Integer data of x and y, full or condensed.
    permutations : int
        Number of times to randomly permute `x`.
    seed : int, Generator or RandomState, optional
        A user-provided random seed or random generator instance.

    Returns
    -------
    tuple or None
        ``orig_stat, comp_stat, permuted_stats`` as in
        ``_mantel_stats_pearson_flat``, or None if a sum could overflow int64.

    """
    x_int, y_int = int_xy
    # squareform keeps the integer dtype and needs no index arrays
    x_flat = squareform(x_int, checks=False) if x_int.ndim == 2 else x_int
    y_flat = squareform(y_int, checks=False) if y_int.ndim == 2 else y_int
    m = x_flat.size

    xlo, xhi = int(x_flat.min()), int(x_flat.max())
    ylo, yhi = int(y_flat.min()), int(y_flat.max())
    # each sum below has m products, none larger than vmax**2
    vmax = max(-xlo, xhi, -ylo, yhi)
    if m * vmax**2 > np.iinfo(np.int64).max:
        return None

    rng = get_rng(seed)

    # If an input is constant, the correlation coefficient is not defined.
    if xlo == xhi or ylo == yhi:
        warn(ConstantInputWarning())
        return np.nan, np.nan, []

    def _dot(a, b):
        # einsum casts to int64 in small buffers, without a full copy
        return int(np.einsum("i,i->", a, b, dtype=np.int64))

    sx, sy = int(x_flat.sum(dtype=np.int64)), int(y_flat.sum(dtype=np.int64))
    denom = sqrt(m * _dot(x_flat, x_flat) - sx * sx) * sqrt(
        m * _dot(y_flat, y_flat) - sy * sy
    )
    offset = sx * sy

    def _stat(cross):
        return max(min((m * cross - offset) / denom, 1.0), -1.0)

    orig_stat = np.float64(_stat(_dot(x_flat, y_flat)))
    permuted_stats = []
    comp_stat = orig_stat
    if permutations > 0:
        perm_order = np.empty((permutations + 1, n), dtype=np.intp)
        perm_order[0, :] = np.arange(n)
        for row in range(1, permutations + 1):
            perm_order[row, :] = rng.permutation(n)

        x_data = np.ascontiguousarray(x_int)
        cross = np.empty(permutations + 1, dtype=np.int64)
        if x_data.ndim == 1:
            _mantel_perm_cross_condensed_nb(x_data, perm_order, y_flat, cross)
        else:
            _mantel_perm_cross_nb(x_data, perm_order, y_flat, cross)
        stats = np.array([_stat(c) for c in cross.tolist()])
        comp_stat = stats[0]
        permuted_stats = stats[1:]

    return orig_stat, comp_stat, permuted_stats


def _mantel_stats_pearson(x, y, permutations, seed=None, engine=None, int_xy=None):
    """Compute original and permuted stats using pearsonr.

    Parameters
    ----------
    x, y : DistanceMatrix
        Input distance matrices to compare.
    permutations : int
        Number of times to randomly permute `x` when assessing statistical
        significance. Must be greater than or equal to zero. If zero,
        statistical significance calculations will be skipped and
        permuted_stats will be an empty array.
    seed : int, Generator or RandomState, optional
        A user-provided random seed or random generator instance.
    int_xy : tuple of ndarray, optional
        Original small-integer data of `x` and `y`. With the numba engine, the
        sums are then accumulated exactly in int64, unless they could overflow.

    Returns
    -------
    orig_stat : 1D array_like
        Correlation coefficient of the test.
    comp_stat : 1D array_like
        Correlation coefficient to compare against permuted_stats, usually
        the same as orig_stat, but on certain architectures it will differ.
        This should be used for any p-value calculation as it will match the
        values for any "self-permutations" in the permuted_stats.
    permuted_stats : 1D array_like
        Permuted correlation coefficients of the test.

    """
    if int_xy is not None and engine == "numba":
        res = _mantel_stats_pearson_int(x.shape[0], int_xy, permutations, seed)
        if res is not None:
            return res
    y_flat = y.condensed_form()
    return _mantel_stats_pearson_flat(x, y_flat, permutations, seed, engine)


def _mantel_stats_spearman(x, y, permutations, seed=None, engine=None):
    """Compute original and permuted stats using spearmanr.

    Parameters
    ----------
    x, y : DistanceMatrix
        Input distance matrices to compare.
    permutations : int
        Number of times to randomly permute `x` when assessing statistical
        significance. Must be greater than or equal to zero. If zero,
        statistical significance calculations will be skipped and
        permuted_stats will be an empty array.
    seed : int, Generator or RandomState, optional
        A user-provided random seed or random generator instance.

    Returns
    -------
    orig_stat : 1D array_like
        Correlation coefficient of the test.
    comp_stat : 1D array_like
        Correlation coefficient to compare against permuted_stats, usually
        the same as orig_stat, but on certain architectures it will differ.
        This should be used for any p-value calculation as it will match the
        values for any "self-permutations" in the permuted_stats.
    permuted_stats : 1D array_like
        Permuted correlation coefficients of the test.

    """
    x_flat = x.condensed_form()
    y_flat = y.condensed_form()

    # If an input is constant, the correlation coefficient is not defined.
    if (x_flat == x_flat[0]).all() or (y_flat == y_flat[0]).all():
        warn(ConstantInputWarning())
        return np.nan, np.nan, []

    y_rank = scipy.stats.rankdata(y_flat)
    del y_flat

    x_rank = scipy.stats.rankdata(x_flat)
    del x_flat

    # only the numba kernel is faster on the condensed form
    condensed = engine == "numba" and x._flags["CONDENSED"]
    x_rank_matrix = DistanceMatrix(x_rank, x.ids, condensed=condensed)
    del x_rank

    # for our purposes, spearman is just pearson on rankdata
    return _mantel_stats_pearson_flat(x_rank_matrix, y_rank, permutations, seed, engine)


def pwmantel(
    dms: Sequence[DistanceMatrix | ArrayLike],
    labels: Sequence[str | int] | None = None,
    method: str = "pearson",
    permutations: int = 999,
    alternative: str = "two-sided",
    strict: bool = True,
    lookup: dict[str, str] | None = None,
    seed: SeedLike | None = None,
) -> pd.DataFrame:
    """Run Mantel tests for every pair of given distance matrices.

    Runs a Mantel test for each pair of distance matrices and collates the
    results in a ``DataFrame``. Distance matrices do not need to be in the same
    ID order if they are ``DistanceMatrix`` instances. Distance matrices will
    be re-ordered prior to running each pairwise test, and if ``strict=False``,
    IDs that don't match between a pair of distance matrices will be dropped
    prior to running the test (otherwise a ``ValueError`` will be raised if
    there are nonmatching IDs between any pair of distance matrices).

    Parameters
    ----------
    dms : iterable of DistanceMatrix objects, array_like objects, or filepaths
        to distance matrices. If they are ``array_like``, no reordering or
        matching of IDs will be performed.
    labels : iterable of str or int, optional
        Labels for each distance matrix in `dms`. These are used in the results
        ``DataFrame`` to identify the pair of distance matrices used in a
        pairwise Mantel test. If ``None``, defaults to monotonically-increasing
        integers starting at zero.
    method : {'pearson', 'spearman'}
        Correlation method. See ``mantel`` function for more details.
    permutations : int, optional
        Number of permutations. See ``mantel`` function for more details.
    alternative : {'two-sided', 'greater', 'less'}
        Alternative hypothesis. See ``mantel`` function for more details.
    strict : bool, optional
        Handling of nonmatching IDs. See ``mantel`` function for more details.
    lookup : dict, optional
        Map existing IDs to new IDs. See ``mantel`` function for more details.
    seed : int, Generator or RandomState, optional
        A user-provided random seed or random generator instance. See
        :func:`details <skbio.util.get_rng>`.

        .. versionadded:: 0.6.3

    Returns
    -------
    pandas.DataFrame
        ``DataFrame`` containing the results of each pairwise test (one per
        row). Includes the number of objects considered in each test as column
        ``n`` (after applying `lookup` and filtering nonmatching IDs if
        ``strict=False``). Column ``p-value`` will display p-values as ``NaN``
        if p-values could not be computed (they are stored as ``np.nan`` within
        the ``DataFrame``; see ``mantel`` for more details).

    See Also
    --------
    mantel
    DistanceMatrix.read

    Notes
    -----
    This function uses parallel computation for improved performance.
    See the :ref:`parallelization guide <parallelization>` for information on
    controlling the number of threads used.

    Passing a list of filepaths can be useful as it allows for a smaller amount
    of memory consumption as it only loads two matrices at a time as opposed to
    loading all distance matrices into memory.

    Examples
    --------
    Import the functionality we'll use in the following examples:

    >>> from skbio import DistanceMatrix
    >>> from skbio.stats.distance import pwmantel

    Define three 3x3 distance matrices:

    >>> x = DistanceMatrix([[0, 1, 2],
    ...                     [1, 0, 3],
    ...                     [2, 3, 0]])
    >>> y = DistanceMatrix([[0, 2, 7],
    ...                     [2, 0, 6],
    ...                     [7, 6, 0]])
    >>> z = DistanceMatrix([[0, 5, 6],
    ...                     [5, 0, 1],
    ...                     [6, 1, 0]])

    Run Mantel tests for each pair of distance matrices (there are 3 possible
    pairs):

    >>> pwmantel((x, y, z), labels=('x', 'y', 'z'),
    ...          permutations=0) # doctest: +NORMALIZE_WHITESPACE
                 statistic p-value  n   method  permutations alternative
    dm1 dm2
    x   y     0.755929     NaN  3  pearson             0   two-sided
        z    -0.755929     NaN  3  pearson             0   two-sided
    y   z    -0.142857     NaN  3  pearson             0   two-sided

    Note that we passed ``permutations=0`` to suppress significance tests; the
    p-values in the output are labelled ``NaN``.

    """
    rng = get_rng(seed)
    num_dms = len(dms)

    if num_dms < 2:
        raise ValueError("Must provide at least two distance matrices.")

    if labels is None:
        labels = range(num_dms)
    else:
        if num_dms != len(labels):
            raise ValueError(
                "Number of labels must match the number of distance matrices."
            )
        if len(set(labels)) != len(labels):
            raise ValueError("Labels must be unique.")

    num_combs = scipy.special.comb(num_dms, 2, exact=True)
    results_dtype = [
        ("dm1", object),
        ("dm2", object),
        ("statistic", float),
        ("p-value", float),
        ("n", int),
        ("method", object),
        ("permutations", int),
        ("alternative", object),
    ]
    results = np.empty(num_combs, dtype=results_dtype)

    for i, pair in enumerate(combinations(zip(labels, dms), 2)):
        (xlabel, x), (ylabel, y) = pair
        if isinstance(x, str):
            x = DistanceMatrix.read(x)
        if isinstance(y, str):
            y = DistanceMatrix.read(y)

        stat, p_val, n = mantel(
            x,
            y,
            method=method,
            permutations=permutations,
            alternative=alternative,
            strict=strict,
            lookup=lookup,
            seed=rng,
        )

        results[i] = (xlabel, ylabel, stat, p_val, n, method, permutations, alternative)

    return pd.DataFrame.from_records(results, index=("dm1", "dm2"))


def _order_dms(x, y, strict=True, lookup=None):
    """Intersect distance matrices and put them in the same order."""
    x_is_dm = isinstance(x, DistanceMatrix)
    y_is_dm = isinstance(y, DistanceMatrix)

    if (x_is_dm and not y_is_dm) or (y_is_dm and not x_is_dm):
        raise TypeError(
            "Mixing DistanceMatrix and array_like input types is not "
            "supported. Both x and y must either be DistanceMatrix instances "
            "or array_like, but not mixed."
        )
    elif x_is_dm and y_is_dm:
        if lookup is not None:
            x = _remap_ids(x, lookup, "x", "first")
            y = _remap_ids(y, lookup, "y", "second")

        if tuple(x.ids) == tuple(y.ids):
            return x, y

        id_order = [id_ for id_ in x.ids if id_ in y]
        num_matches = len(id_order)

        if strict and ((num_matches != len(x.ids)) or (num_matches != len(y.ids))):
            raise ValueError("IDs exist that are not in both distance matrices.")

        if num_matches < 1:
            raise ValueError("No matching IDs exist between the distance matrices.")

        return x.filter(id_order), y.filter(id_order)
    else:
        # Both x and y aren't DistanceMatrix instances.
        if lookup is not None:
            raise ValueError(
                "ID lookup can only be provided if inputs are DistanceMatrix instances."
            )

        x = DistanceMatrix(x)
        y = DistanceMatrix(y)

        if x.shape != y.shape:
            raise ValueError("Distance matrices must have the same shape.")

        return x, y


def _remap_ids(dm, lookup, label, order):
    """Return a copy of `dm` with its IDs remapped based on `lookup`."""
    try:
        remapped_ids = [lookup[id_] for id_ in dm.ids]
    except KeyError as e:
        raise KeyError(
            "All IDs in the %s distance matrix (%s) must be in "
            "the lookup. Missing ID: %s" % (order, label, str(e))
        )

    # Create a copy as we'll be modifying the IDs in place.
    dm_copy = dm.copy()
    dm_copy.ids = remapped_ids
    return dm_copy
