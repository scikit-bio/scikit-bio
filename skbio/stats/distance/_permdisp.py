# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from __future__ import annotations

from functools import partial
from numbers import Integral
from typing import TYPE_CHECKING

import numpy as np
from scipy.stats import f_oneway

from ._cutils import geomedian_axis_one
from ._base import (
    _preprocess_input_sng,
    _run_monte_carlo_stats,
    _build_results,
    DistanceMatrix,
)
from ._gpu import _GpuAttemptSeed, _mark_gpu_unavailable, _numba_gpu_module_for
from ._permdisp_gpu import (
    _kernel_supports_shape,
    _run_permdisp_centroid_gpu,
    _run_permdisp_median_gpu,
)
from skbio.stats.ordination import pcoa, OrdinationResults
from skbio.stats.ordination._principal_coordinate_analysis import _pcoa_signed
from skbio.util import get_rng
from skbio.util._decorator import params_aliased
from skbio._config import _resolve_engine

import array_api_compat as _aac

try:
    from numba import njit, prange, get_num_threads

    NUMBA_AVAILABLE = True
except ImportError:
    NUMBA_AVAILABLE = False

if TYPE_CHECKING:  # pragma: no cover
    from numpy.typing import ArrayLike
    import pandas as pd
    from skbio.util._typing import SeedLike


if NUMBA_AVAILABLE:

    @njit
    def _anova_f_nb(dists, codes, counts, group_sums, num_groups):
        """One-way ANOVA F over per-sample distances to their group center.

        Shared by both center definitions: only the distances differ, the test
        around them does not. ``counts`` and ``group_sums`` are the per-group
        sample count and distance total, already accumulated by the caller
        while it walked the samples.
        """
        n = dists.shape[0]

        total = 0
        grand = 0.0
        for g in range(num_groups):
            total += counts[g]
            grand += group_sums[g]
        grand /= total

        ss_between = 0.0
        for g in range(num_groups):
            diff = group_sums[g] / counts[g] - grand
            ss_between += counts[g] * diff * diff

        ss_within = 0.0
        for i in range(n):
            g = codes[i]
            resid = dists[i] - group_sums[g] / counts[g]
            ss_within += resid * resid

        ms_between = ss_between / (num_groups - 1)
        ms_within = ss_within / (total - num_groups)
        if ms_within == 0.0:
            if ms_between == 0.0:
                return np.nan
            return np.inf
        return ms_between / ms_within

    @njit
    def _permdisp_f_stat_centroid_nb(samples, signs, codes, num_groups):
        """Levene-style F statistic on distances to each group's centroid.

        Reproduces one call of ``_compute_groups(samples, "centroid", codes)``:
        the group centroids, the Euclidean distance of every sample to its own
        centroid, and the one-way ANOVA F over those distances. ``codes`` holds
        the group index of each sample (0 to ``num_groups`` - 1).
        """
        n, d = samples.shape

        counts = np.zeros(num_groups, np.int64)
        centroids = np.zeros((num_groups, d), np.float64)
        for i in range(n):
            g = codes[i]
            counts[g] += 1
            for j in range(d):
                centroids[g, j] += samples[i, j]
        for g in range(num_groups):
            for j in range(d):
                centroids[g, j] /= counts[g]

        # distance of each sample to its own centroid, plus the per-group sum
        # needed for the group means below
        dists = np.empty(n, np.float64)
        group_sums = np.zeros(num_groups, np.float64)
        for i in range(n):
            g = codes[i]
            acc = 0.0
            for j in range(d):
                diff = samples[i, j] - centroids[g, j]
                acc += signs[j] * diff * diff
            val = np.sqrt(max(0.0, acc))
            dists[i] = val
            group_sums[g] += val

        # one-way ANOVA on the distances
        return _anova_f_nb(dists, codes, counts, group_sums, num_groups)

    @njit(parallel=True)
    def _permdisp_perm_stats_centroid_nb(samples, signs, perm_codes, num_groups):
        """F statistic for a batch of groupings, one per row of ``perm_codes``.

        The permutation loop is batched, one call per chunk, because the
        per-permutation work is O(n * d) with ``d`` the retained dimensions
        (10 by default), small enough that Python-level call overhead would
        otherwise dominate. Permutations are independent, so the parallel axis
        is the permutation rather than anything inside a single statistic.
        """
        n_perm = perm_codes.shape[0]
        out = np.empty(n_perm, np.float64)
        for p in prange(n_perm):
            out[p] = _permdisp_f_stat_centroid_nb(
                samples, signs, perm_codes[p], num_groups
            )
        return out

    @njit
    def _geomedian_nb(X, eps=1e-7, maxiters=500):
        """Geometric median of the columns of ``X``, shaped (dims, samples).

        Numba port of ``._cutils.geomedian_axis_one``, which is itself a port of
        hdmedians v0.14.2. Same modified Weiszfeld iteration and same convergence
        test, and it agrees with the Cython kernel to 1e-12 or better. The one
        deliberate difference is the placement of the test for every sample
        coinciding with the estimate, described where it is applied below.
        """
        p, n = X.shape

        y = np.zeros(p, np.float64)
        for j in range(p):
            acc = 0.0
            for i in range(n):
                acc += X[j, i]
            y[j] = acc / n

        if n == 1:
            return y

        D = np.empty(n, np.float64)
        Dinv = np.empty(n, np.float64)
        W = np.empty(n, np.float64)
        T = np.empty(p, np.float64)
        y1 = np.empty(p, np.float64)
        R = np.empty(p, np.float64)

        for _ in range(maxiters):
            for i in range(n):
                acc = 0.0
                for j in range(p):
                    diff = X[j, i] - y[j]
                    acc += diff * diff
                Di = np.sqrt(acc)
                D[i] = Di
                # A sample sitting on the current estimate contributes no
                # direction, so it is dropped from the weights and added back
                # through the nzeros correction below.
                Dinv[i] = 1.0 / Di if abs(Di) > eps else 0.0

            nzeros = n
            for i in range(n):
                if abs(D[i]) > eps:
                    nzeros -= 1

            # Every sample sits on the estimate, so there is no direction left
            # to move in and the estimate is the median. Checked before the
            # weights because the inverse distances are then all zero and their
            # total would divide by zero just below; the Cython original tests
            # this after dividing and raises instead.
            if nzeros == n:
                break

            Dinvs = 0.0
            for i in range(n):
                Dinvs += Dinv[i]
            for i in range(n):
                W[i] = Dinv[i] / Dinvs

            for j in range(p):
                total = 0.0
                for i in range(n):
                    if abs(D[i]) > eps:
                        total += W[i] * X[j, i]
                T[j] = total

            if nzeros == 0:
                for j in range(p):
                    y1[j] = T[j]
            else:
                for j in range(p):
                    R[j] = (T[j] - y[j]) * Dinvs
                r = 0.0
                for j in range(p):
                    r += R[j] * R[j]
                r = np.sqrt(r)
                rinv = nzeros / r if r > eps else 0.0
                for j in range(p):
                    y1[j] = max(0.0, 1 - rinv) * T[j] + min(1.0, rinv) * y[j]

            dist = 0.0
            for j in range(p):
                diff = y[j] - y1[j]
                dist += diff * diff
            if np.sqrt(dist) < eps:
                break

            for j in range(p):
                y[j] = y1[j]

        return y

    @njit
    def _permdisp_f_stat_median_nb(samples, signs, codes, num_groups):
        """As :func:`_permdisp_f_stat_centroid_nb`, but around group medians.

        The center of each group is its geometric median rather than its mean,
        which is what ``test="median"`` selects.
        """
        n, d = samples.shape
        n_pos = np.sum(signs > 0)

        counts = np.zeros(num_groups, np.int64)
        for i in range(n):
            counts[codes[i]] += 1

        dists = np.empty(n, np.float64)
        group_sums = np.zeros(num_groups, np.float64)
        for g in range(num_groups):
            size = counts[g]
            # Positive axes precede negative axes in the signed ordination.
            positive = np.empty((n_pos, size), np.float64)
            negative = np.empty((d - n_pos, size), np.float64)
            idx = np.empty(size, np.int64)
            k = 0
            for i in range(n):
                if codes[i] == g:
                    idx[k] = i
                    for j in range(n_pos):
                        positive[j, k] = samples[i, j]
                    for j in range(d - n_pos):
                        negative[j, k] = samples[i, n_pos + j]
                    k += 1
            center_pos = _geomedian_nb(positive)
            center_neg = _geomedian_nb(negative) if n_pos < d else np.empty(0)
            for m in range(size):
                acc = 0.0
                for j in range(n_pos):
                    diff = samples[idx[m], j] - center_pos[j]
                    acc += diff * diff
                for j in range(d - n_pos):
                    diff = samples[idx[m], n_pos + j] - center_neg[j]
                    acc -= diff * diff
                val = np.sqrt(max(0.0, acc))
                dists[idx[m]] = val
                group_sums[g] += val

        return _anova_f_nb(dists, codes, counts, group_sums, num_groups)

    @njit(parallel=True)
    def _permdisp_perm_stats_median_nb(samples, signs, perm_codes, num_groups):
        """F statistic for a batch of groupings, around group medians."""
        n_perm = perm_codes.shape[0]
        out = np.empty(n_perm, np.float64)
        for p in prange(n_perm):
            out[p] = _permdisp_f_stat_median_nb(
                samples, signs, perm_codes[p], num_groups
            )
        return out


# Permutations processed per batched kernel call, per thread. The permutation is
# the parallel axis here, so this is what keeps every worker supplied; it is
# deliberately a few dozen per thread rather than one so the kernel launch is
# amortized, and it bounds the grouping buffer to (CHUNK x n).
_PERM_CHUNK_PER_THREAD = 32


@params_aliased(
    [
        ("dimensions", "number_of_dimensions", "0.7.0", False),
        ("distmat", "distance_matrix", "0.7.0", False),
    ]
)
def permdisp(
    distmat: DistanceMatrix | OrdinationResults,
    grouping: pd.DataFrame | ArrayLike,
    column: str | None = None,
    test: str = "median",
    permutations: int = 999,
    method: str = "eigh",
    dimensions: int = 10,
    seed: SeedLike | None = None,
    warn_neg_eigval: bool | float = 0.01,
    engine: str | None = None,
) -> pd.Series:
    r"""Test for homogeneity of multivariate dispersions.

    PERMDISP is a multivariate analog of Levene's test for equal variances. It uses
    principal coordinates to measure how far each sample lies from its own group
    center. An *F*-statistic compares the average of these distances across groups.

    Parameters
    ----------
    distmat : DistanceMatrix or OrdinationResults
        Distance matrix containing distances between objects (e.g., distances
        between samples of microbial communities) or result of pcoa on such a matrix.
    grouping : 1-D array_like or pandas.DataFrame
        Vector indicating the assignment of objects to groups. For example,
        these could be strings or integers denoting which group an object
        belongs to. If `grouping` is 1-D ``array_like``, it must be the same
        length and in the same order as the objects in `distmat`. If
        `grouping` is a ``DataFrame``, the column specified by `column` will be
        used as the grouping vector. The ``DataFrame`` must be indexed by the
        IDs in `distmat` (i.e., the row labels must be distance matrix
        IDs), but the order of IDs between `distmat` and the
        ``DataFrame`` need not be the same. All IDs in the distance matrix must
        be present in the ``DataFrame``. Extra IDs in the ``DataFrame`` are
        allowed (they are ignored in the calculations).
    column : str, optional
        Column name to use as the grouping vector if `grouping` is a
        ``DataFrame``. Must be provided if `grouping` is a ``DataFrame``.
        Cannot be provided if `grouping` is 1-D ``array_like``.
    test : {'centroid', 'median'}, optional
        Determines whether the analysis is done using centroid or spatial
        median (default). See Notes for details.
    permutations : int, optional
        Number of permutations to use when assessing statistical
        significance. Must be greater than or equal to zero. If zero,
        statistical significance calculations will be skipped and the p-value
        will be ``np.nan``.
    method : {'eigh', 'fsvd'}, optional
        Matrix decomposition method to use when ``distmat`` is a ``DistanceMatrix``.
        Options are 'eigh' (eigendecomposition, default) and 'fsvd' (fast singular
        value decomposition). See :func:`~skbio.stats.ordination.pcoa <pcoa>` for
        details.
    dimensions : int, optional
        Number of positive PCoA axes to retain with ``eigh`` (default 10), in
        addition to all negative axes needed for signed distances. Set to 0
        to use all axes, as in ``vegan::betadisper``. Passed to PCoA unchanged
        when using ``fsvd``.
    seed : int, Generator or RandomState, optional
        A user-provided random seed or random generator instance. See
        :func:`details <skbio.util.get_rng>`.

        .. versionadded:: 0.6.3

    warn_neg_eigval : bool or float, optional
        Raise a warning if any negative eigenvalue of large magnitude is generated
        during matrix decomposition. See :func:`skbio.stats.ordination.pcoa <pcoa>`
        for details.

        .. versionadded:: 0.6.3

    engine : {'cython', 'numba', 'fast'}, optional
        Compute engine for the permutation test. If None (default), use the global
        ``compute_engine`` setting. 'fast' selects Numba if installed, otherwise
        Cython. See :ref:`compute_engines` for details. With 'numba' and a
        GPU-resident distance matrix, the permutation loop runs on the device;
        see :ref:`gpu_computing`.

        .. versionadded:: 0.7.4

    Returns
    -------
    pandas.Series
        Results of the statistical test, including ``test statistic`` and ``p-value``.

    Raises
    ------
    TypeError
        If, when using the spatial median test, the pcoa ordination is not of
        type np.float32 or np.float64, the spatial median function will fail
        and the centroid test should be used instead
    TypeError
        If, when using the centroid test, the pcoa ordination is not of a
        numeric type.
    ValueError
        If the test is not centroid or median, or if method is not eigh or fsvd.
    TypeError
        If the distance matrix is not an instance of ``DistanceMatrix``.
    ValueError
        If there is only one group.
    ValueError
        If a list and a column name are both provided.
    ValueError
        If a list is provided for `grouping` and it's length does not match.
        the number of ids in distmat.
    ValueError
        If all of the values in the grouping vector are unique.
    KeyError
        If there are ids in grouping that are not in distmat.

    See Also
    --------
    permanova
    anosim

    Notes
    -----
    PERMDISP was originally introduced in [1]_. This method is also available as
    ``betadisper`` in the R package vegan [2]_.

    PERMDISP computes variances based on two types of tests, using either centroids or
    spatial medians, also commonly referred to as a geometric median. The spatial median
    is thought to yield a more robust test statistic, and this test is used by default.
    Spatial medians are computed using an iterative algorithm to find the optimally
    minimum point from all other points in a group while centroids are computed using a
    deterministic formula. As such the two different tests yield slightly different *F*
    statistics.

    **Performance**

    This function uses parallel computation for improved performance.
    See the :ref:`parallelization guide <parallelization>` for information on
    controlling the number of threads used.

    On a GPU-resident distance matrix with ``engine='numba'``, the permutation
    loop runs in a fused GPU kernel, on CuPy or PyTorch matrices and on both
    CUDA and ROCm devices. PCoA returns its coordinates to the host either way,
    so the kernel reads that smaller array rather than the matrix itself.
    Permutations are drawn on the host in the same order as the CPU engines, so
    the p-value matches; the F-statistic can differ in its last digits, because
    the kernel accumulates in a different order.

    The kernel falls back to the CPU Numba engine, with no change in behavior,
    when the backend has no usable Numba GPU module, when the ordination
    retains negative eigenvalue axes, or when the ordination retains more than
    1024 dimensions.

    With a distance-matrix input and ``method="eigh"``, negative PCoA axes
    are retained as a signed space: their squared distances are subtracted
    from squared distances on positive axes, following ``vegan::betadisper``.
    Full-space results require ``dimensions=0`` (or at least as many dimensions
    as samples); the default retains only the leading ten positive axes.
    An ``OrdinationResults`` input cannot recover axes already discarded by
    PCoA and therefore keeps the coordinates supplied by the caller.

    With ``dimensions=0``, the observed *F*-statistic matches ``vegan::betadisper``
    (up to floating-point variability for centroids and iterative solver tolerance
    for spatial medians). Permutation *p*-values can still differ because
    scikit-bio permutes group labels and recomputes centers, whereas
    ``vegan::permutest.betadisper`` permutes model residuals.

    References
    ----------
    .. [1] Anderson, M. J. (2006). Distance-based tests for homogeneity of multivariate
       dispersions. Biometrics, 62(1), 245-253.

    .. [2] http://cran.r-project.org/web/packages/vegan/index.html

    Examples
    --------
    >>> import pandas as pd
    >>> from skbio import DistanceMatrix
    >>> from skbio.stats.distance import permdisp

    Imagine sampling soil from four forest sites and four desert sites. How much
    do microbial communities vary from site to site within each habitat? This
    synthetic matrix contains distances between the sites' community profiles.

    >>> ids = ["f1", "f2", "f3", "f4", "d1", "d2", "d3", "d4"]
    >>> dm = DistanceMatrix([
    ...     [0.000, 0.042, 0.051, 0.024, 0.447, 0.333, 0.529, 0.406],
    ...     [0.042, 0.000, 0.037, 0.065, 0.414, 0.348, 0.535, 0.445],
    ...     [0.051, 0.037, 0.000, 0.062, 0.445, 0.380, 0.497, 0.454],
    ...     [0.024, 0.065, 0.062, 0.000, 0.471, 0.340, 0.515, 0.392],
    ...     [0.447, 0.414, 0.445, 0.471, 0.000, 0.447, 0.900, 0.723],
    ...     [0.333, 0.348, 0.380, 0.340, 0.447, 0.000, 0.847, 0.306],
    ...     [0.529, 0.535, 0.497, 0.515, 0.900, 0.847, 0.000, 0.767],
    ...     [0.406, 0.445, 0.454, 0.392, 0.723, 0.306, 0.767, 0.000],
    ... ], ids=ids)

    The metadata table contains habitat labels of the samples.

    >>> metadata = pd.DataFrame(
    ...     {"habitat": ["forest"] * 4 + ["desert"] * 4}, index=ids
    ... )

    Run PERMDISP to measure spread around the center of each group. The permutation
    *p*-value provides evidence that one group has more site-to-site variation.

    >>> result = permdisp(
    ...     dm, metadata, column="habitat", permutations=99, dimensions=0, seed=42
    ... )
    >>> result
    method name               PERMDISP
    test statistic name        F-value
    sample size                      8
    number of groups                 2
    test statistic            7.192201
    p-value                       0.02
    number of permutations          99
    Name: PERMDISP results, dtype: object

    For a descriptive comparison, one may calculate the pairwise distances within each
    group in the original matrix. The result shows that microbial communities in forest
    plots are more similar to each other (smaller mean distance) than in desert plots.

    >>> for habitat, samples in metadata.groupby("habitat").groups.items():
    ...     dists = dm.filter(samples).condensed_form()
    ...     print(f"{habitat}: {dists.mean():.3f}")
    desert: 0.665
    forest: 0.047

    One may also consider using :func:`permanova` to or :func:`anosim` test whether the
    habitats differ in typical community composition.

    """
    if test not in ("centroid", "median"):
        raise ValueError("Test must be centroid or median.")

    # A non-NumPy (e.g. GPU-resident) buffer lets the permutation loop below run
    # on the device.
    device_buf = None
    axis_signs = None
    if isinstance(distmat, OrdinationResults):
        ordination = distmat
        ids = ordination.samples.axes[0].to_list()
        sample_size = len(ids)
    elif isinstance(distmat, DistanceMatrix):
        if method not in ("eigh", "fsvd"):
            raise ValueError("Method must be eigh or fsvd.")
        # The `dimensions` argument is passed through to pcoa unchanged.
        # Since #2285 the eigh path in pcoa honors `dimensions` and can
        # yield substantial speedups on large distance matrices; the
        # previous code here forced `dimensions=0`, which both discarded
        # that speedup and tripped pcoa's "EIGH: since no value for
        # dimensions..." RuntimeWarning on every call (#2430). Users who
        # deliberately pass `dimensions=0` will still see that warning,
        # as intended.

        ids = distmat.ids
        sample_size = distmat.shape[0]
        if not _aac.is_numpy_array(distmat.data):
            device_buf = distmat.data

        pcoa_dimensions = (
            min(dimensions, sample_size)
            if isinstance(dimensions, Integral) and dimensions > 0
            else dimensions
        )

        if method == "eigh":
            sample_data, axis_signs = _pcoa_signed(
                distmat, pcoa_dimensions, warn_neg_eigval
            )
            ordination = None
        else:
            ordination = pcoa(
                distmat,
                method=method,
                dimensions=pcoa_dimensions,
                seed=seed,
                warn_neg_eigval=warn_neg_eigval,
            )
    else:
        raise TypeError("Input must be a DistanceMatrix or OrdinationResults.")

    if ordination is not None:
        sample_data = ordination.samples.to_numpy(copy=False)

    num_groups, grouping = _preprocess_input_sng(ids, sample_size, grouping, column)

    engine = _resolve_engine(
        engine,
        ("cython", "numba"),
        fast="numba" if NUMBA_AVAILABLE else "cython",
    )

    # The Numba engine batches the permutation loop, for both center
    # definitions. On a device-resident matrix it runs that loop on the GPU;
    # pcoa has already brought the much smaller ordination coordinates across,
    # which is the one crossing this path cannot avoid.
    signed = axis_signs is not None and np.any(axis_signs < 0)

    if engine == "numba":
        result = None
        if device_buf is not None and not signed:
            attempt_seed = _GpuAttemptSeed(seed)
            result = _try_permdisp_gpu(
                device_buf,
                sample_data,
                grouping,
                num_groups,
                permutations,
                attempt_seed,
                test,
            )
            if result is None:
                seed = attempt_seed.for_fallback()
        if result is None:
            result = _run_permdisp_numba(
                sample_data,
                grouping,
                num_groups,
                permutations,
                seed,
                test,
                axis_signs,
            )
        stat, p_value = result
    else:
        if axis_signs is None or np.all(axis_signs > 0):
            test_stat_function = partial(_compute_groups, sample_data, test)
        else:
            test_stat_function = partial(
                _compute_groups_signed, sample_data, axis_signs, test
            )

        stat, p_value = _run_monte_carlo_stats(
            test_stat_function, grouping, permutations, seed
        )

    return _build_results(
        "PERMDISP", "F-value", sample_size, num_groups, stat, p_value, permutations
    )


def _check_permdisp_inputs(sample_data, permutations, test):
    """Reject the inputs every engine rejects, before one of them is picked.

    Reject exactly what the Cython path rejects, so that engine= selects an
    implementation without changing which inputs are legal. The median test
    reaches geomedian_axis_one, which is fused over float32 and float64 and
    raises on anything else. The centroid test never reaches that kernel and is
    computed with numpy, which handles any numeric dtype but not object, string
    or datetime64 arrays.
    """
    if permutations < 0:
        raise ValueError(
            "Number of permutations must be greater than or equal to zero."
        )

    dtype = np.asarray(sample_data).dtype
    if test == "median":
        if dtype not in (np.float32, np.float64):
            raise TypeError(
                "Ordination coordinates must be of type np.float32 or np.float64."
            )
    elif not (np.issubdtype(dtype, np.number) or dtype == np.bool_):
        raise TypeError("Ordination coordinates must be of a numeric type.")


def _try_permdisp_gpu(buf, sample_data, codes, num_groups, permutations, seed, test):
    """Observed statistic and p-value via the GPU kernel, or None if unavailable.

    ``buf`` is the caller's device-resident distance matrix buffer. Its contents
    are not read here; it only names the device and the array library, and it is
    what gets flagged if the kernel turns out not to run on this stack.
    """
    _check_permdisp_inputs(sample_data, permutations, test)

    # The kernel's dimension limit is a property of this call, not the machine,
    # so an ordination that is too wide declines quietly here. Routing it through
    # the failure path below would blame the backend and disable it for calls
    # that would have worked.
    if not _kernel_supports_shape(sample_data.shape[1]):
        return None

    gpu = _numba_gpu_module_for(buf)
    if gpu is None:
        return None
    runner = (
        _run_permdisp_centroid_gpu if test == "centroid" else _run_permdisp_median_gpu
    )

    attempt_seed = seed if isinstance(seed, _GpuAttemptSeed) else _GpuAttemptSeed(seed)
    try:
        with attempt_seed.attempt():
            return runner(
                gpu, sample_data, codes, num_groups, permutations, attempt_seed
            )
    except Exception:
        # The fused kernel could not be compiled or launched here. Flag the
        # backend so later calls go straight to the host, and take that now.
        _mark_gpu_unavailable(buf)
        return None


def _run_permdisp_numba(
    sample_data, grouping, num_groups, permutations, seed, test, axis_signs=None
):
    """Observed statistic and p-value via the Numba engine.

    Draws the permutations on the host in the same order as
    :func:`._base._run_monte_carlo_stats` (observed grouping first, then one
    ``rng.permutation`` per replicate) so the two engines see the same groupings
    in the same order, then evaluates them in one batched kernel call per chunk.
    """
    _check_permdisp_inputs(sample_data, permutations, test)

    # The kernels accumulate in float64 whatever comes in, for the same reason
    # as #2509. Cython computes in the input dtype instead, so the engines
    # differ by that dtype's precision on a float32 or float16 ordination.
    # Integers agree, since numpy's mean promotes them to float64 anyway.
    samples = np.ascontiguousarray(sample_data, dtype=np.float64)
    codes = np.ascontiguousarray(grouping, dtype=np.int32)
    sample_size = codes.shape[0]

    signed = axis_signs is not None and np.any(axis_signs < 0)
    signs = axis_signs if signed else np.ones(samples.shape[1], np.float64)
    if test == "centroid":
        batch = _permdisp_perm_stats_centroid_nb
    else:
        batch = _permdisp_perm_stats_median_nb

    rng = get_rng(seed)
    n_total = permutations + 1
    stats = np.empty(n_total, np.float64)

    # Each permutation is only O(n * d) work with d the retained dimensions (10
    # by default), so the parallel axis is the permutation itself rather than
    # anything inside a single statistic. Groupings are generated in fixed-size
    # chunks so peak memory stays at (CHUNK x n) instead of growing with the
    # permutation count; unlike the permanova row-tile kernel, here the chunk is
    # the amount of parallel work per kernel call, so it scales with the thread
    # count to keep every worker busy.
    CHUNK = _PERM_CHUNK_PER_THREAD * get_num_threads()
    width = min(CHUNK, n_total)
    # Permutation-major buffer, allocated once and reused across chunks;
    # rng.permutation fills a row, so the writes are sequential.
    buf = np.empty((width, sample_size), dtype=np.int32)
    for start in range(0, n_total, CHUNK):
        end = min(start + CHUNK, n_total)
        for i in range(start, end):
            if i == 0:
                buf[0] = codes
            else:
                buf[i - start] = rng.permutation(codes)
        stats[start:end] = batch(samples, signs, buf[: end - start], num_groups)

    stat = float(stats[0])
    if permutations == 0:
        return stat, np.nan
    p_value = (1.0 + np.sum(stats[1:] >= stats[0])) / (1.0 + permutations)
    return stat, p_value


def _compute_groups(samples, test_type, grouping):
    data = np.asarray(samples)
    groups = []

    grouping_array = np.asarray(grouping)
    for group_id in np.unique(grouping_array):
        group_data = data[grouping_array == group_id]

        if test_type == "centroid":
            center = group_data.mean(axis=0)
        else:  # median
            center = np.asarray(geomedian_axis_one(group_data.T))

        # Distances from each sample in this group to the group center.
        groups.append(np.linalg.norm(group_data - center, axis=1))

    stat, _ = f_oneway(*groups)
    return float(np.ravel(stat)[0])


def _compute_groups_signed(samples, signs, test_type, grouping):
    """Compute PERMDISP in the signed space of a non-Euclidean distance."""
    data = np.asarray(samples)
    positive = signs > 0
    groups = []
    grouping_array = np.asarray(grouping)
    for group_id in np.unique(grouping_array):
        group_data = data[grouping_array == group_id]
        if test_type == "centroid":
            center_positive = group_data[:, positive].mean(axis=0)
            center_negative = group_data[:, ~positive].mean(axis=0)
        else:
            center_positive = np.asarray(geomedian_axis_one(group_data[:, positive].T))
            center_negative = np.asarray(geomedian_axis_one(group_data[:, ~positive].T))

        positive_squared = np.sum(
            (group_data[:, positive] - center_positive) ** 2, axis=1
        )
        negative_squared = np.sum(
            (group_data[:, ~positive] - center_negative) ** 2, axis=1
        )
        groups.append(np.sqrt(np.maximum(0.0, positive_squared - negative_squared)))

    stat, _ = f_oneway(*groups)
    return float(np.ravel(stat)[0])
