# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import warnings

import numpy as np
import array_api_compat as _aac

from skbio._config import _resolve_engine
from skbio.stats.distance._gpu import (
    _TPB,
    _get_kernel,
    _mark_gpu_unavailable,
    _numba_gpu_module_for,
)
from skbio.tree import TreeNode
from skbio.util._array import _get_backend_name, copy_array, ingest_array
from skbio.util._decorator import array_api_doc, params_aliased
from skbio.util._warning import _warn_deprecated
from ._c_nj import (
    _get_num_threads,
    nj_minq_cy,
    nj_minq_cy_p,
    nj_reduce_cy,
)
from ._utils import _validate_dm

try:
    from numba import njit, prange, get_num_threads as _nb_get_num_threads

    NUMBA_AVAILABLE = True
except ImportError:
    NUMBA_AVAILABLE = False

# Minimum number of active clusters for the parallel Q-minimum kernel to pay
# off over the serial one; the default value of the hidden `parallel` parameter
# of nj and bionj. Measured on mirrored-row OpenMP scans across 2 to 32
# threads: at 256 active clusters every tested thread count beats serial, while
# below 256 OpenMP fork/join overhead can outweigh the parallel savings on
# multi-core systems.
_PARALLEL_MIN_N = 256

# Mutable array-API backends supported by nj and bionj.
# Immutable/lazy backends (e.g., JAX, Dask) are excluded because NJ/BioNJ
# relies on O(N) sequential in-place matrix reductions.
_ARRAY_API_BACKENDS = ("numpy", "torch", "cupy")

# (backend_name, elem_dtype) -> (minq_scan, join_and_reduce) compiled kernels.
_nj_gpu_kernels = {}


if NUMBA_AVAILABLE:

    @njit
    def _nj_minq_nb(dm, sums):
        """Serial Numba Q-minimum kernel matching ``nj_minq_cy``."""
        n = dm.shape[0]
        n_2 = dm.dtype.type(n - 2)
        min_q = dm.dtype.type(np.inf)
        min_i = 0
        min_j = 1
        for i in range(n - 1):
            min_q_plus = min_q + sums[i]
            for j in range(i + 1, n):
                q_plus = dm[i, j] * n_2 - sums[j]
                if q_plus < min_q_plus:
                    min_q_plus = q_plus
                    min_q = q_plus - sums[i]
                    min_i = i
                    min_j = j
        return min_i, min_j

    @njit(inline="always")
    def _row_min_nb(dm, sums, i, n_2, inf, vals, jidx):
        """Scan upper-triangle row ``i`` and slot its first minimum."""
        n = dm.shape[0]
        min_v = inf
        vals[i] = inf
        jidx[i] = i + 1
        for j in range(i + 1, n):
            q_plus = dm[i, j] * n_2 - sums[j]
            if q_plus < min_v:
                min_v = q_plus
                vals[i] = q_plus
                jidx[i] = j

    @njit(parallel=True)
    def _nj_minq_nb_p(dm, sums, vals, jidx):
        """Parallel mirrored-row Numba Q-minimum kernel matching ``nj_minq_cy_p``."""
        n = dm.shape[0]
        n_2 = dm.dtype.type(n - 2)
        inf = dm.dtype.type(np.inf)
        for g in prange(n // 2):
            _row_min_nb(dm, sums, g, n_2, inf, vals, jidx)
            i2 = n - 2 - g
            if i2 != g:
                _row_min_nb(dm, sums, i2, n_2, inf, vals, jidx)

        min_q = inf
        min_i = 0
        min_j = 1
        for i in range(n - 1):
            min_q_plus = min_q + sums[i]
            if vals[i] < min_q_plus:
                min_q = vals[i] - sums[i]
                min_i = i
                min_j = jidx[i]
        return min_i, min_j

    @njit(inline="always")
    def _reduce_row_nb(mat, sums, i, j, lam_, mu_, c_, is_nj):
        """Contiguous row update and diagonal reset for NJ/BioNJ reduction."""
        n = mat.shape[0]
        half = mat.dtype.type(0.5)
        zero = mat.dtype.type(0.0)
        if is_nj:
            for k in range(n):
                avg = (mat[i, k] + mat[j, k]) * half
                sums[k] = (sums[k] - avg) - c_
                mat[i, k] = avg - c_
        else:
            for k in range(n):
                a = mat[i, k]
                b = mat[j, k]
                val = (a * lam_ + b * mu_) - c_
                sums[k] = ((sums[k] - a) - b) + val
                mat[i, k] = val
        mat[i, i] = zero

    @njit
    def _nj_reduce_nb(mat, sums, i, j, lam, mu, c, is_nj):
        """Serial Numba matrix reduction matching ``nj_reduce_cy``."""
        n = mat.shape[0]
        n_1 = n - 1
        zero = mat.dtype.type(0.0)
        _reduce_row_nb(
            mat, sums, i, j,
            mat.dtype.type(lam), mat.dtype.type(mu), mat.dtype.type(c), is_nj,
        )
        for k in range(n):
            mat[k, i] = mat[i, k]
        if j != n_1:
            for k in range(n_1):
                mat[j, k] = mat[n_1, k]
            mat[j, j] = zero
            for k in range(n_1):
                mat[k, j] = mat[j, k]
            sums[j] = sums[n_1]
        s_i = zero
        for k in range(n_1):
            s_i += mat[i, k]
        sums[i] = s_i

    @njit(parallel=True)
    def _nj_reduce_nb_p(mat, sums, i, j, lam, mu, c, is_nj):
        """Parallel Numba matrix reduction matching ``nj_reduce_cy``."""
        n = mat.shape[0]
        n_1 = n - 1
        zero = mat.dtype.type(0.0)
        _reduce_row_nb(
            mat, sums, i, j,
            mat.dtype.type(lam), mat.dtype.type(mu), mat.dtype.type(c), is_nj,
        )
        for k in prange(n):
            mat[k, i] = mat[i, k]
        if j != n_1:
            for k in range(n_1):
                mat[j, k] = mat[n_1, k]
            mat[j, j] = zero
            for k in prange(n_1):
                mat[k, j] = mat[j, k]
            sums[j] = sums[n_1]
        s_i = zero
        for k in range(n_1):
            s_i += mat[i, k]
        sums[i] = s_i


def _resolve_nj_engine(engine, gpu_resident=False):
    """Resolve the compute engine for NJ/BioNJ."""
    if gpu_resident:
        fast = "numba" if NUMBA_AVAILABLE else "cython"
    else:
        # Prefer multithreaded OpenMP Cython when available; otherwise fall back
        # to Numba if installed, else serial Cython.
        fast = "cython" if _get_num_threads() > 1 or not NUMBA_AVAILABLE else "numba"
    return _resolve_engine(engine, ("cython", "numba"), fast=fast)


@params_aliased([("neg_as_zero", "disallow_negative_branch_length", "0.6.3", True)])
@array_api_doc(backends=["numpy", "torch", "cupy"])
def nj(
    dm,
    neg_as_zero=True,
    result_constructor=None,
    inplace=False,
    engine=None,
    **kwargs,
):
    r"""Perform neighbor joining (NJ) for phylogenetic reconstruction.

    Parameters
    ----------
    dm : DistanceMatrix
        Input distance matrix containing pairwise distances among taxa.
    neg_as_zero : bool, optional
        If True (default), convert negative branch lengths into zeros.
    result_constructor : function, optional
        Function to apply to construct the result object. This must take a
        newick-formatted string as input. Deprecated and to be removed in a
        future release.

        .. deprecated:: 0.6.3

    inplace : bool, optional
        If True, the input distance matrix will be manipulated in-place to reduce
        memory consumption, at the cost of losing the original data. If ``dm`` is
        stored in condensed form or has a non-contiguous memory layout that
        cannot be viewed as row-contiguous, a contiguous working copy is created
        and the caller's buffer is not modified. Default is False.

        .. versionadded:: 0.6.3

    engine : {'cython', 'numba', 'fast'}, optional
        Compute engine for agglomeration (minimum-Q search and matrix reduction).
        If None (default), use the global ``compute_engine`` setting (default
        ``'cython'``). On NumPy-backed and CPU-resident PyTorch matrices,
        ``'fast'`` selects Cython when OpenMP multithreading is available,
        otherwise Numba if installed, otherwise Cython. On GPU-resident PyTorch
        or CuPy matrices, ``'numba'`` (and ``'fast'`` when Numba GPU support is
        installed) runs fused CUDA/HIP kernels on the device without allocating a
        full Q-matrix, falling back to the array-API path when unavailable;
        ``'cython'`` uses the array-API path directly on the input device. See
        :ref:`compute_engines` for details.

        .. versionadded:: 0.7.5

    Returns
    -------
    TreeNode
        Reconstructed phylogenetic tree.

        .. versionchanged:: 0.6.3
            The NJ algorithm has been optimized. The output may be slightly different
            from the previous version in root placement, node ordering, and the numeric
            precision of branch lengths. However, the overall tree topology and branch
            lengths should remain the same.

        .. versionchanged:: 0.7.5
            The minimum-Q search and active-matrix reduction are parallelized using
            OpenMP (or Numba when ``engine='numba'``) where available, with results
            identical to the serial computation. The hidden ``parallel`` parameter
            controls when parallelization is used. Added ``engine`` selection,
            PyTorch and CuPy array-API support, and fused Numba CUDA/HIP GPU kernels.

    Raises
    ------
    ValueError
        If ``dm`` has fewer than three taxa, or if ``engine`` is invalid.
    TypeError
        If ``dm`` uses an unsupported array backend (only NumPy, PyTorch, and
        CuPy are supported).
    ImportError
        If ``engine='numba'`` is requested when Numba is not installed.

    See Also
    --------
    bionj
    bme
    upgma
    TreeNode.root_at_midpoint

    Notes
    -----
    Neighbor joining (NJ) was initially described by Saitou and Nei (1987) [1]_. It is
    a simple and efficient agglomerative clustering method that builds a phylogenetic
    tree based on a distance matrix.

    This function implements the canonical NJ method. The algorithm has been optimized
    to improve efficiency, but no heuristic was involved to further accelerate it at
    the cost of accuracy. Therefore, one is guaranteed to obtain the exact canonical
    NJ tree. The algorithm is *O*\(*n*:sup:`3`) in time and *O*\(*n*:sup:`2`) in
    space.

    NJ generates an **unrooted** tree with varying tip heights. This contrasts UPGMA
    (:func:`upgma`), which always produces ultrametric trees. One may subsequently use
    choice of strategies such as midpoint rooting (:meth:`~TreeNode.root_at_midpoint`)
    or outgroup rooting (:meth:`~TreeNode.root_by_outgroup`) to convert the result into
    a rooted tree.

    NJ is most accurate when distances are **additive** -- the distance between two
    taxa in the matrix equals to the sum of branch lengths connecting them in the tree.
    When this assumption is violated, which is common in real studies, negative branch
    lengths may be produced, challenging interpretation and subsequent analyses. To
    address this issue, this function converts negative branch lengths into zeros by
    default, but this behavior can be disabled by setting ``neg_as_zero`` to False.

    Gascuel and Steel (2006) provide a detailed overview of neighbor joining in terms
    of its biological relevance and limitations [2]_. They proved that NJ is a greedy
    heuristic to the balanced minimum evolution (BME) problem. An alternative heuristic
    solution to this problem is provided by :func:`bme`.

    **Parallelization**

    This function utilizes parallelization to improve efficiency. By default, it
    parallelizes the minimum-Q search and matrix reduction when the number of
    remaining clusters is at least 256, an empirically determined threshold that
    can be modified by setting the hidden parameter ``parallel`` (e.g.,
    ``parallel=1000``). Setting it to ``True`` always enables parallelization
    regardless of problem size. Setting it to ``False`` disables parallelization
    completely. For the Cython engine, parallelization requires scikit-bio to be
    built with OpenMP and more than one thread to be available (controlled via
    ``OMP_NUM_THREADS``); for the Numba engine, thread count is controlled via
    ``NUMBA_NUM_THREADS``. When only one thread is available, the computation
    silently runs serially with the identical result.
    See also `this section <https://scikit.bio/install.html#parallelization>`_ on
    how to specify the number of threads to use for parallelization.

    The example presented here is derived from the Wikipedia page on neighbor joining
    [3]_.

    References
    ----------
    .. [1] Saitou, N., & Nei, M. (1987). The neighbor-joining method: a new method for
       reconstructing phylogenetic trees. Mol Biol Evol, 4(4), 406-425.

    .. [2] Gascuel, O., & Steel, M. (2006). Neighbor-joining revealed. Mol Biol Evol,
       23(11), 1997-2000.

    .. [3] http://en.wikipedia.org/wiki/Neighbour_joining

    Examples
    --------
    Define a new distance matrix object describing the distances between five
    taxa: a, b, c, d, and e.

    >>> from skbio import DistanceMatrix
    >>> from skbio.tree import nj

    >>> data = [[0,  5,  9,  9,  8],
    ...         [5,  0, 10, 10,  9],
    ...         [9, 10,  0,  8,  7],
    ...         [9, 10,  8,  0,  3],
    ...         [8,  9,  7,  3,  0]]
    >>> ids = list('abcde')
    >>> dm = DistanceMatrix(data, ids)

    Construct the neighbor joining tree representing the relationship between
    those taxa. This is returned as a TreeNode object.

    >>> tree = nj(dm)
    >>> print(tree.ascii_art())
                                  /-a
                        /--------|
              /--------|          \-b
             |         |
             |          \-c
    ---------|
             |--e
             |
              \-d

    """
    if result_constructor is not None:
        msg = (
            "`result_constructor` is deprecated and will be removed in a future "
            "release."
        )
        _warn_deprecated(nj, "0.6.3", msg)

    lm, taxa = _dispatch_agglomerate(
        dm, inplace=inplace, engine=engine, bionj=False, **kwargs
    )

    tree = _tree_from_linkmat(lm, taxa, rooted=False, neg_as_zero=neg_as_zero)
    if result_constructor is not None:
        tree = result_constructor(str(tree))
    return tree


@array_api_doc(backends=["numpy", "torch", "cupy"])
def bionj(dm, neg_as_zero=True, inplace=False, engine=None, **kwargs):
    r"""Perform BioNJ for phylogenetic reconstruction.

    .. versionadded:: 0.7.5

    Parameters
    ----------
    dm : DistanceMatrix
        Input distance matrix containing pairwise distances among taxa.
    neg_as_zero : bool, optional
        If True (default), convert negative branch lengths into zeros.
    inplace : bool, optional
        If True, the input distance matrix will be manipulated in-place to reduce
        memory consumption, at the cost of losing the original data. If ``dm`` is
        stored in condensed form or has a non-contiguous memory layout that
        cannot be viewed as row-contiguous, a contiguous working copy is created
        and the caller's buffer is not modified. The variance matrix used by the
        algorithm is always a separate workspace. Default is False.
    engine : {'cython', 'numba', 'fast'}, optional
        Compute engine for agglomeration (minimum-Q search and matrix reduction).
        If None (default), use the global ``compute_engine`` setting (default
        ``'cython'``). On NumPy-backed and CPU-resident PyTorch matrices,
        ``'fast'`` selects Cython when OpenMP multithreading is available,
        otherwise Numba if installed, otherwise Cython. On GPU-resident PyTorch
        or CuPy matrices, ``'numba'`` (and ``'fast'`` when Numba GPU support is
        installed) runs fused CUDA/HIP kernels on the device without allocating a
        full Q-matrix, falling back to the array-API path when unavailable;
        ``'cython'`` uses the array-API path directly on the input device. See
        :ref:`compute_engines` for details.

    Returns
    -------
    TreeNode
        Reconstructed phylogenetic tree.

    Raises
    ------
    ValueError
        If ``dm`` has fewer than three taxa, or if ``engine`` is invalid.
    TypeError
        If ``dm`` uses an unsupported array backend (only NumPy, PyTorch, and
        CuPy are supported).
    ImportError
        If ``engine='numba'`` is requested when Numba is not installed.

    See Also
    --------
    nj
    bme
    upgma
    TreeNode.root_at_midpoint

    Notes
    -----
    BioNJ [1]_ is a variant of neighbor joining (:func:`nj`) that accounts for the
    expected variance of evolutionary distance estimates. Both methods select the pair
    of clusters to join by minimizing the same Q criterion. They differ in how the
    distance matrix is reduced after a join: NJ averages the distances of the two
    joined clusters, while BioNJ takes a weighted average whose weighting factor is
    chosen to minimize the variance of the new cluster's distances, thereby
    down-weighting less reliable estimates.

    Under the simple variance model of [1]_, the variance of a distance estimate is
    proportional to the distance itself, so the distance matrix doubles as the
    initial variance matrix. On **additive** distances the two methods return the
    same tree, but on noisy, non-additive data the variance weighting can change
    the topology, often for the better [1]_.

    This function is *O*\ (*n*:sup:`3`) in time and *O*\ (*n*:sup:`2`) in space,
    like NJ, but with one additional variance matrix.

    BioNJ generates an unrooted tree with varying tip heights, and may produce
    negative branch lengths on non-additive data; see the notes of :func:`nj` for
    handling unrooted trees and negative branch lengths.

    **Parallelization**

    This function utilizes parallelization in the same way as :func:`nj`, with the
    same hidden ``parallel`` parameter and default threshold.

    References
    ----------
    .. [1] Gascuel, O. (1997). BIONJ: an improved version of the NJ algorithm based
       on a simple model of sequence data. Mol Biol Evol, 14(7), 685-695.

    Examples
    --------
    Define a new distance matrix object describing the distances between five
    taxa: a, b, c, d, and e.

    >>> from skbio import DistanceMatrix
    >>> from skbio.tree import bionj

    >>> data = [[0,  5,  9,  9,  8],
    ...         [5,  0, 10, 10,  9],
    ...         [9, 10,  0,  8,  7],
    ...         [9, 10,  8,  0,  3],
    ...         [8,  9,  7,  3,  0]]
    >>> ids = list('abcde')
    >>> dm = DistanceMatrix(data, ids)

    Construct the BioNJ tree representing the relationship between those taxa.
    This is returned as a TreeNode object.

    >>> tree = bionj(dm)
    >>> print(tree.ascii_art())
                                  /-a
                        /--------|
              /--------|          \-b
             |         |
             |          \-c
    ---------|
             |--e
             |
              \-d

    """
    lm, taxa = _dispatch_agglomerate(
        dm, inplace=inplace, engine=engine, bionj=True, **kwargs
    )

    tree = _tree_from_linkmat(lm, taxa, rooted=False, neg_as_zero=neg_as_zero)
    return tree


def _nj_minq_xp(xp, dm_, sums_, mask_ge, qbuf):
    """Find the Q-matrix minimum via Array API operations on a scratch buffer."""
    n = dm_.shape[0]
    q_ = xp.reshape(qbuf[: n * n], (n, n))
    # Compute Q(i, j) = (n - 2) d(i, j) - s_i - s_j in-place in the
    # preallocated scratch buffer, then mask lower triangle and diagonal via
    # xp.where (avoids CuPy's slower boolean-mask scatter).
    q_[:] = dm_
    q_ *= n - 2
    q_ -= sums_[:, None]
    q_ -= sums_[None, :]
    q_masked = xp.where(mask_ge[:n, :n], xp.inf, q_)
    flat = int(xp.argmin(xp.reshape(q_masked, (-1,))))
    return divmod(flat, n)


class _GpuSetupError(Exception):
    """Internal sentinel for GPU init/compile failures before ``dm`` is mutated."""


def _dispatch_agglomerate(dm, inplace, engine, bionj, parallel=_PARALLEL_MIN_N):
    """Resolve engine, prepare working matrix, and dispatch NJ/BioNJ."""
    dev = getattr(dm.data, "device", None)
    gpu_resident = dev is not None and str(dev) != "cpu"
    engine = _resolve_nj_engine(engine, gpu_resident=gpu_resident)
    xp, dm_, taxa = _prepare_dm(dm, inplace)

    if gpu_resident and engine == "numba":
        gpu = _numba_gpu_module_for(dm_)
        if gpu is not None and _gpu_device_matches(gpu, dm_):
            try:
                return _agglomerate_gpu(gpu, dm_, bionj=bionj, xp=xp), taxa
            except _GpuSetupError:
                _mark_gpu_unavailable(dm_)

    return (
        _agglomerate(dm_, parallel=parallel, bionj=bionj, engine=engine, xp=xp),
        taxa,
    )


def _prepare_dm(dm, inplace):
    r"""Validate a distance matrix and prepare working data for tree building.

    Parameters
    ----------
    dm : DistanceMatrix
        Input distance matrix.
    inplace : bool
        Whether the working data may be the caller's own buffer.

    Returns
    -------
    (module, array, list of str)
        The array namespace (``numpy`` for NumPy and CPU PyTorch views, else
        the backend namespace), the working data (the caller's buffer if
        ``inplace`` is True, otherwise an independent copy on the same device),
        and the taxon names in matrix order.

    Notes
    -----
    A condensed distance matrix is expanded into a new redundant-form matrix
    on its own device, so the working data is always square; with ``inplace``,
    only the expanded copy may be mutated, never the caller's condensed buffer.

    CPU-resident PyTorch tensors are exposed as zero-copy writable NumPy views
    (when ``inplace=True`` and row-contiguous) or C-contiguous NumPy copies
    (when ``inplace=False``), so they run on the compiled Cython/Numba CPU
    kernels instead of the slower array-API Q-matrix path.

    """
    _validate_dm(dm)
    taxa = list(dm.ids)

    xp, dm_ = ingest_array(dm.data)
    backend = _get_backend_name(xp)
    if backend not in _ARRAY_API_BACKENDS:
        raise TypeError(
            f"Array backend '{backend}' is not supported; supported "
            "backends are NumPy, PyTorch, and CuPy. Convert to a NumPy "
            "array first (e.g., DistanceMatrix(np.asarray(dm.data), dm.ids))."
        )
    if backend == "numpy":
        xp = np

    if dm._flags["CONDENSED"]:
        dm_ = dm.redundant_form()
        inplace = True

    if backend == "torch" and dm_.device.type == "cpu":
        if not inplace:
            dm_ = dm_.detach().numpy().copy(order="C")
            xp = np
        else:
            view = dm_.numpy()
            if view.flags.writeable:
                if (
                    view.strides[-1] != view.itemsize
                    and view.strides[0] == view.itemsize
                ):
                    view = view.T
                if view.strides[-1] == view.itemsize:
                    dm_ = view
                    xp = np
    elif not inplace:
        dm_ = dm_.detach().clone() if backend == "torch" else copy_array(dm_)
    elif backend == "numpy" and dm_.strides[-1] != dm_.itemsize:
        # Compiled Cython kernels require unit column stride; a Fortran-order
        # symmetric matrix can be transposed zero-copy, while arbitrary
        # double-strided views fall back to a contiguous copy.
        if dm_.strides[0] == dm_.itemsize:
            dm_ = dm_.T
        else:
            dm_ = np.ascontiguousarray(dm_)

    return xp, dm_, taxa


def _agglomerate(dm, parallel=_PARALLEL_MIN_N, bionj=False, engine="cython", xp=None):
    r"""Shared agglomeration driver for the NJ family of algorithms.

    Parameters
    ----------
    dm : (N, N) ndarray or array
        Distance matrix. Manipulated in place.
    parallel : bool or int, optional
        Control the parallel minimum-Q search: an integer is the number of
        active clusters beyond which the parallel kernel is used (4 means
        always, as the agglomeration loop starts at four clusters), ``True``
        means always, and a falsy value disables parallelization. The
        setting is honored only when more than one thread is available for
        the active CPU engine; ignored on the array-API fallback path.
    bionj : bool, optional
        If False (default), perform canonical NJ reduction. If True, maintain
        the Gascuel (1997) variance matrix and perform BioNJ reduction.
    engine : {'cython', 'numba'}, optional
        Resolved compute engine for the minimum-Q search on NumPy/CPU inputs.
    xp : module, optional
        Pre-resolved array namespace (``numpy`` for CPU Cython/Numba paths).
        If None, inferred from ``dm``.

    Returns
    -------
    ndarray of shape (N - 1, 4)
        Linkage matrix representing the tree.

    Notes
    -----
    This driver holds everything the NJ-family methods share: the iterative
    minimum-Q pair selection (dispatching between the Cython, CPU Numba, and
    Array API kernels), the branch lengths computed from the pre-merge
    distances and row sums, the linkage and cluster-index bookkeeping, and
    the final-three-taxon construction. For NumPy (and zero-copy CPU PyTorch)
    inputs it allocates only *O*\ (*N*) scratch arrays (plus one
    *O*\ (*N*\ :sup:`2`) variance matrix for BioNJ). For non-NumPy array-API
    inputs (e.g., GPU fallback), it stays on the input's device using a
    preallocated ``(N * N,)`` Q-matrix scratch buffer, an ``(N, N)`` boolean
    mask, and a per-step masked Q-array from ``xp.where`` (~4x input matrix
    memory for NJ and ~5x for BioNJ when ``inplace=False``).

    """
    if xp is None:
        xp = np if _aac.is_numpy_array(dm) else ingest_array(dm)[0]
    is_np = xp is np

    if is_np:
        if engine == "numba":
            minq_ser, minq_par = _nj_minq_nb, _nj_minq_nb_p
            nthreads = _nb_get_num_threads()
        else:
            minq_ser, minq_par = nj_minq_cy, nj_minq_cy_p
            nthreads = _get_num_threads()
    else:
        dev = getattr(dm, "device", None)

    N = n = dm.shape[0]  # dimension
    idxs = np.arange(N)  # cluster indices
    lm = np.empty((N - 1, 4), dtype=dm.dtype if is_np else np.float64)

    if N > 3:
        sums = xp.sum(dm, axis=0)  # distance sums
        if bionj:
            # Estimated variances of the distances between clusters. Under the
            # simple model of Gascuel (1997), the variance of a distance
            # estimate is proportional to the distance itself. The
            # proportionality constant cancels out of the weighting factor, so
            # dm doubles as the initial variance matrix (kept in an independent
            # workspace).
            var = copy_array(dm)
            vsums = copy_array(sums)

        if is_np:
            # Determine the parallelization plan: when more than one thread is
            # available for the selected engine, the parallel Q-minimum kernel
            # is used once the active dimension reaches `parallel` clusters
            # (4 means always, as the agglomeration loop starts at four). A
            # falsy `parallel` disables parallelization entirely.
            if nthreads > 1 and parallel:
                par_n = max(4, parallel)
                if par_n <= N:
                    qmin = np.empty(N, dtype=dm.dtype)
                    qarg = np.empty(N, dtype=np.intp)
            else:
                par_n = N + 1  # above any active dimension: never parallel
        else:
            idx_all = xp.arange(N, device=dev)
            mask_ge = idx_all[:, None] >= idx_all[None, :]
            qbuf = xp.empty((N * N,), dtype=dm.dtype, device=dev)

    # Iteratively merge taxa until there are three left.
    while n > 3:
        # Create memory views of currently relevant array areas.
        dm_ = dm[:n, :n]
        sums_ = sums[:n]
        idxs_ = idxs[:n]

        # Find the minimum value of the Q-matrix and return its position (i, j).
        #   Q(i, j) = (n - 2) d(i, j) - \sum d(i) - \sum d(j)
        if not is_np:
            i, j = _nj_minq_xp(xp, dm_, sums_, mask_ge, qbuf)
        elif n >= par_n:
            i, j = minq_par(dm_, sums_, qmin, qarg)
        else:
            i, j = minq_ser(dm_, sums_)

        # Compute the branch lengths of taxa i and j from the pre-merge
        # distances and row sums, before the reduction writes anything:
        #   \delta = (\sum d(i) - \sum d(j)) / (2(n - 2))
        #   L(i) = d(i, j) / 2 + \delta
        #   L(j) = d(i, j) / 2 - \delta
        d_ij = dm_[i, j]
        s_i = sums_[i]
        s_j = sums_[j]
        if not is_np:
            d_ij = float(d_ij)
            s_i = float(s_i)
            s_j = float(s_j)
        d_ij_ = d_ij / 2
        delta_ = (s_i - s_j) / (2 * n - 4)
        L_i = d_ij_ + delta_
        L_j = d_ij_ - delta_

        # Perform the method-specific matrix reduction.
        if not is_np:
            if bionj:
                _bionj_reduce(
                    dm_, sums_, var[:n, :n], vsums[:n], i, j, n, L_i, L_j, xp=xp
                )
            else:
                _nj_reduce(dm_, sums_, i, j, n, d_ij_, xp=xp)
        else:
            use_par = n >= par_n
            if bionj:
                var_ = var[:n, :n]
                vsums_ = vsums[:n]
                lam, mu, c_d, c_v = _bionj_weights(var_, vsums_, i, j, n, L_i, L_j)
                if engine == "numba":
                    reduce_nb = _nj_reduce_nb_p if use_par else _nj_reduce_nb
                    reduce_nb(dm_, sums_, i, j, lam, mu, c_d, False)
                    reduce_nb(var_, vsums_, i, j, lam, mu, c_v, False)
                else:
                    nj_reduce_cy(dm_, sums_, i, j, lam, mu, c_d, False, use_par)
                    nj_reduce_cy(var_, vsums_, i, j, lam, mu, c_v, False, use_par)
            else:
                if engine == "numba":
                    reduce_nb = _nj_reduce_nb_p if use_par else _nj_reduce_nb
                    reduce_nb(dm_, sums_, i, j, 0.5, 0.5, d_ij_, True)
                else:
                    nj_reduce_cy(dm_, sums_, i, j, 0.5, 0.5, d_ij_, True, use_par)

        # Store the taxa and branch lengths to the linkage matrix.
        lm[N - n] = idxs_[i], idxs_[j], L_i, L_j

        # Update cluster indices. Specifically, position i will have the new
        # cluster index. Meanwhile, position j will be replaced with the last
        # cluster.
        idxs_[i] = 2 * N - n
        idxs_[j] = idxs_[n - 1]

        n -= 1

    # Perform final calculation on the three remaining taxa. They will become
    # children of the root node, and the entire tree is unrooted.
    d01, d02, d12 = dm[0, 1], dm[0, 2], dm[1, 2]
    if not is_np:
        d01, d02, d12 = float(d01), float(d02), float(d12)
    L_0 = (d01 + d02 - d12) / 2
    lm[N - 3] = idxs[1], idxs[2], d01 - L_0, d02 - L_0
    lm[N - 2] = idxs[0], 2 * N - 3, L_0, 0

    return lm


def _gpu_device_matches(gpu, arr):
    """Return whether ``arr`` lives on ``gpu``'s currently active device.

    Numba GPU kernels launch against the active device context, while
    ``__cuda_array_interface__`` carries no device ordinal; checking up front
    prevents launching against a buffer from another GPU on multi-GPU hosts.
    """
    name = _get_backend_name(_aac.array_namespace(arr))
    if name == "cupy":
        buf_dev = arr.device.id
    elif name == "torch":
        buf_dev = arr.device.index
        if buf_dev is None:
            import torch

            buf_dev = torch.cuda.current_device()
    else:
        return False
    try:
        cur_dev = gpu.get_current_device().id
    except Exception:
        return False
    return buf_dev == cur_dev


def _sync_gpu_stream(arr, backend_name):
    """Synchronize ``arr``'s backend stream before handing it to Numba GPU."""
    if backend_name == "torch":
        import torch

        torch.cuda.current_stream(arr.device).synchronize()
    elif backend_name == "cupy":
        import cupy

        with arr.device:
            cupy.cuda.get_current_stream().synchronize()


def _build_nj_gpu_kernels(gpu, elem_dtype):
    """Compile the two fused NJ/BioNJ GPU kernels for ``gpu`` and ``elem_dtype``.

    Uses NumPy dtype constructors (``np.float64``/``np.float32``/``np.int64``)
    rather than ``numba`` types for ``numba-cuda-mlir`` compatibility.
    """
    nb_i64 = np.int64
    nb_f64 = np.float64
    zero = elem_dtype(0.0)
    half = elem_dtype(0.5)
    one = elem_dtype(1.0)

    @gpu.jit
    def _minq_scan(dm, sums, n, blk_q, blk_i, blk_j, inf_val):  # pragma: no cover
        # Runs on the device; coverage.py cannot instrument compiled PTX/HSACO.
        g = gpu.blockIdx.x
        tid = gpu.threadIdx.x
        sh_q = gpu.shared.array(_TPB, elem_dtype)
        sh_i = gpu.shared.array(_TPB, nb_i64)
        sh_j = gpu.shared.array(_TPB, nb_i64)

        n_2 = elem_dtype(n - 2)
        best_q = inf_val
        best_i = nb_i64(g)
        best_j = nb_i64(g + 1)

        # Scan row r1 = g with coalesced column reads.
        r1 = g
        s1 = sums[r1]
        j = r1 + 1 + tid
        while j < n:
            q = (dm[r1, j] * n_2 - sums[j]) - s1
            if q < best_q:
                best_q = q
                best_i = r1
                best_j = j
            j += _TPB

        # Scan mirrored row r2 = n - 2 - g so every block scans n elements.
        r2 = n - 2 - g
        if r2 != r1:
            s2 = sums[r2]
            j = r2 + 1 + tid
            while j < n:
                q = (dm[r2, j] * n_2 - sums[j]) - s2
                if q < best_q:
                    best_q = q
                    best_i = r2
                    best_j = j
                j += _TPB

        # Deterministic lexicographical shared-memory minimum reduction.
        sh_q[tid] = best_q
        sh_i[tid] = best_i
        sh_j[tid] = best_j
        gpu.syncthreads()

        stride = _TPB // 2
        while stride > 0:
            if tid < stride:
                cq = sh_q[tid + stride]
                ci = sh_i[tid + stride]
                cj = sh_j[tid + stride]
                bq = sh_q[tid]
                bi = sh_i[tid]
                bj = sh_j[tid]
                if cq < bq or (cq == bq and (ci < bi or (ci == bi and cj < bj))):
                    sh_q[tid] = cq
                    sh_i[tid] = ci
                    sh_j[tid] = cj
            gpu.syncthreads()
            stride //= 2

        if tid == 0:
            blk_q[g] = sh_q[0]
            blk_i[g] = sh_i[0]
            blk_j[g] = sh_j[0]

    @gpu.jit
    def _join_and_reduce(
        blk_q,
        blk_i,
        blk_j,
        n_groups,
        dm,
        sums,
        var,
        vsums,
        idxs,
        lm,
        step,
        n,
        N,
        bionj_flag,
        inf_val,
    ):  # pragma: no cover
        # Single-block epilogue: global min reduction, branch lengths, linkage
        # update, and O(n) matrix/variance reduction, swap, and row-sum refresh.
        if step < 0:
            return
        tid = gpu.threadIdx.x
        sh_q = gpu.shared.array(_TPB, elem_dtype)
        sh_i = gpu.shared.array(_TPB, nb_i64)
        sh_j = gpu.shared.array(_TPB, nb_i64)
        sh_params = gpu.shared.array(4, elem_dtype)
        sh_vs = gpu.shared.array(_TPB, elem_dtype)

        # 1. Global deterministic minimum over block minima.
        best_q = inf_val
        best_i = nb_i64(0)
        best_j = nb_i64(1)
        k = tid
        while k < n_groups:
            cq = blk_q[k]
            ci = blk_i[k]
            cj = blk_j[k]
            if cq < best_q or (
                cq == best_q and (ci < best_i or (ci == best_i and cj < best_j))
            ):
                best_q = cq
                best_i = ci
                best_j = cj
            k += _TPB

        sh_q[tid] = best_q
        sh_i[tid] = best_i
        sh_j[tid] = best_j
        gpu.syncthreads()

        stride = _TPB // 2
        while stride > 0:
            if tid < stride:
                cq = sh_q[tid + stride]
                ci = sh_i[tid + stride]
                cj = sh_j[tid + stride]
                bq = sh_q[tid]
                bi = sh_i[tid]
                bj = sh_j[tid]
                if cq < bq or (cq == bq and (ci < bi or (ci == bi and cj < bj))):
                    sh_q[tid] = cq
                    sh_i[tid] = ci
                    sh_j[tid] = cj
            gpu.syncthreads()
            stride //= 2

        # 2. Thread 0 computes branch lengths, BioNJ lambda, and records join.
        if tid == 0:
            wi = sh_i[0]
            wj = sh_j[0]
            d_ij_ = dm[wi, wj] * half
            delta_ = (sums[wi] - sums[wj]) / elem_dtype(2 * n - 4)
            L_i = d_ij_ + delta_
            L_j = d_ij_ - delta_

            lm[step, 0] = nb_f64(idxs[wi])
            lm[step, 1] = nb_f64(idxs[wj])
            lm[step, 2] = nb_f64(L_i)
            lm[step, 3] = nb_f64(L_j)

            idxs[wi] = 2 * N - n
            idxs[wj] = idxs[n - 1]

            if bionj_flag != 0:
                v_ij = var[wi, wj]
                if v_ij != zero:
                    lam = half + (vsums[wj] - vsums[wi]) / (
                        elem_dtype(2 * (n - 2)) * v_ij
                    )
                    if lam < zero:
                        lam = zero
                    elif lam > one:
                        lam = one
                else:
                    lam = half
                mu = one - lam
                c_d = lam * L_i + mu * L_j
                c_v = lam * mu * v_ij
            else:
                lam = half
                mu = half
                c_d = d_ij_
                c_v = zero

            sh_params[0] = lam
            sh_params[1] = mu
            sh_params[2] = c_d
            sh_params[3] = c_v

        gpu.syncthreads()

        wi = sh_i[0]
        wj = sh_j[0]
        lam = sh_params[0]
        mu = sh_params[1]
        c_d = sh_params[2]
        c_v = sh_params[3]

        # 3. Update row/col wi and row sums (and var/vsums for BioNJ).
        k = tid
        while k < n:
            if k == wi:
                dm[wi, wi] = zero
                if bionj_flag != 0:
                    var[wi, wi] = zero
            elif k != wj:
                a = dm[wi, k]
                b = dm[wj, k]
                val = lam * a + mu * b - c_d
                dm[wi, k] = val
                dm[k, wi] = val
                sums[k] = (sums[k] - a - b) + val
                if bionj_flag != 0:
                    va = var[wi, k]
                    vb = var[wj, k]
                    vval = lam * va + mu * vb - c_v
                    var[wi, k] = vval
                    var[k, wi] = vval
                    vsums[k] = (vsums[k] - va - vb) + vval
            k += _TPB

        gpu.syncthreads()

        # 4. Swap last row/col (n - 1) into wj and accumulate new sums[wi].
        n_1 = n - 1
        acc_d = zero
        acc_v = zero
        k = tid
        while k < n_1:
            if wj != n_1:
                if k == wj:
                    dm[wj, wj] = zero
                    acc_d += dm[n_1, wi]
                    if bionj_flag != 0:
                        var[wj, wj] = zero
                        acc_v += var[n_1, wi]
                else:
                    vd = dm[n_1, k]
                    dm[wj, k] = vd
                    dm[k, wj] = vd
                    acc_d += dm[wi, k]
                    if bionj_flag != 0:
                        vv = var[n_1, k]
                        var[wj, k] = vv
                        var[k, wj] = vv
                        acc_v += var[wi, k]
            else:
                acc_d += dm[wi, k]
                if bionj_flag != 0:
                    acc_v += var[wi, k]
            k += _TPB

        sh_q[tid] = acc_d
        if bionj_flag != 0:
            sh_vs[tid] = acc_v
        gpu.syncthreads()

        stride = _TPB // 2
        while stride > 0:
            if tid < stride:
                sh_q[tid] += sh_q[tid + stride]
                if bionj_flag != 0:
                    sh_vs[tid] += sh_vs[tid + stride]
            gpu.syncthreads()
            stride //= 2

        if tid == 0:
            sums[wi] = sh_q[0]
            if wj != n_1:
                sums[wj] = sums[n_1]
            if bionj_flag != 0:
                vsums[wi] = sh_vs[0]
                if wj != n_1:
                    vsums[wj] = vsums[n_1]

    return _minq_scan, _join_and_reduce


def _agglomerate_gpu(gpu, dm, bionj=False, xp=None):
    r"""Fused Numba CUDA/HIP NJ/BioNJ agglomeration on a GPU-resident matrix.

    Executes the entire agglomeration loop on the GPU with zero *O*\ (*N*\ :sup:`2`)
    Q-matrix allocation and zero per-iteration host synchronizations, copying
    only the *O*\ (*N*) linkage matrix back to host at the end.
    """
    if xp is None:
        xp, dm = ingest_array(dm)
    backend_name = _get_backend_name(xp)
    elem_dtype = np.float32 if dm.dtype == xp.float32 else np.float64

    N = n = dm.shape[0]
    if N == 3:
        d01 = float(dm[0, 1])
        d02 = float(dm[0, 2])
        d12 = float(dm[1, 2])
        L_0 = (d01 + d02 - d12) / 2.0
        return np.array(
            [[1.0, 2.0, d01 - L_0, d02 - L_0], [0.0, 3.0, L_0, 0.0]],
            dtype=np.float64,
        )

    # Setup, buffer interop, read-only step-0 scan, and one-time dry-run
    # compilation of ``k_join`` (``step=-1``) do not mutate ``dm``, so any
    # failure here is wrapped in ``_GpuSetupError`` for a clean fallback to
    # ``_agglomerate``. Once the first mutating ``k_join`` launches, errors
    # propagate directly so a partially modified matrix never falls back.
    cache_key = (backend_name, elem_dtype)
    needs_compile = cache_key not in _nj_gpu_kernels
    try:
        k_scan, k_join = _get_kernel(
            _nj_gpu_kernels,
            lambda g: _build_nj_gpu_kernels(g, elem_dtype),
            gpu,
            cache_key,
        )

        sums = xp.sum(dm, axis=0)
        if bionj:
            var = copy_array(dm)
            vsums = copy_array(sums)
        else:
            var = dm
            vsums = sums

        _sync_gpu_stream(dm, backend_name)

        d_dm = gpu.as_cuda_array(dm)
        d_sums = gpu.as_cuda_array(sums)
        d_var = gpu.as_cuda_array(var) if bionj else d_dm
        d_vsums = gpu.as_cuda_array(vsums) if bionj else d_sums

        max_groups = N // 2
        d_blk_q = gpu.device_array(max_groups, dtype=elem_dtype)
        d_blk_i = gpu.device_array(max_groups, dtype=np.int64)
        d_blk_j = gpu.device_array(max_groups, dtype=np.int64)
        d_idxs = gpu.to_device(np.arange(N, dtype=np.int64))
        d_lm = gpu.device_array((N - 1, 4), dtype=np.float64)
        inf_val = elem_dtype(np.inf)
        bf = 1 if bionj else 0

        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore",
                message="Grid size .* will likely result in GPU under-utilization",
            )
            k_scan[n // 2, _TPB](
                d_dm, d_sums, n, d_blk_q, d_blk_i, d_blk_j, inf_val
            )
            if needs_compile:
                # Force lazy compilation of k_join without mutating dm.
                k_join[1, _TPB](
                    d_blk_q,
                    d_blk_i,
                    d_blk_j,
                    n // 2,
                    d_dm,
                    d_sums,
                    d_var,
                    d_vsums,
                    d_idxs,
                    d_lm,
                    -1,
                    n,
                    N,
                    bf,
                    inf_val,
                )
    except Exception as exc:
        if needs_compile:
            _nj_gpu_kernels.pop(cache_key, None)
        raise _GpuSetupError from exc

    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="Grid size .* will likely result in GPU under-utilization",
        )
        step = 0
        while n > 3:
            n_groups = n // 2
            if step > 0:
                k_scan[n_groups, _TPB](
                    d_dm, d_sums, n, d_blk_q, d_blk_i, d_blk_j, inf_val
                )
            k_join[1, _TPB](
                d_blk_q,
                d_blk_i,
                d_blk_j,
                n_groups,
                d_dm,
                d_sums,
                d_var,
                d_vsums,
                d_idxs,
                d_lm,
                step,
                n,
                N,
                bf,
                inf_val,
            )
            step += 1
            n -= 1

    lm = d_lm.copy_to_host()
    idxs3 = d_idxs[:3].copy_to_host()
    d01 = float(dm[0, 1])
    d02 = float(dm[0, 2])
    d12 = float(dm[1, 2])
    L_0 = (d01 + d02 - d12) / 2.0
    lm[N - 3] = idxs3[1], idxs3[2], d01 - L_0, d02 - L_0
    lm[N - 2] = idxs3[0], 2 * N - 3, L_0, 0.0
    return lm


def _nj(dm, parallel=_PARALLEL_MIN_N, engine="cython"):
    r"""Perform neighbor joining (NJ) in place, returning the linkage matrix.

    See ``_agglomerate`` for parameter and memory-reuse details.
    """
    return _agglomerate(dm, parallel=parallel, engine=engine)


def _nj_reduce(dm_, sums_, i, j, n, d_ij_, xp=np):
    r"""Reduce the active distance matrix and sums after a canonical NJ join.

    Parameters
    ----------
    dm_, sums_ : ndarray
        Active memory views of the distance matrix and its row sums.
    i, j : int
        Positions of the joined pair; the merged cluster stays in slot ``i``.
    n : int
        Current number of active clusters.
    d_ij_ : float
        Half the pre-merge distance d(i, j).

    Notes
    -----
    Taxa i and j are merged into a cluster {i, j}. The updated distance from
    the cluster to any other taxon k is:
        d({i, j}, k) = (d(i, k) + d(j, k) - d(i, j)) / 2
    We first compute (d(i, k) + d(j, k)) / 2 and save the results in row i.
    """
    dm_[i] += dm_[j]
    dm_[i] /= 2

    # The previously calculated sums can be updated for re-use. Specifically, for
    # taxon k, there is:
    #   new sum = old sum - d(i, k) - d(j, k) + d({i,j}, k)
    #           = old sum - d(i, k) - d(j, k) + (d(i, k) + d(j, k) - d(i, j)) / 2
    #           = old sum - (d(i, k) + d(j, k)) / 2 - d(i, j) / 2
    # We already have (d(i, k) + d(j, k)) / 2 stored in row i, therefore:
    sums_ -= dm_[i]
    sums_ -= d_ij_

    # Now complete the calculation of the updated distances d({i, j}, k).
    dm_[i] -= d_ij_

    # Update column i to match row i.
    dm_[:, i] = dm_[i]

    # Because two taxa have been merged into one cluster, we will shrink the
    # distance matrix from (n, n) to (n - 1, n - 1). Specifically, we will move
    # the last row/column (index: n - 1) to row/column j, reading contiguously
    # from row n - 1 rather than strided column n - 1 and explicitly zeroing
    # the diagonal.
    n_1 = n - 1
    if j != n_1:
        dm_[j, :n_1] = dm_[n_1, :n_1]
        dm_[:n_1, j] = dm_[n_1, :n_1]
        dm_[j, j] = 0.0
        sums_[j] = sums_[n_1]

    # Then calculate the updated sum at i (now cluster {i, j}), which is the sum
    # of the updated distances.
    sums_[i] = xp.sum(dm_[i, :n_1])


def _bionj(dm, parallel=_PARALLEL_MIN_N, engine="cython"):
    r"""Perform BioNJ in place on ``dm``, returning the linkage matrix.

    The variance matrix is allocated internally and never aliases ``dm``.
    See ``_agglomerate`` for parameter and memory-reuse details.
    """
    return _agglomerate(dm, parallel=parallel, bionj=True, engine=engine)


def _reduce_weighted(mat_, sums_, i, j, n_1, lam, mu, c, xp=np):
    r"""Apply BioNJ's in-place weighted reduction to a symmetric matrix and sums.

    Computes ``lam * mat_[i] + mu * mat_[j] - c`` into slot ``i`` without
    temporary 1-D allocations (using dead row ``j`` as scratch space before
    moving row/column ``n_1`` into slot ``j``), enforces a zero diagonal,
    mirrors row ``i`` into column ``i``, and updates ``sums_``.
    """
    sums_ -= mat_[i]
    sums_ -= mat_[j]
    mat_[i] *= lam
    mat_[j] *= mu
    mat_[i] += mat_[j]
    mat_[i] -= c
    sums_ += mat_[i]

    mat_[i, i] = 0.0
    mat_[:, i] = mat_[i]

    if j != n_1:
        mat_[j, :n_1] = mat_[n_1, :n_1]
        mat_[:n_1, j] = mat_[n_1, :n_1]
        mat_[j, j] = 0.0
        sums_[j] = sums_[n_1]
    sums_[i] = xp.sum(mat_[i, :n_1])


def _bionj_weights(var_, vsums_, i, j, n, L_i, L_j, xp=np):
    """Compute BioNJ variance-minimizing weights ``(lam, mu, c_d, c_v)``."""
    v_ij = var_[i, j]
    if xp is not np:
        v_ij = float(v_ij)
    if v_ij != 0:
        vs_i = vsums_[i]
        vs_j = vsums_[j]
        if xp is not np:
            vs_i = float(vs_i)
            vs_j = float(vs_j)
        lam = 0.5 + (vs_j - vs_i) / (2 * (n - 2) * v_ij)
        lam = min(1.0, max(0.0, lam))
    else:
        lam = 0.5
    mu = 1 - lam
    return lam, mu, lam * L_i + mu * L_j, lam * mu * v_ij


def _bionj_reduce(dm_, sums_, var_, vsums_, i, j, n, L_i, L_j, xp=np):
    r"""Reduce the active distance and variance matrices after a BioNJ join.

    Parameters
    ----------
    dm_, sums_, var_, vsums_ : ndarray or array
        Active memory views of the distance matrix, variance matrix, and their
        row sums.
    i, j : int
        Positions of the joined pair; the merged cluster stays in slot ``i``.
    n : int
        Current number of active clusters.
    L_i, L_j : float
        Branch lengths of the two joined clusters, needed for the weighted
        reduction below.
    xp : module, optional
        Array namespace (defaults to NumPy).

    Notes
    -----
    Weighting factor: among all reductions of the form
        d(u, k) = lam * d(i, k) + (1 - lam) * d(j, k)
                  - lam * L_i - (1 - lam) * L_j
    the one that minimizes the variance of the new cluster's distances is
    (Gascuel, 1997):
        lam = 1/2 + (vsum_j - vsum_i) / (2 * (n - 2) * v_ij)
    restricted to [0, 1]. When ``v_ij == 0``, the reduction falls back to the
    plain NJ average (``lam = 0.5``) to avoid division by zero, matching the
    original BIONJ implementation, FastME, and DecentTree. Distance reduction
    (Eq. 4) and variance reduction (Eq. 10) share the same weighted update
    with distinct constant offsets ``c_d`` and ``c_v``.
    """
    lam, mu, c_d, c_v = _bionj_weights(var_, vsums_, i, j, n, L_i, L_j, xp=xp)
    n_1 = n - 1
    _reduce_weighted(dm_, sums_, i, j, n_1, lam, mu, c_d, xp=xp)
    _reduce_weighted(var_, vsums_, i, j, n_1, lam, mu, c_v, xp=xp)


def _tree_from_linkmat(lm, taxa, rooted=True, neg_as_zero=True):
    r"""Convert a linkage matrix into a tree structure.

    Parameters
    ----------
    lm : (N, 4) array_like
        Linkage matrix.
    taxa : list of str
        Taxon names.
    rooted : bool, optional
        If True (default), will generate a rooted binary tree, with two children
        attached to the root node. If False, will generate an unrooted tree with
        three children attached to the root node.
    neg_as_zero : bool, optional
        Convert negative branch lengths to zero.

    Returns
    -------
    TreeNode
        Converted phylogenetic tree.

    See Also
    --------
    TreeNode.from_linkage_matrix

    Notes
    -----
    The linkage matrix data structure resembles that used in SciPy's hierarchical
    clustering, but also stores the branch lengths of both children, which could be
    unequal in a phylogenetic tree.

    In SciPy's linkage matrix, the four elements per row are (see:
    https://stackoverflow.com/questions/9838861/):

        cluster1, cluster2, length1+2, # original taxa

    In the current data structure, they are:

        cluster1, cluster2, length1, length2

    """
    # allocate node list
    nodes = [TreeNode(name=x) for x in taxa] + [TreeNode() for _ in range(len(lm))]

    # build tree incrementally
    idx = len(taxa)
    for c1, c2, L1, L2 in lm if rooted else lm[:-2]:
        c1, c2 = nodes[int(c1)], nodes[int(c2)]
        if neg_as_zero:
            c1.length = L1 if L1 >= 0 else 0.0
            c2.length = L2 if L2 >= 0 else 0.0
        else:
            c1.length, c2.length = L1, L2
        nodes[idx].extend([c1, c2], uncache=False)
        idx += 1

    # final treatment of an unroot tree (root is trifurcating)
    if not rooted:
        # this code assumes that the first element of the last row is the node
        # see the end of _nj
        (c0, _, L0, _), (c1, c2, L1, L2) = lm[-1], lm[-2]
        c0, c1, c2 = nodes[int(c0)], nodes[int(c1)], nodes[int(c2)]
        if neg_as_zero:
            c0.length = L0 if L0 >= 0 else 0.0
            c1.length = L1 if L1 >= 0 else 0.0
            c2.length = L2 if L2 >= 0 else 0.0
        else:
            c0.length, c1.length, c2.length = L0, L1, L2
        nodes[-1].extend([c0, c1, c2], uncache=False)
    return nodes[-1]
