# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import numpy as np

from skbio._config import _resolve_engine
from skbio.tree import TreeNode
from skbio.util._decorator import params_aliased
from skbio.util._warning import _warn_deprecated
from skbio.stats.distance import DistanceMatrix
from ._c_nj import _get_num_threads, nj_minq_cy, nj_minq_cy_p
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


def _resolve_nj_engine(engine):
    """Resolve the compute engine for NJ/BioNJ."""
    # Prefer multithreaded OpenMP Cython when available; otherwise fall back
    # to Numba if installed, else serial Cython.
    fast = "cython" if _get_num_threads() > 1 or not NUMBA_AVAILABLE else "numba"
    return _resolve_engine(engine, ("cython", "numba"), fast=fast)


@params_aliased([("neg_as_zero", "disallow_negative_branch_length", "0.6.3", True)])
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
        memory consumption, at the cost of losing the original data. Default is False.

        .. versionadded:: 0.6.3

    engine : {'cython', 'numba', 'fast'}, optional
        Compute engine for the minimum-Q search. If None (default), use the
        global ``compute_engine`` setting (default ``'cython'``). ``'fast'``
        selects Cython when OpenMP multithreading is available, otherwise
        Numba if installed, otherwise Cython. See :ref:`compute_engines` for
        details.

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
            The minimum-Q search is parallelized using OpenMP where available. The
            result is identical to the serial computation. The hidden ``parallel``
            parameter controls when parallelization is used.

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
    the cost of accuracy. Therefore, one is guaranteed to obtain an optimal tree. The
    algorithm is *O*\(*n*:sup:`3`) in time and *O*\(*n*:sup:`2`) in space.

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
    parallelizes the minimum-Q search when the number of remaining clusters is at least
    256, an empirically determined threshold that can be modified by setting the hidden
    parameter ``parallel`` (e.g., ``parallel=1000``). Setting it to ``True`` always
    enables parallelization regardless of problem size. Setting it to ``False``
    disables parallelization completely. For the Cython engine, parallelization
    requires scikit-bio to be built with OpenMP and more than one thread to be
    available (controlled via ``OMP_NUM_THREADS``); for the Numba engine, thread
    count is controlled via ``NUMBA_NUM_THREADS``. When only one thread is
    available, the computation silently runs serially with the identical result.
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

    engine = _resolve_nj_engine(engine)
    dm_, taxa = _prepare_dm(dm, inplace)

    lm = _nj(dm_, engine=engine, **kwargs)

    tree = _tree_from_linkmat(lm, taxa, rooted=False, neg_as_zero=neg_as_zero)
    if result_constructor is not None:
        tree = result_constructor(str(tree))
    return tree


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
        memory consumption, at the cost of losing the original data. The variance
        matrix used by the algorithm is always a separate workspace. Default is
        False.
    engine : {'cython', 'numba', 'fast'}, optional
        Compute engine for the minimum-Q search. If None (default), use the
        global ``compute_engine`` setting (default ``'cython'``). ``'fast'``
        selects Cython when OpenMP multithreading is available, otherwise
        Numba if installed, otherwise Cython. See :ref:`compute_engines` for
        details.

    Returns
    -------
    TreeNode
        Reconstructed phylogenetic tree.

    See Also
    --------
    nj
    bme
    upgma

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
    engine = _resolve_nj_engine(engine)
    dm_, taxa = _prepare_dm(dm, inplace)

    lm = _bionj(dm_, engine=engine, **kwargs)

    tree = _tree_from_linkmat(lm, taxa, rooted=False, neg_as_zero=neg_as_zero)
    return tree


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
    (ndarray, list of str)
        The working data (the caller's buffer if ``inplace`` is True, otherwise
        an independent copy), and the taxon names in matrix order.

    Notes
    -----
    A condensed distance matrix is expanded into a new redundant-form matrix
    first, so the working data is always square; with ``inplace``, only the
    expanded copy may be mutated, never the caller's condensed buffer.

    """
    _validate_dm(dm)
    taxa = list(dm.ids)

    # convert to redundant form for now
    if dm._flags["CONDENSED"]:
        dm = DistanceMatrix(dm)

    dm_ = dm.data
    if not inplace:
        dm_ = dm_.copy()
    return dm_, taxa


def _agglomerate(dm, parallel=_PARALLEL_MIN_N, bionj=False, engine="cython"):
    r"""Shared agglomeration driver for the NJ family of algorithms.

    Parameters
    ----------
    dm : (N, N) ndarray
        Distance matrix. Manipulated in place.
    parallel : bool or int, optional
        Control the parallel minimum-Q search: an integer is the number of
        active clusters beyond which the parallel kernel is used (4 means
        always, as the agglomeration loop starts at four clusters), ``True``
        means always, and a falsy value disables parallelization. The
        setting is honored only when more than one thread is available for
        the active engine; the number of threads itself is controlled by the
        environment (``OMP_NUM_THREADS`` or ``NUMBA_NUM_THREADS``), not by
        this parameter.
    bionj : bool, optional
        If False (default), perform canonical NJ reduction. If True, maintain
        the Gascuel (1997) variance matrix and perform BioNJ reduction.
    engine : {'cython', 'numba'}, optional
        Resolved compute engine for the minimum-Q search.

    Returns
    -------
    ndarray of shape (N - 1, 4)
        Linkage matrix representing the tree.

    Notes
    -----
    This driver holds everything the NJ-family methods share: the iterative
    minimum-Q pair selection, the branch lengths computed from the pre-merge
    distances and row sums, the linkage and cluster-index bookkeeping, and
    the final-three-taxon construction. It reuses ``dm`` in place during
    iteration, allocating only *O*\ (*N*) scratch arrays for the linkage matrix
    and (when parallelized) per-row Q minima (plus one *O*\ (*N*\ :sup:`2`)
    variance matrix for BioNJ).

    """
    if engine == "numba":
        if dm.dtype not in (np.float32, np.float64):
            raise TypeError(
                f"Distance matrix dtype must be float32 or float64, got {dm.dtype}."
            )
        minq_ser, minq_par = _nj_minq_nb, _nj_minq_nb_p
        nthreads = _nb_get_num_threads()
    else:
        minq_ser, minq_par = nj_minq_cy, nj_minq_cy_p
        nthreads = _get_num_threads()

    N = n = dm.shape[0]  # dimension
    sums = dm.sum(axis=0)  # distance sums
    idxs = np.arange(N)  # cluster indices
    lm = np.empty((N - 1, 4), dtype=dm.dtype)  # linkage matrix

    if bionj:
        # Estimated variances of the distances between clusters. Under the
        # simple model of Gascuel (1997), the variance of a distance estimate
        # is proportional to the distance itself. The proportionality constant
        # cancels out of the weighting factor, so dm doubles as the initial
        # variance matrix (kept in an independent workspace).
        var = dm.copy()
        vsums = sums.copy()

    # Determine the parallelization plan: when more than one thread is
    # available for the selected engine, the parallel Q-minimum kernel is used
    # once the active dimension reaches `parallel` clusters (4 means always, as
    # the agglomeration loop starts at four). A falsy `parallel` disables
    # parallelization entirely. The check and the scratch buffers are hoisted
    # out of the agglomeration loop; the per-iteration dispatch then only
    # compares the active dimension against the threshold.
    if nthreads > 1 and parallel:
        par_n = max(4, parallel)
        if par_n <= N:
            qmin = np.empty(N, dtype=dm.dtype)
            qarg = np.empty(N, dtype=np.intp)
    else:
        par_n = N + 1  # above any active dimension: never parallel

    # Iteratively merge taxa until there are three left.
    while n > 3:
        # Create memory views of currently relevant array areas.
        dm_ = dm[:n, :n]
        sums_ = sums[:n]
        idxs_ = idxs[:n]

        # Find the minimum value of the Q-matrix and return its position (i, j).
        #   Q(i, j) = (n - 2) d(i, j) - \sum d(i) - \sum d(j)
        # The function call avoids constructing the entire Q-matrix, but instead
        # computes values and finds the minimum as the computation goes. The
        # parallel kernel computes the same quantity on mirrored row pairs and
        # returns the identical selection; it is used while the active
        # dimension is at or above the parallelization threshold.
        if n >= par_n:
            i, j = minq_par(dm_, sums_, qmin, qarg)
        else:
            i, j = minq_ser(dm_, sums_)

        # Compute the branch lengths of taxa i and j from the pre-merge
        # distances and row sums, before the reduction writes anything:
        #   \delta = (\sum d(i) - \sum d(j)) / (2(n - 2))
        #   L(i) = d(i, j) / 2 + \delta
        #   L(j) = d(i, j) / 2 - \delta
        d_ij_ = dm_[i, j] / 2
        delta_ = (sums_[i] - sums_[j]) / (2 * n - 4)
        L_i = d_ij_ + delta_
        L_j = d_ij_ - delta_

        # Perform the method-specific matrix reduction.
        if bionj:
            _bionj_reduce(dm_, sums_, var[:n, :n], vsums[:n], i, j, n, L_i, L_j)
        else:
            _nj_reduce(dm_, sums_, i, j, n, d_ij_)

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
    L_0 = (dm[0, 1] + dm[0, 2] - dm[1, 2]) / 2
    lm[N - 3] = idxs[1], idxs[2], dm[0, 1] - L_0, dm[0, 2] - L_0
    lm[N - 2] = idxs[0], 2 * N - 3, L_0, 0

    return lm


def _nj(dm, parallel=_PARALLEL_MIN_N, engine="cython"):
    r"""Perform neighbor joining (NJ) in place, returning the linkage matrix.

    See ``_agglomerate`` for parameter and memory-reuse details.
    """
    return _agglomerate(dm, parallel=parallel, engine=engine)


def _nj_reduce(dm_, sums_, i, j, n, d_ij_):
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
    # the last row/column (index: n - 1) to row/column j.
    n_1 = n - 1
    dm_[j] = dm_[n_1]
    dm_[:, j] = dm_[:, n_1]

    # Also move the last sum to j.
    sums_[j] = sums_[n_1]

    # Then calculate the updated sum at i (now cluster {i, j}), which is the sum
    # of the updated distances.
    sums_[i] = dm_[i, :n_1].sum()


def _bionj(dm, parallel=_PARALLEL_MIN_N, engine="cython"):
    r"""Perform BioNJ in place on ``dm``, returning the linkage matrix.

    The variance matrix is allocated internally and never aliases ``dm``.
    See ``_agglomerate`` for parameter and memory-reuse details.
    """
    return _agglomerate(dm, parallel=parallel, bionj=True, engine=engine)


def _reduce_weighted(mat_, sums_, i, j, n_1, lam, mu, c):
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

    mat_[j] = mat_[n_1]
    mat_[:, j] = mat_[:, n_1]
    sums_[j] = sums_[n_1]
    sums_[i] = mat_[i, :n_1].sum()


def _bionj_reduce(dm_, sums_, var_, vsums_, i, j, n, L_i, L_j):
    r"""Reduce the active distance and variance matrices after a BioNJ join.

    Parameters
    ----------
    dm_, sums_, var_, vsums_ : ndarray
        Active memory views of the distance matrix, variance matrix, and their
        row sums.
    i, j : int
        Positions of the joined pair; the merged cluster stays in slot ``i``.
    n : int
        Current number of active clusters.
    L_i, L_j : float
        Branch lengths of the two joined clusters, needed for the weighted
        reduction below.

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
    v_ij = var_[i, j]
    if v_ij != 0:
        lam = 0.5 + (vsums_[j] - vsums_[i]) / (2 * (n - 2) * v_ij)
        lam = min(1.0, max(0.0, lam))
    else:
        lam = 0.5

    mu = 1 - lam
    n_1 = n - 1
    _reduce_weighted(dm_, sums_, i, j, n_1, lam, mu, lam * L_i + mu * L_j)
    _reduce_weighted(var_, vsums_, i, j, n_1, lam, mu, lam * mu * v_ij)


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
