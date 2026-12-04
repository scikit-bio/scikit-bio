# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import numpy as np

from skbio.tree import TreeNode
from skbio.util._decorator import params_aliased
from skbio.util._warning import _warn_deprecated
from skbio.stats.distance import DistanceMatrix
from ._c_nj import OPENMP, _get_num_threads, nj_minq_cy, nj_minq_cy_p
from ._utils import _validate_dm

# Minimum number of active clusters for the parallel Q-minimum kernel to pay
# off over the serial one; the default value of the hidden `parallel` parameter
# of nj and bionj. Measured on mirrored-row OpenMP scans across 2 to 32
# threads: at 256 active clusters every tested thread count beats serial, while
# below 256 OpenMP fork/join overhead can outweigh the parallel savings on
# multi-core systems.
_PARALLEL_MIN_N = 256


@params_aliased([("neg_as_zero", "disallow_negative_branch_length", "0.6.3", True)])
def nj(
    dm,
    neg_as_zero=True,
    result_constructor=None,
    inplace=False,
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
    disables parallelization completely. Parallelization requires scikit-bio to be
    built with OpenMP and more than one thread to be available; otherwise the
    computation silently runs serially, with the identical result. See also
    `this section <https://scikit.bio/install.html#parallelization>`_ on how to
    specify the number of threads to use for parallelization.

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

    dm_, taxa = _prepare_dm(dm, inplace)

    lm = _nj(dm_, **kwargs)

    tree = _tree_from_linkmat(lm, taxa, rooted=False, neg_as_zero=neg_as_zero)
    if result_constructor is not None:
        tree = result_constructor(str(tree))
    return tree


def bionj(dm, neg_as_zero=True, inplace=False, **kwargs):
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
    dm_, taxa = _prepare_dm(dm, inplace)

    lm = _bionj(dm_, **kwargs)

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


def _agglomerate(dm, sums, reduce, parallel=_PARALLEL_MIN_N, state=()):
    r"""Shared agglomeration driver for the NJ family of algorithms.

    Parameters
    ----------
    dm : (N, N) ndarray
        Distance matrix. Manipulated in place.
    sums : (N,) ndarray
        Distance sums. Manipulated in place.
    reduce : callable
        Method-specific reduction, called once per iteration as
        ``reduce(dm_, sums_, i, j, n, L_i, L_j, d_ij_, *state)`` with the
        active memory views ``dm_ = dm[:n, :n]`` and ``sums_ = sums[:n]``,
        the selected pair ``(i, j)``, and the branch lengths of the two
        joined clusters, all computed from the pre-merge matrices. It must
        update ``dm_`` and ``sums_`` in place, keeping the merged cluster in
        slot ``i`` and moving the last active cluster into slot ``j``.
    parallel : bool or int, optional
        Control the parallel minimum-Q search: an integer is the number of
        active clusters beyond which the parallel kernel is used (4 means
        always, as the agglomeration loop starts at four clusters), ``True``
        means always, and a falsy value disables parallelization. The
        setting is honored only when scikit-bio is built with OpenMP and
        more than one thread is available; the number of threads itself is
        controlled by the environment, not by this parameter.
    state : tuple, optional
        Extra per-method arrays forwarded to ``reduce`` after the common
        arguments (the variance matrix and its sums for BioNJ).

    Returns
    -------
    ndarray of shape (N - 1, 4)
        Linkage matrix representing the tree.

    Notes
    -----
    This driver holds everything the NJ-family methods share: the iterative
    minimum-Q pair selection (the same Cython kernels and dispatch as the
    public functions), the branch lengths computed from the pre-merge
    distances and row sums, the linkage and cluster-index bookkeeping, and
    the final-three-taxon construction. It reuses ``dm`` in place during
    iteration, allocating only *O*\ (*N*) scratch arrays for the linkage matrix
    and (when parallelized) per-row Q minima. Method-specific arithmetic lives
    entirely in the ``reduce`` callable.

    """
    N = n = dm.shape[0]  # dimension
    idxs = np.arange(N)  # cluster indices
    lm = np.empty((N - 1, 4), dtype=dm.dtype)  # linkage matrix

    # Determine the parallelization plan: with OpenMP compiled in and more
    # than one thread available, the parallel Q-minimum kernel is used once
    # the active dimension reaches `parallel` clusters (4 means always, as
    # the agglomeration loop starts at four). A falsy `parallel` disables
    # parallelization entirely. The check and the scratch buffers are hoisted
    # out of the agglomeration loop; the per-iteration dispatch then only
    # compares the active dimension against the threshold. The thread count
    # itself is not managed here; it follows OpenMP's environment settings.
    if OPENMP and _get_num_threads() > 1 and parallel:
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
            i, j = nj_minq_cy_p(dm_, sums_, qmin, qarg)
        else:
            i, j = nj_minq_cy(dm_, sums_)

        # Compute the branch lengths of taxa i and j from the pre-merge
        # distances and row sums, before the reduction writes anything:
        #   \delta = (\sum d(i) - \sum d(j)) / (2(n - 2))
        #   L(i) = d(i, j) / 2 + \delta
        #   L(j) = d(i, j) / 2 - \delta
        d_ij_ = dm_[i, j] / 2
        delta_ = (sums_[i] - sums_[j]) / (2 * n - 4)
        L_i = d_ij_ + delta_
        L_j = d_ij_ - delta_

        # Hand over to the method-specific reduction.
        reduce(dm_, sums_, i, j, n, L_i, L_j, d_ij_, *state)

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


def _nj(dm, parallel=_PARALLEL_MIN_N):
    r"""Perform neighbor joining (NJ) for phylogenetic reconstruction.

    Parameters
    ----------
    dm : (N, N) ndarray
        Input distance matrix.
    parallel : bool or int, optional
        Control the parallel minimum-Q search: an integer is the number of
        active clusters beyond which the parallel kernel is used (4 means
        always, as the agglomeration loop starts at four clusters), ``True``
        means always, and a falsy value disables parallelization. The
        setting is honored only when scikit-bio is built with OpenMP and
        more than one thread is available; the number of threads itself is
        controlled by the environment, not by this parameter.

    Returns
    -------
    ndarray of shape (N - 1, 4)
        Linkage matrix representing the tree.

    Notes
    -----
    This function manipulates the distance matrix in-place. Therefore, one should make
    a copy prior to running the function if the original distance matrix needs to be
    preserved.

    """
    return _agglomerate(dm, dm.sum(axis=0), _nj_reduce, parallel)


def _nj_reduce(dm_, sums_, i, j, n, L_i, L_j, d_ij_):
    r"""Reduce the active matrices after a canonical NJ join.

    Parameters
    ----------
    dm_, sums_ : ndarray
        Active memory views of the distance matrix and its row sums.
    i, j : int
        Positions of the joined pair; the merged cluster stays in slot ``i``.
    n : int
        Current number of active clusters.
    L_i, L_j : float
        Branch lengths of the two joined clusters (already recorded in the
        linkage matrix; not needed by this reduction).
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
    sums_[:] -= dm_[i]
    sums_[:] -= d_ij_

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


def _bionj(dm, parallel=_PARALLEL_MIN_N):
    r"""Perform balanced neighbor joining (BioNJ) for phylogenetic reconstruction.

    Parameters
    ----------
    dm : (N, N) ndarray
        Input distance matrix.
    parallel : bool or int, optional
        Control the parallel minimum-Q search, as in ``_nj``: an integer is the
        number of active clusters beyond which the parallel kernel is used (4
        means always, as the agglomeration loop starts at four clusters),
        ``True`` means always, and a falsy value disables parallelization. The
        setting is honored only when scikit-bio is built with OpenMP and more
        than one thread is available; the number of threads itself is controlled
        by the environment, not by this parameter.

    Returns
    -------
    ndarray of shape (N - 1, 4)
        Linkage matrix representing the tree.

    Notes
    -----
    This function manipulates the distance matrix in-place. Therefore, one should
    make a copy prior to running the function if the original distance matrix
    needs to be preserved. The variance matrix is created within this function
    and never aliases the distance matrix.

    """
    sums = dm.sum(axis=0)  # distance sums

    # Estimated variances of the distances between clusters. Under the simple
    # model of Gascuel (1997), the variance of a distance estimate is
    # proportional to the distance itself. The proportionality constant
    # cancels out of the weighting factor of the reduction, so the distance
    # matrix doubles as the initial variance matrix.
    var = dm.copy()
    vsums = sums.copy()  # variance sums (initially identical to distance sums)

    return _agglomerate(dm, sums, _bionj_reduce, parallel, state=(var, vsums))


def _bionj_reduce(dm_, sums_, i, j, n, L_i, L_j, d_ij_, var, vsums):
    r"""Reduce the active matrices after a BioNJ join.

    Parameters
    ----------
    dm_, sums_ : ndarray
        Active memory views of the distance matrix and its row sums.
    i, j : int
        Positions of the joined pair; the merged cluster stays in slot ``i``.
    n : int
        Current number of active clusters.
    L_i, L_j : float
        Branch lengths of the two joined clusters, needed for the weighted
        reduction below.
    d_ij_ : float
        Half the pre-merge distance d(i, j) (not needed by this reduction;
        kept for signature uniformity with the NJ reduction).
    var, vsums : ndarray
        The full variance matrix and its row sums, sliced to the active
        window here and updated in place alongside the distances.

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
    original BIONJ implementation, FastME, and DecentTree.
    """
    var_ = var[:n, :n]
    vsums_ = vsums[:n]
    v_ij = var_[i, j]

    if v_ij != 0:
        lam = 0.5 + (vsums_[j] - vsums_[i]) / (2 * (n - 2) * v_ij)
        lam = min(1.0, max(0.0, lam))
    else:
        lam = 0.5

    # Reduced distances and variances from the new cluster u (kept in slot
    # i) to every other cluster, following Gascuel (1997):
    #   d(u, k) = lam * d(i, k) + (1 - lam) * d(j, k)
    #             - (lam * L_i + (1 - lam) * L_j)
    #   v(u, k) = lam * v(i, k) + (1 - lam) * v(j, k)
    #             - lam * (1 - lam) * v(i, j)
    # The entries at k = i, j are placeholders; they are fixed by the
    # zeroing, mirroring and compaction below.
    c = lam * L_i + (1 - lam) * L_j
    row_d = lam * dm_[i] + (1 - lam) * dm_[j] - c
    row_v = lam * var_[i] + (1 - lam) * var_[j] - lam * (1 - lam) * v_ij

    # Update the sums of every surviving cluster while rows i and j still
    # hold the pre-merge values:
    #   s_k = s_k - d(i, k) - d(j, k) + d(u, k)
    # The entries this leaves in slots i and j are meaningless; both slots
    # are overwritten below. The same applies to the variance sums.
    sums_ -= dm_[i]
    sums_ -= dm_[j]
    sums_ += row_d
    vsums_ -= var_[i]
    vsums_ -= var_[j]
    vsums_ += row_v

    # Write the merged cluster into row i, enforce zero diagonals, and
    # mirror row i into column i.
    dm_[i] = row_d
    var_[i] = row_v
    dm_[i, i] = 0.0
    var_[i, i] = 0.0
    dm_[:, i] = dm_[i]
    var_[:, i] = var_[i]

    # Because two clusters have been merged into one, shrink the matrices
    # from (n, n) to (n - 1, n - 1): move the last row/column (index: n - 1)
    # to row/column j, exactly as in NJ.
    n_1 = n - 1
    dm_[j] = dm_[n_1]
    dm_[:, j] = dm_[:, n_1]
    var_[j] = var_[n_1]
    var_[:, j] = var_[:, n_1]

    # Also move the last sums to j.
    sums_[j] = sums_[n_1]
    vsums_[j] = vsums_[n_1]

    # Then recompute the merged cluster's sums from its finished row.
    sums_[i] = dm_[i, :n_1].sum()
    vsums_[i] = var_[i, :n_1].sum()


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
