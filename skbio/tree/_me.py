# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

r"""Minimum evolution phylogenetic methods.

This submodule implements algorithms for distance-based phylogenetic inference and
refinement under the minimum evolution (ME) criterion. They were originally introduced
in:

    Desper, R., & Gascuel, O. (2002). Fast and accurate phylogeny reconstruction
    algorithms based on the minimum-evolution principle. J Comput Biol, 9(5), 687-705.

    Hordijk, W., & Gascuel, O. (2005). Improving the efficiency of SPR moves in
    phylogenetic tree search methods based on maximum likelihood. Bioinformatics,
    21(24), 4338-4347.

    Lefort, V., Desper, R., & Gascuel, O. (2015). FastME 2.0: a comprehensive,
    accurate, and fast distance-based phylogeny inference program. Mol Biol Evol,
    32(10), 2798-2800.

The implemented algorithms are:

    De novo reconstruction of phylogenetic trees using an agglomerative clustering
    strategy that iteratively inserts new taxa into a growing tree:

    1. GME: Greedy minimum evolution (using an OLS framework).
    2. BME: Balanced minimum evolution (using a balanced framework).

    Rearrangement of existing phylogenetic trees to improve optimality:

    3. FastNNI: nearest neighbor interchange (NNI) using an OLS framework.
    4. BNNI: nearest neighbor interchange (NNI) using a balanced framework.
    5. OLS SPR: subtree pruning and regrafting (SPR) using an OLS framework.
    6. BSPR: subtree pruning and regrafting (SPR) using a balanced framework.

***

These algorithms share the same mathematical foundations with the algorithms provided
by the FastME package:

    1. GME: `-m O -w O`
    2. BME: `-m B -w B`
    3. GME with FastNNI: `-m O -w O -n O`
    4. BME with BNNI: `-m B -w B -n B`
    5. BME with SPR: `-m B -w B -s`

The algorithms implemented here were designed from scratch based on the original papers.
Multiple optimization strategies—including the flattened tree array representation and
parallelization framework described in Tapo & Zhu (2026)—were incorporated to make them
efficient:

    Tapo, C., & Zhu, Q. (2026). Parallel and scalable balanced minimum evolution
    algorithm for large-scale phylogenetic inference. GigaScience, 15, giag107.

***

Specifically, these algorithms use a flattened, incrementally maintained array data
structure to represent the tree topology.

In this 2-D array, rows represent nodes in the order of insertion into the tree,
with the root placed at row 0. There are four columns:

    0. Left child index, or 0 if a tip.
    1. Right child index, or taxon index if a tip.
    2. Parent index, or 0 if root.
    3. Sibling index, or 0 if root.

For example, a tree with four taxa: a, b, c and d is like:

      a
     / \
    b   x
       / \
      c   d

This tree can be represented by the following 2-D array:

    [[1, 2, 0, 0],  # a (root)
     [0, 1, 0, 2],  # b (tip)
     [3, 4, 0, 1],  # x (internal)
     [0, 2, 2, 4],  # c (tip)
     [0, 3, 2, 3]]  # d (tip)

In the agglomerative clustering methods, newly inserted taxa are appended to the end of
the tree array, therefore existing nodes except for the connection do not need to be
updated. In the rearrangement methods, all nodes stay still and only connections are
updated.

The average distances between subtrees (`adm`) are stored in a condensed 1-D float
array of length `N * (N - 1) // 2` representing the strict upper triangle (`u < v` in
node ID, row-major, matching SciPy's `squareform`), where `N` is the full node capacity
(`order.shape[0]` during tree building, or the tree size during rearrangement). Pair
`(u, v)` with `u < v` sits at `((u * (2 * N - 3 - u)) >> 1) - 1 + v`, with `u != v`
assumed throughout. This halves memory usage compared with a 2-D matrix and unifies
BME, FastNNI, BNNI, and SPR on a single layout.

***

A separate 1-D array stores node indices visited through a preorder traversal:

    [0, 1, 2, 3, 4]

In this example, the preorder is identical to the insertion order. But they can be
different in real calculation.

When a new taxon is inserted into the tree, or two existing branches are swapped, the
preorder array needs to be updated to reflect the change, and this operation is O(n).

The preorder array permits convenient location of all nodes within a clade, without
the need to traverse it. Therefore, it enables parallelization of per-node calculations
in addition to enhanced memory locality.

With the preorder array, one can easily look up the original node given its index.
However, the opposite is not possible. The tree building algorithms were designed not
to rely on the reverse lookup, whereas the tree rearrangement algorithms separately
maintains a reverse lookup table.

Meanwhile, postorder traversal is not involved in these algorithms. The original paper
used postorder in multiple situations. This is replaced with reverse preorder in the
algorithms here, as both orders suffice the parent-after-children pattern, which is all
the algorithms need. Therefore, maintaining a single preorder array is sufficient for
both top-down and bottom-up traversal.

"""

from heapq import heapify, heappop
import operator

import numpy as np

from skbio.tree import TreeNode
from ._c_me import (
    _insert_taxon,
    _swap_branches,
    _avgdist_taxon,
    _avgdist_taxon_p,
    _bal_avgdist_taxon,
    _bal_avgdist_taxon_p,
    _avgdist_d2_insert,
    _bal_avgdist_insert,
    _ols_lengths,
    _ols_lengths_d2,
    _bal_lengths,
    _ols_min_branch_d2,
    _ols_min_branch_d2_p,
    _bal_min_branch,
    _bal_min_branch_p,
    _avgdist_matrix,
    _avgdist_matrix_p,
    _bal_avgdist_matrix,
    _bal_avgdist_matrix_p,
    _avgdist_swap,
    _bal_avgdist_swap,
    _ols_all_swaps,
    _ols_corner_swaps,
    _bal_all_swaps,
    _spr_apply,
    _reindex_preorder,
    _bal_spr_search,
    _ols_spr_search,
    _get_num_threads,
    _clade_chunk,
    _bal_avgdist_chunk,
    _bal_update_spine,
    _bal_insert_plan,
    _bal_avgdist_flat,
    _bal_avgdist_nest,
    _calc_tacts,
    _calc_sizes,
    _calc_pairs,
    _calc_deeps,
)
from ._utils import _validate_dm, _validate_dm_and_tree
from skbio.stats.distance import DistanceMatrix


def gme(dm, neg_as_zero=True, **kwargs):
    r"""Perform greedy minimum evolution (GME) for phylogenetic reconstruction.

    .. versionadded:: 0.6.2

    .. versionchanged:: 0.6.3
        Computational efficiency significantly improved.

    .. versionchanged:: 0.7.5
        Computational efficiency improved. Parallelization is enabled by default.

    Parameters
    ----------
    dm : DistanceMatrix
        Input distance matrix containing distances between taxa. If ``dm`` is
        Fortran-contiguous, its transpose is used as a zero-copy C-contiguous view. If
        ``dm`` is stored in condensed form or has non-contiguous strides, a redundant
        C-contiguous copy is created automatically.
    neg_as_zero : bool, optional
        If True (default), convert negative branch lengths into zeros.

    Returns
    -------
    TreeNode
        Reconstructed phylogenetic tree.

    See Also
    --------
    bme
    nni
    spr
    nj

    Notes
    -----
    Greedy Minimum Evolution (GME) [1]_ is a distance-based algorithm for phylogenetic
    reconstruction. It utilizes the minimum evolution (ME) principle [2]_ for selecting
    a tree topology with the smallest sum of branch lengths, as calculated using an
    ordinary least squares (OLS) framework [3]_.

    GME is *O*\(*n*:sup:`2`) in time and *O*\(*n*) in space, making it a more scalable
    method than multiple alternatives (e.g., :func:`nj` and :func:`bme`). Therefore it
    is suitable for reconstructing very large phylogenetic trees.

    GME generates an unrooted tree with variable tip heights and potentially some
    negative branch lengths. The first taxon in the distance matrix is always placed as
    a child of the root node. See the notes of :func:`nj` for how to deal with unrooted
    trees and negative branch lengths.

    A GME-generated tree may be further improved by executing the FastNNI algorithm
    implemented in :func:`nni` (with ``balanced=False``).

    This algorithm is mathematically equivalent to the "TaxAdd_OLSME" method provided
    by the FastME program [4]_.

    .. note::
        This function was implemented following the original paper [1]_. It is not
        guaranteed that it will precisely mirror FastME's output. Although in practice
        it usually generates identical or equally optimal phylogenetic trees as FastME
        does.

    A similar but less scalable algorithm using the balanced instead of OLS framework
    is provided in :func:`bme`. This implementation shares the flattened tree array
    data structure and parallel optimization design introduced for :func:`bme` in [5]_.

    **Parallelization**

    This function utilizes parallelization to improve efficiency. By default, it starts
    to parallelize when the tree has grown to 4,000 taxa, a threshold that can be
    modified by setting the hidden parameter ``parallel`` (e.g., ``parallel=1000``).
    Setting it to ``True`` always enables parallelization regardless of tree size.
    Setting it to ``False`` disables parallelization completely. See also
    `this section <https://scikit.bio/install.html#parallelization>`_ on how to specify
    the number of threads to use for parallelization.

    **Floating-point precision**

    This algorithm natively supports float32 and float64 calculations without casting.
    The former has lower memory cost and faster runtime compared to the latter, at the
    cost of reduced precision. To control the floating-point precision, supply a
    distance matrix of the desired type (e.g.,
    ``gme(DistanceMatrix.read(file, dtype='float32'))``).

    References
    ----------
    .. [1] Desper, R., & Gascuel, O. (2002). Fast and accurate phylogeny reconstruction
       algorithms based on the minimum-evolution principle. J Comput Biol, 9(5),
       687-705.

    .. [2] Rzhetsky, A., & Nei, M. (1993). Theoretical foundation of the
       minimum-evolution method of phylogenetic inference. Mol Biol Evol, 10(5),
       1073-1095.

    .. [3] Cavalli-Sforza, L. L., & Edwards, A. W. (1967). Phylogenetic analysis.
       Models and estimation procedures. American journal of human genetics,
       19(3 Pt 1), 233.

    .. [4] Lefort, V., Desper, R., & Gascuel, O. (2015). FastME 2.0: a comprehensive,
       accurate, and fast distance-based phylogeny inference program. Mol Biol Evol,
       32(10), 2798-2800.

    .. [5] Tapo, C., & Zhu, Q. (2026). Parallel and scalable balanced minimum evolution
       algorithm for large-scale phylogenetic inference. GigaScience, 15, giag107.

    Examples
    --------
    Define a new distance matrix object describing the distances between five taxa:
    human, monkey, pig, rat, and chicken.

    >>> from skbio import DistanceMatrix
    >>> from skbio.tree import gme

    >>> dm = DistanceMatrix([[0, 0.02,  0.18,  0.34,  0.55],
    ...                      [0.02,  0, 0.19, 0.35,  0.55],
    ...                      [0.18, 0.19,  0,  0.34,  0.54],
    ...                      [0.34, 0.35,  0.34,  0,  0.62],
    ...                      [0.55,  0.55,  0.54,  0.62,  0]],
    ...                     ['human','monkey','pig','rat','chicken'])

    Perform Greedy Minimum Evolution (GME) and construct the minimum evolution tree
    representing the relationship between those taxa. This is returned as a TreeNode
    object.

    >>> tree = gme(dm)
    >>> print(tree.ascii_art())
              /-monkey
             |
             |          /-pig
             |---------|
    ---------|         |          /-rat
             |          \--------|
             |                    \-chicken
             |
              \-human

    """
    _validate_dm(dm)

    # ensure redundant, C-contiguous array for Cython kernels
    data = _prepare_dm(dm)

    # reconstruct tree topology and branch lengths using GME
    tree, lens = _gme(data, **kwargs)

    if neg_as_zero:
        lens[lens < 0] = 0

    return _to_treenode(tree, dm.ids, lens, unroot=True)


def bme(dm, neg_as_zero=True, **kwargs):
    r"""Perform balanced minimum evolution (BME) for phylogenetic reconstruction.

    .. versionadded:: 0.6.3

    .. versionchanged:: 0.7.3
        Computational efficiency significantly improved. Parallelization is enabled by
        default.

    .. versionchanged:: 0.7.5
        Memory usage halved via condensed average distance matrix and computational
        efficiency further improved.

    Parameters
    ----------
    dm : DistanceMatrix
        Input distance matrix containing distances between taxa. If ``dm`` is
        Fortran-contiguous, its transpose is used as a zero-copy C-contiguous view. If
        ``dm`` is stored in condensed form or has non-contiguous strides, a redundant
        C-contiguous copy is created automatically.
    neg_as_zero : bool, optional
        If True (default), convert negative branch lengths into zeros.

    Returns
    -------
    TreeNode
        Reconstructed phylogenetic tree.

    See Also
    --------
    gme
    nni
    spr
    nj

    Notes
    -----
    Balanced Minimum Evolution (BME) [1]_ is a refinement of the distance-based minimum
    evolution problem where the average distances between subtrees are independent of
    the sizes of the subtrees. This is referred to as a balanced (or simply BME)
    framework [2]_, as in contrast to the OLS framework used by GME (:func:`gme`). The
    BME problem aims to find a tree topology that minimizes the balanced tree length:

    .. math::

       L(T) = \sum 2^{1-p_{i,j}(T)} d_{i,j}

    In which :math:`d_{i,j}` is the distance between each pair of taxa :math:`i` and
    :math:`j` in the input distance matrix. :math:`p_{i,j}(T)` is the number of
    branches along the path connecting the two taxa in the output tree :math:`T`.

    This function is a redesigned, parallel implementation [4]_ of the original BME
    algorithm described in [1]_. It is an additive heuristic algorithm that iteratively
    grows a tree by inserting taxa while minimizing the balanced tree length at each
    step. This process is similar to GME, but uses the balanced framework. It is
    mathematically equivalent to the "TaxAdd_BalME" method provided by FastME [3]_. It
    has an average case time complexity of *O*\(*n*:sup:`2` log(*n*)) and a worst case
    of *O*\(*n*:sup:`3`), and its space complexity is *O*\(*n*:sup:`2`).

    .. note::
        This function was implemented following the original paper [1]_. It is not
        guaranteed that it will precisely mirror FastME's output. Although in practice
        it usually generates identical or equally optimal phylogenetic trees as FastME
        does.

    BME generates an unrooted tree with variable tip heights and potentially some
    negative branch lengths. The first taxon in the distance matrix is always placed as
    a child of the root node. See the notes of :func:`nj` for how to deal with unrooted
    trees and negative branch lengths.

    A BME-generated tree may be further improved by executing the BNNI algorithm
    implemented in :func:`nni` (with ``balanced=True``).

    **Parallelization**

    This function utilizes parallelization to improve efficiency. By default, it starts
    to parallelize when the tree has grown to 500 taxa, an empirically determined
    threshold that can be modified by setting the hidden parameter ``parallel`` (e.g.,
    ``parallel=100``). Setting it to ``True`` always enables parallelization regardless
    of tree size. Setting it to ``False`` disables parallelization completely. See also
    `this section <https://scikit.bio/install.html#parallelization>`_ on how to specify
    the number of threads to use for parallelization.

    **Floating-point precision**

    This algorithm natively supports float32 and float64 calculations without casting.
    The former has half memory cost and moderately faster runtime compared to the
    latter, at the cost of reduced precision. To control the floating-point precision,
    simply supply a distance matrix of the desired type (e.g.,
    ``bme(DistanceMatrix.read(file, dtype='float32'))``).

    References
    ----------
    .. [1] Desper, R., & Gascuel, O. (2002). Fast and accurate phylogeny reconstruction
       algorithms based on the minimum-evolution principle. J Comput Biol, 9(5),
       687-705.

    .. [2] Pauplin, Y. (2000). Direct calculation of a tree length using a distance
       matrix. J Mol Evol, 51, 41-47.

    .. [3] Lefort, V., Desper, R., & Gascuel, O. (2015). FastME 2.0: a comprehensive,
       accurate, and fast distance-based phylogeny inference program. Mol Biol Evol,
       32(10), 2798-2800.

    .. [4] Tapo, C., & Zhu, Q. (2026). Parallel and scalable balanced minimum evolution
       algorithm for large-scale phylogenetic inference. GigaScience, 15, giag107.

    Examples
    --------
    Define a new distance matrix object describing the distances between five taxa:
    human, monkey, pig, rat, and chicken.

    >>> from skbio import DistanceMatrix
    >>> from skbio.tree import bme

    >>> dm = DistanceMatrix([[0, 0.02,  0.18,  0.34,  0.55],
    ...                      [0.02,  0, 0.19, 0.35,  0.55],
    ...                      [0.18, 0.19,  0,  0.34,  0.54],
    ...                      [0.34, 0.35,  0.34,  0,  0.62],
    ...                      [0.55,  0.55,  0.54,  0.62,  0]],
    ...                     ['human','monkey','pig','rat','chicken'])

    Perform Balanced Minimum Evolution (BME) and construct the minimum evolution tree
    representing the relationship between those taxa. This is returned as a TreeNode
    object.

    >>> tree = bme(dm)
    >>> print(tree.ascii_art())
              /-monkey
             |
             |          /-pig
             |---------|
    ---------|         |          /-rat
             |          \--------|
             |                    \-chicken
             |
              \-human

    """
    _validate_dm(dm)

    # ensure redundant, C-contiguous array for Cython kernels
    data = _prepare_dm(dm)

    # reconstruct tree topology and branch lengths using BME
    tree, lens = _bme(data, **kwargs)

    if neg_as_zero:
        lens[lens < 0] = 0

    return _to_treenode(tree, dm.ids, lens, unroot=True)


def nni(tree, dm, balanced=True, neg_as_zero=True, tol=1e-7, **kwargs):
    r"""Perform nearest neighbor interchange (NNI) to improve a phylogenetic tree.

    .. versionadded:: 0.6.2

    .. versionchanged:: 0.6.3
        Computational efficiency significantly improved.

    .. versionchanged:: 0.7.5
        Memory usage halved via condensed average distance matrix, computational
        efficiency significantly improved, parallelization enabled by default, and
        convergence tolerance ``tol`` added.

    Parameters
    ----------
    tree : TreeNode
        Input phylogenetic tree to be rearranged.
    dm : DistanceMatrix
        Input distance matrix containing distances between taxa. If ``dm`` is
        Fortran-contiguous, its transpose is used as a zero-copy C-contiguous view. If
        ``dm`` is stored in condensed form or has non-contiguous strides, a redundant
        C-contiguous copy is created automatically.
    balanced : bool, optional
        Use the OLS framework (False) or the balanced framework (True, default).
    neg_as_zero : bool, optional
        If True (default), convert negative branch lengths into zeros.
    tol : float, optional
        Convergence tolerance (default: ``1e-7``). Swaps are performed while the
        best candidate swap reduces total tree length by more than ``tol``. Must be
        non-negative.

    Returns
    -------
    TreeNode
        Rearranged phylogenetic tree.

    See Also
    --------
    spr
    bme
    gme
    nj
    bionj

    Notes
    -----
    Nearest neighbor interchange (NNI) is a method for tree rearrangement aiming at
    optimizing a given tree topology according to certain criteria. It iteratively
    swaps neighboring branches that could result in a better tree, until no such swaps
    remain in the optimized tree.

    This function performs NNI for the minimum evolution (ME) problem on phylogenetic
    trees. The implementation is based on [1]_ and shares the flattened tree array data
    structure and optimization framework described for :func:`bme` in [3]_. Two versions
    of the method are provided: the FastNNI algorithm (``balanced=False``) based on an
    ordinary least squares (OLS) framework (see also :func:`gme`) and the BNNI
    algorithm (``balanced=True``) based on a balanced framework (see also :func:`bme`).
    The former is more scalable than the latter.

    .. note::
        The FastNNI and BNNI algorithms are mathematically equivalent to the "NNI_OLS"
        and "NNI_BalME" methods provided by the FastME program [2]_, respectively. This
        function was implemented following the original paper [1]_, and there is no
        guarantee that it will precisely mirror FastME's output. Although in practice
        it usually generates identical or equally optimal trees as FastME does.

    The set of taxa in the tree (accessible via :meth:`~TreeNode.subset`) must match
    those in the distance matrix. The tree may be rooted or unrooted, but it must be
    strictly bifurcating. One can apply :meth:`~TreeNode.is_bifurcating` to check if
    the tree is strictly bifurcating:

    .. code-block:: python

        tree.is_bifurcating(strict=True, include_self=False)

    If not, one can apply :meth:`~TreeNode.bifurcate` and :meth:`~TreeNode.prune` to
    convert the tree into a bifurcating one.

    A special case is when the root node itself is a taxon (and it is connected to only
    one child), a format that can be generated by some phylogenetic analyses (e.g., by
    calling :meth:`~TreeNode.root_at` on a tip). This format is currently unsupported
    by this function. One needs to reroot the tree in such a case.

    The output tree is unrooted, with the first taxon in the distance matrix placed as
    a child of the root node. Branch lengths are assigned according to the framework of
    choice. See also :func:`nj` regarding rooting an unrooted tree and dealing with
    potential negative branch lengths.

    **Parallelization**

    This function utilizes parallelization to improve efficiency. By default, it runs
    in parallel when the input tree has at least 500 taxa, a threshold that can be
    modified by setting the hidden parameter ``parallel`` (e.g., ``parallel=100``).
    Setting it to ``True`` always enables parallelization regardless of tree size.
    Setting it to ``False`` disables parallelization completely. See also
    `this section <https://scikit.bio/install.html#parallelization>`_ on how to specify
    the number of threads to use for parallelization.

    **Floating-point precision**

    This algorithm natively supports float32 and float64 calculations without casting.
    The former has half memory cost and faster runtime compared to the latter, at the
    cost of reduced precision. To control the floating-point precision, supply a
    distance matrix of the desired type (e.g.,
    ``nni(tree, DistanceMatrix.read(file, dtype='float32'))``).

    References
    ----------
    .. [1] Desper, R., & Gascuel, O. (2002). Fast and accurate phylogeny reconstruction
       algorithms based on the minimum-evolution principle. J Comput Biol, 9(5),
       687-705.

    .. [2] Lefort, V., Desper, R., & Gascuel, O. (2015). FastME 2.0: a comprehensive,
       accurate, and fast distance-based phylogeny inference program. Mol Biol Evol,
       32(10), 2798-2800.

    .. [3] Tapo, C., & Zhu, Q. (2026). Parallel and scalable balanced minimum evolution
       algorithm for large-scale phylogenetic inference. GigaScience, 15, giag107.

    Examples
    --------
    >>> from skbio import DistanceMatrix, TreeNode
    >>> from skbio.tree import nni

    Define a distance matrix describing the distances between five taxa.

    >>> dm = DistanceMatrix([[0, 0.02,  0.18,  0.34,  0.55],
    ...                      [0.02,  0, 0.19, 0.35,  0.55],
    ...                      [0.18, 0.19,  0,  0.34,  0.54],
    ...                      [0.34, 0.35,  0.34,  0,  0.62],
    ...                      [0.55,  0.55,  0.54,  0.62,  0]],
    ...                     ['human','monkey','pig','rat','chicken'])

    Provide a tree to be rearranged. The tree must be bifurcating. Branches lengths are
    not required.

    >>> tree = TreeNode.read(["((human,chicken),(rat,monkey),pig);"])
    >>> print(tree.ascii_art())
                        /-human
              /--------|
             |          \-chicken
             |
    ---------|          /-rat
             |---------|
             |          \-monkey
             |
              \-pig

    Perform nearest neighbor interchange (NNI). This will rearrange tree topology to
    better approach the minimum evolution criterion.

    >>> tree = nni(tree, dm)
    >>> print(tree.ascii_art())
                        /-pig
              /--------|
             |         |          /-chicken
             |          \--------|
    ---------|                    \-rat
             |
             |--monkey
             |
              \-human

    Besides rearranging tree topology, estimated branch lengths are assigned to the
    tree.

    >>> rat = tree.find('rat')
    >>> print(rat.length)
    0.20875

    """
    _validate_dm_and_tree(dm, tree)
    tol = _parse_tol(tol)

    # ensure redundant, C-contiguous array for Cython kernels
    data = _prepare_dm(dm)

    # generate tree array
    taxa = dm.ids
    tree = _root_from_treenode(tree, taxa)
    order = np.arange(tree.shape[0], dtype=int)

    # allocate lengths
    lens = np.empty(len(tree), dtype=dm.dtype)

    # perform BNNI or FastNNI
    func = _bnni if balanced else _fastnni
    func(data, tree, order, lens, tol=tol, **kwargs)

    if neg_as_zero:
        lens[lens < 0] = 0

    # generate TreeNode object
    return _to_treenode(tree, taxa, lens, unroot=True)


def spr(tree, dm, balanced=True, neg_as_zero=True, tol=1e-7, **kwargs):
    r"""Perform subtree pruning and regrafting (SPR) to improve a phylogenetic tree.

    .. versionadded:: 0.7.5

    Parameters
    ----------
    tree : TreeNode
        Input phylogenetic tree to be rearranged.
    dm : DistanceMatrix
        Input distance matrix containing distances between taxa. If ``dm`` is
        Fortran-contiguous, its transpose is used as a zero-copy C-contiguous view. If
        ``dm`` is stored in condensed form or has non-contiguous strides, a redundant
        C-contiguous copy is created automatically.
    balanced : bool, optional
        Use the OLS framework (False) or the balanced framework (True, default).
    neg_as_zero : bool, optional
        If True (default), convert negative branch lengths into zeros.
    tol : float, optional
        Convergence tolerance (default: ``1e-7``). Moves are performed while the
        best candidate SPR move reduces total tree length by more than ``tol``. Must
        be non-negative.

    Returns
    -------
    TreeNode
        Rearranged phylogenetic tree.

    See Also
    --------
    nni
    bme
    gme
    nj
    bionj

    Notes
    -----
    Subtree pruning and regrafting (SPR) rearranges a phylogenetic tree by detaching
    (pruning) a subtree and reattaching (regrafting) it onto another branch of the
    remaining tree. Because SPR explores a much larger neighborhood than nearest
    neighbor interchange (:func:`nni`), it often escapes local optima and yields
    shorter, more accurate trees.

    This function performs steepest-descent SPR under the minimum evolution (ME)
    criterion. Two frameworks are supported:

    * **Balanced SPR (BSPR, ``balanced=True``)**: minimizes balanced tree length
      (BME), following the algorithm of [1]_ as implemented in FastME 2.0 [2]_.
    * **OLS SPR (``balanced=False``)**: minimizes ordinary least squares (OLS) tree
      length using exact taxon-count updates and Desper & Gascuel's OLS NNI step
      formula [3]_.

    Each iteration computes the subtree average distance matrix and evaluates all
    :math:`O(n^2)` candidate SPR moves in :math:`O(1)` time per move, yielding
    :math:`O(kn^2)` time complexity for :math:`k` accepted moves and :math:`O(n^2)`
    memory without materializing a move-weight matrix. Although [4]_ focuses on
    :func:`bme`, this implementation builds on the same flattened tree array
    representation and parallelization architecture introduced there.

    .. note::
        With ``balanced=True``, this algorithm is mathematically equivalent to the
        "SPR" search in FastME 2.0 [2]_. This implementation was written from scratch
        based on [1]_ and [2]_, and while it typically produces identical or equally
        optimal trees as FastME, tie-breaking or stopping tolerance differences may
        occasionally lead to different local optima.

    The set of taxa in the tree (accessible via :meth:`~TreeNode.subset`) must match
    those in the distance matrix. The tree may be rooted or unrooted, but it must be
    strictly bifurcating. One can apply :meth:`~TreeNode.is_bifurcating` to check if
    the tree is strictly bifurcating:

    .. code-block:: python

        tree.is_bifurcating(strict=True, include_self=False)

    If not, one can apply :meth:`~TreeNode.bifurcate` and :meth:`~TreeNode.prune` to
    convert the tree into a bifurcating one.

    A special case is when the root node itself is a taxon (and it is connected to only
    one child), a format that can be generated by some phylogenetic analyses (e.g., by
    calling :meth:`~TreeNode.root_at` on a tip). This format is currently unsupported
    by this function. One needs to reroot the tree in such a case.

    The output tree is unrooted, with the first taxon in the distance matrix placed as
    a child of the root node. Branch lengths are assigned according to the framework of
    choice. See also :func:`nj` regarding rooting an unrooted tree and dealing with
    potential negative branch lengths.

    **Parallelization**

    This function utilizes parallelization to improve efficiency. By default, it runs
    in parallel when the input tree has at least 500 taxa, a threshold that can be
    modified by setting the hidden parameter ``parallel`` (e.g., ``parallel=100``).
    Setting it to ``True`` always enables parallelization regardless of tree size.
    Setting it to ``False`` disables parallelization completely. See also
    `this section <https://scikit.bio/install.html#parallelization>`_ on how to specify
    the number of threads to use for parallelization.

    **Floating-point precision**

    This algorithm natively supports float32 and float64 calculations without casting.
    The former has half memory cost and faster runtime compared to the latter, at the
    cost of reduced precision. To control the floating-point precision, supply a
    distance matrix of the desired type (e.g.,
    ``spr(tree, DistanceMatrix.read(file, dtype='float32'))``).

    References
    ----------
    .. [1] Hordijk, W., & Gascuel, O. (2005). Improving the efficiency of SPR moves in
       phylogenetic tree search methods based on maximum likelihood. Bioinformatics,
       21(24), 4338-4347.

    .. [2] Lefort, V., Desper, R., & Gascuel, O. (2015). FastME 2.0: a comprehensive,
       accurate, and fast distance-based phylogeny inference program. Mol Biol Evol,
       32(10), 2798-2800.

    .. [3] Desper, R., & Gascuel, O. (2002). Fast and accurate phylogeny reconstruction
       algorithms based on the minimum-evolution principle. J Comput Biol, 9(5),
       687-705.

    .. [4] Tapo, C., & Zhu, Q. (2026). Parallel and scalable balanced minimum evolution
       algorithm for large-scale phylogenetic inference. GigaScience, 15, giag107.

    Examples
    --------
    >>> from skbio import DistanceMatrix, TreeNode
    >>> from skbio.tree import spr

    Define a distance matrix describing the distances between five taxa.

    >>> dm = DistanceMatrix([[0, 0.02,  0.18,  0.34,  0.55],
    ...                      [0.02,  0, 0.19, 0.35,  0.55],
    ...                      [0.18, 0.19,  0,  0.34,  0.54],
    ...                      [0.34, 0.35, 0.34,  0,  0.62],
    ...                      [0.55, 0.55, 0.54, 0.62,  0]],
    ...                     ['human','monkey','pig','rat','chicken'])

    Provide a tree to be rearranged. The tree must be bifurcating. Branch lengths are
    not required.

    >>> tree = TreeNode.read(["((human,chicken),(rat,monkey),pig);"])
    >>> print(tree.ascii_art())
                        /-human
              /--------|
             |          \-chicken
             |
    ---------|          /-rat
             |---------|
             |          \-monkey
             |
              \-pig

    Perform subtree pruning and regrafting (SPR). This will rearrange tree topology to
    better approach the minimum evolution criterion.

    >>> tree = spr(tree, dm)
    >>> print(tree.ascii_art())
              /-monkey
             |
             |                    /-rat
             |          /--------|
    ---------|---------|          \-chicken
             |         |
             |          \-pig
             |
              \-human

    Besides rearranging tree topology, estimated branch lengths are assigned to the
    tree.

    >>> rat = tree.find('rat')
    >>> print(rat.length)
    0.20875

    """
    _validate_dm_and_tree(dm, tree)
    tol = _parse_tol(tol)

    # ensure redundant, C-contiguous array for Cython kernels
    data = _prepare_dm(dm)

    # generate tree array
    taxa = dm.ids
    tree = _root_from_treenode(tree, taxa)
    order = np.arange(tree.shape[0], dtype=int)

    # allocate lengths
    lens = np.empty(len(tree), dtype=dm.dtype)

    # perform BSPR or OLS SPR
    _spr(data, tree, order, lens, balanced=balanced, tol=tol, **kwargs)

    if neg_as_zero:
        lens[lens < 0] = 0

    # generate TreeNode object
    return _to_treenode(tree, taxa, lens, unroot=True)


def _gme(dm, parallel=4000, factor=4):
    r"""Perform greedy minimum evolution (GME) for phylogenetic reconstruction.

    Parameters
    ----------
    dm : ndarray of float of shape (m, m)
        Input distance matrix containing distances between taxa.
    parallel : bool or int
        Whether to parallelize (bool) and from how many taxa in the tree to start
        parallelization (int, default: 4000).
    factor : int
        During parallelization, the program will try to partition the tree into chunks
        of available thread count multiplied by this number. Default is 4.

    Returns
    -------
    tree : ndarray of int of shape (2m - 3, 4)
        Reconstructed tree topology by GME.
    lens : ndarray of float of shape (2m - 3,)
        Estimated branch lengths by OLS.

    Notes
    -----
    The GME algorithm involves growing an unrooted tree by iteratively inserting taxa.
    In the beginning it initializes a triplet tree with the first three taxa:

          0
          |
          x
         / \
        1   2

    Taxon 0 is placed at the root position, with its unique descendant x serving as
    connector for taxa 1 and 2 as its left and right children. Next, taxon 3 will
    be inserted into a branch that suffices the minimum evolution criterion. Let's say
    the branch connecting x and 2. The tree becomes:

          0
          |
          x
         / \
        1   y
           / \
          2   3

    So on so forth until all taxa are included in the tree.

    Finally, branch lengths are estimated using an ordinary least squares (OLS)
    framework.

    ---

    This implementation uses an array-based tree structure to improve efficiency. See
    top of this file for details of this structure. Basically, the root node (taxon
    0) is omitted, making the tree strictly binary. Instead, the unique descendant (x)
    is now treated as the root and marked with taxon 0:

          0
         / \
        1   y
           / \
          2   3

    The root is always the first row in the tree array. Other nodes are appended to the
    tree array in the same order as they are added to the tree.

    ---

    For an input distance matrix with m taxa, the output tree will have 2m - 3 nodes.
    This memory space is pre-allocated to improve efficiency. The algorithm doesn't
    remake arrays during iteration, but repeatedly uses the already allocated space.
    During an iteration involving x nodes, the first x positions of each array are
    occupied, while the remaining positions are disregarded. There is no need to reset
    array values after each iteration.

    Since they are created de novo, all arrays are C-contiguous. This permits further
    optimization in the Cython code.

    """
    dtype = dm.dtype

    # number of taxa in the input distance matrix
    m = dm.shape[0]

    # number of nodes in the final tree (note: taxon 0 is at root)
    n = 2 * m - 3

    # Crossover point between serial and parallel phases.
    threads, parallel, factor = _parse_parallel(parallel, factor)
    if threads <= 1 or not parallel:
        par_th = m
    else:
        par_th = min(max(3, parallel), m)

    # tree topology
    tree = np.empty((n, 4), dtype=int)
    tree[:3] = [
        [1, 2, 0, 0],  # 0: root
        [0, 1, 0, 2],  # 1: left child
        [0, 2, 0, 1],  # 2: right child
    ]

    # node indices in preorder
    order = np.empty(n, dtype=int)
    order[:3] = [0, 1, 2]

    # number of taxa (i.e., tips) descending from each node (=1 if a tip).
    # NOTE: "tact" is an abbr for "taxon count".
    tacts = np.full(n, -1, dtype=int)
    tacts[:3] = [2, 1, 1]

    # average distances between distant-2 subtrees
    ad2 = np.empty((2, n), dtype=dtype)
    ad2[1, 1] = dm[0, 1]
    ad2[1, 2] = dm[0, 2]
    ad2[0, 1] = ad2[0, 2] = dm[1, 2]
    ad2[1, 0] = ad2[0, 0] = 0

    # average distances from a taxon to each subtree
    adk = np.empty((2, n), dtype=dtype)

    # branch lengths or length changes
    lens = np.empty((n,), dtype=dtype)
    lens[0] = 0

    # scratch buffers for spine and sibling backup during `_avgdist_d2_insert`
    spine = np.empty(n, dtype=int)
    sibs = np.empty(n, dtype=int)
    sav_sp = np.empty(n, dtype=dtype)
    sav_sb = np.empty(n, dtype=dtype)
    d2_bufs = (spine, sibs, sav_sp, sav_sb)

    ### Phase 1: Serial ###
    for k in range(3, par_th):
        # Calculate lower subtree average distances from new taxon.
        _avgdist_taxon(adk, k, dm, tree, order, tacts)

        # Update upper subtree distances and find the minimum-length-change branch.
        itag = _ols_min_branch_d2(lens, ad2, adk, tree, order, tacts)
        size = tacts[order[itag]] * 2 - 1

        # Update average distances between distant-2 subtrees.
        _avgdist_d2_insert(ad2, itag, adk, tree, order, tacts, *d2_bufs)

        # Insert new taxon into tree.
        _insert_taxon(k, itag, size, tree, order)

    ### Phase 2: Parallel ###
    if par_th < m:
        enc = threads * factor
        clades = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        roots = np.empty(n, dtype=int)
        rlens = np.empty(n, dtype=dtype)
        skel = np.empty(n, dtype=int)
        n_act = 2 * par_th - 3

        for k in range(par_th, m):
            iroo, nchu, iskel = _clade_chunk(
                n_act, order, tacts, enc, clades, chunks, roots, skel, True
            )
            _avgdist_taxon_p(
                adk, k, dm, tree, order, tacts,
                clades, chunks, roots, skel, nchu, iskel,
            )
            itag = _ols_min_branch_d2_p(
                lens, ad2, adk, tree, order, tacts,
                clades, chunks, roots, rlens, iroo, nchu,
            )
            size = tacts[order[itag]] * 2 - 1
            _avgdist_d2_insert(ad2, itag, adk, tree, order, tacts, *d2_bufs, True)
            _insert_taxon(k, itag, size, tree, order)
            n_act += 2

    # Calculate branch lengths using an OLS framework.
    _ols_lengths_d2(lens, ad2, tree, tacts)

    return tree, lens


def _bme(dm, parallel=500, factor=10):
    r"""Perform balanced minimum evolution (BME) for phylogenetic reconstruction.

    Parameters
    ----------
    dm : ndarray of float of shape (m, m)
        Input distance matrix containing distances between taxa.
    parallel : bool or int
        Whether to parallelize (bool) and since how many taxa in the tree to start
        parallelization (int, default: 500).
    factor : int
        During parallelization, the program will try to partition the tree into chunks
        of available thread count multiplied by this number. Default is 10, a number
        empirically determined.

    Returns
    -------
    tree : ndarray of int of shape (2m - 3, 4)
        Reconstructed tree topology by BME.
    lens : ndarray of float of shape (2m - 3,)
        Estimated branch lengths by a balanced framework.

    Notes
    -----
    The BME algorithm resembles GME but uses a balanced instead of OLS framework.
    See :func:`_gme` for details of the latter.

    The main differences are: 1) BME requires a full matrix stored and iteratively
    updated, which is less efficient than GME in time and space. 2) BME doesn't rely
    on subtree sizes, which is simpler and more efficient than GME in individual
    calculations (but this cannot compensate for the former).

    ***

    This function utilizes parallelization. It is only worth to parallelize when the
    tree has grown beyond certain size. Therefore, this function implements a three-
    phase process:

    1. Serial processing for small trees.
    2. Parallelize the update of average distances between pairs of subtrees, which
       involve nested iterations and is the dominant part of the algorithm.
    3. Also parallelize flat iterations (taxon distances, branch search, and flat
       updates).

    """
    dtype = dm.dtype

    # numbers of taxa and nodes in the tree
    m = dm.shape[0]
    N = 2 * m - 3

    ### Determine parallelization plan. ###

    # To disable parallelization, set parallel=False or 0
    # To always enable parallelization, set parallel=True or 3

    # The iteration is divided into three phases:
    # - Phase 1: Serial.
    # - Phase 2: Parallelize the update of average distance between pairs of subtrees,
    #   which requires nested iterations. These calculations are between O(nlog(n))
    #   and O(n^2), and therefore the dominant part of the algorith.
    #   * If we assume a Yule process, the expected number of ancestor-descendant pairs
    #     is approximately 4n * ln(n), which is close to the number of calculations.
    # - Phase 3: Also parallelize flat iterations over all nodes (O(n)). These steps
    #   are not dominant but still cost non-negligible time.

    # The parameter `parallel` defines the threshold of current number of taxa (i.e.,
    # tips) in the tree that triggers parallelization (entering phase 2). Phase 3
    # (parallelizing O(n) taxon-distance, branch-search, and flat-update steps) starts
    # at 4x that threshold.

    # The default setting parallel=500 translates into: Enter phase 2 when the tree
    # has grown to 500 taxa (997 nodes). Enter phase 3 when tree has 2,000 taxa.

    # Number of threads available to OpenMP and validated parallel parameters.
    threads, parallel, factor = _parse_parallel(parallel, factor)

    # Crossover point between serial and parallel phases. When the tree has grown to
    # this number of taxa, parallelization becomes worth and is performed afterwards.

    # never parallelize
    if threads <= 1 or not parallel:
        nest_th = flat_th = m

    # parallelize beyond this taxon count
    else:
        nest_th = max(3, parallel)  # algorithm starts with 3 taxa
        flat_th = 4 * nest_th  # threshold for phase 3 (flat O(n) parallelization)
        nest_th = min(nest_th, m)  # cap by target tree size
        flat_th = min(flat_th, m)

    ### Allocate array space and initiate a 3-taxon tree. ###

    # tree topology (left, right, parent, sibling)
    tree = np.empty((N, 4), dtype=int)
    tree[:3] = [
        [1, 2, 0, 0],  # 0: root
        [0, 1, 0, 2],  # 1: left child
        [0, 2, 0, 1],  # 2: right child
    ]

    # node indices in preorder
    order = np.empty(N, dtype=int)
    order[:3] = [0, 1, 2]

    # number of nodes (tips and internal, incl. root) within each clade (i.e., size)
    sizes = np.empty(N, dtype=int)
    sizes[:3] = [3, 1, 1]

    # number of branches from each node to root (i.e., depth) (named as `deeps` to be
    # equal to other attributes in length)
    deeps = np.empty(N, dtype=int)
    deeps[:3] = [0, 1, 1]

    # average distances between all subtrees
    # (This is the dominant factor in BME, and what makes it more expensive than GME.)
    adm = np.empty(_cond_n(N), dtype=dtype)
    adm[0] = dm[0, 1]
    adm[1] = dm[0, 2]
    adm[N - 1] = dm[1, 2]

    # average distances from an added taxon (k) to each subtree (lower and upper).
    adk = np.empty((2, N), dtype=dtype)

    # Branch lengths or length changes. The latter is relative to the root (i.e., start
    # of preorder traversal). Therefore the first element is always zero.
    lens = np.empty(N, dtype=dtype)
    lens[0] = 0.0

    # intermediate
    diffs = np.empty(N, dtype=dtype)

    # ancestors of target (nodes from its parent to root in ascending order)
    ancs = np.empty(N, dtype=int)

    # condensed row offsets in `adm` representing individual ancestors
    ancx = np.empty(N, dtype=int)

    # Pre-calculate negative powers of 2 for quick lookup.
    # NOTE: The maximum number of branches connecting any two nodes (i.e., diameter) is
    # m (when tree is extremely skewed). Therefore m powers are sufficient.
    # NOTE: This method appears to be faster than calling the C function `ldexp` each
    # time. When m is large, the array may exceed cache size. However, the range of
    # powers that are actually used is often closer to log2(m) (balanced tree) than to
    # m (skewed tree). So lookup is often efficient.
    # NOTE: When l >= certain threshold, 2^(-l) effectively becomes 0 in floating-point
    # arithmetics. This threshold is 150 for float32 and 1075 for float64. So the array
    # has a large proportion of zeros at the right end.
    # NOTE: A potential optimization is to skip all calculations when path length goes
    # beyond the above thresholds. However, in a binary tree the max. path length is at
    # the logarithmic scale (more precisely, height ~= 4.31107 ln(n), according to
    # Devroye et al. Bull Math Biol. 2025). So path lengths in a tree of 100k taxa are
    # usually below 100, making this optimization unnecessary.
    npots = np.ldexp(dtype.type(1.0), -np.arange(m))

    ### Phase 1: Serial ###

    # group arguments to make it easier to write
    args1 = (adm, adk, tree)
    args2 = (order, sizes, deeps)

    # current number of nodes in the tree (n = 2 * k - 3)
    n = 3

    for k in range(3, nest_th):
        # Calculate balanced average distances from new taxon to existing subtrees.
        _bal_avgdist_taxon(n, k, dm, adk, tree, order)

        # Find the branch with minimum length change, into which the new taxon will be
        # inserted. Return value is the preorder index of the node under this branch.
        itag = _bal_min_branch(n, lens, *args1, order)

        # Update balanced average distance matrix between all subtrees.
        _bal_avgdist_insert(n, itag, *args1, *args2, diffs, npots, ancs, ancx)

        # Update tree topology with the inserted taxon.
        _insert_taxon(k, itag, sizes[order[itag]], tree, order)

        n += 2

    ### Phase 2: Parallel (nested only) ###

    if nest_th < m:
        # Expected number of chunks into which tree nodes will be evenly divided.
        # Per-chunk capacity = total number of nodes / this number. The actual chunk
        # count usually exceeds this number.
        enc = threads * factor

        # number of ancestor-descendant pairs (i.e., sum of depths) within each clade
        pairs = np.empty(N, dtype=int)
        _calc_pairs(n, tree, order, sizes, pairs)

        # segment bounds (nodes within each segment has the same level)
        segs = np.empty(N + 1, dtype=int)

        # level (number of branches ascending from target's parent) of each segment
        lvls = np.empty(N, dtype=int)

        # workload of clade under each segment start
        oops = np.empty(N, dtype=int)

        # chunk bounds in preorder
        # NOTE: The maximum number of chunks is n (i.e., one node per chunk), therefore
        # n + 1 boundaries are needed. The first bound must be 0.
        chunks = np.empty(N + 1, dtype=int)
        chunks[0] = 0

        # segment index at the beginning of each chunk
        chusegs = np.empty(N, dtype=int)
        chusegs[0] = 0

        args3 = (ancs, ancx, segs, lvls)

        for k in range(nest_th, flat_th):
            _bal_avgdist_taxon(n, k, dm, adk, tree, order)
            itag = _bal_min_branch(n, lens, *args1, order)
            tag = order[itag]
            size = sizes[tag]

            # Get the depth of target, which equals to the number of ancestors of it.
            deep = deeps[tag]

            # Navigate the tree from target upward to root to identify the "spine", to
            # calculate special values and intermediates
            _bal_insert_plan(n, itag, *args1, *args2, pairs, diffs, *args3, oops, True)

            # Distribute nodes into chunks such that they have roughly even workloads.
            nc = _bal_avgdist_chunk(
                n, itag, order, sizes, pairs, segs, lvls, oops, enc, chunks, chusegs
            )
            _bal_update_spine(tag, deep, sizes, pairs, ancs)
            lvls[deep] = -1  # do this for target clade

            # Update balanced average distance matrix through parallelization.
            _bal_avgdist_nest(
                itag, deep, adm, *args2, diffs, npots, *args3, nc, chunks, chusegs
            )

            _insert_taxon(k, itag, size, tree, order)
            n += 2

    ### Phase 3: Parallel (nested and flat) ###

    if flat_th < m:
        # index of node with minimum length change within each clade
        roots = np.empty(N, dtype=int)
        roots[0] = 0

        # minimum length change within each clade.
        rlens = np.empty(N, dtype=dtype)
        rlens[0] = 0

        # index of root that marks each clade
        clades = np.empty(N, dtype=int)

        # skeleton (upper tree) node IDs above parallel clades
        skel = np.empty(N, dtype=int)

        for k in range(flat_th, m):
            # Partition tree into balanced clade chunks shared by taxon distance and
            # branch search.
            iroo, nchu, iskel = _clade_chunk(
                n, order, sizes, enc, clades, chunks, roots, skel
            )
            _bal_avgdist_taxon_p(
                k, dm, adk, tree, order, sizes,
                clades, chunks, roots, skel, nchu, iskel,
            )

            # Find the branch with minimum length change (parallel, fusing `adku`).
            itag = _bal_min_branch_p(
                lens, *args1, order, sizes, clades, chunks, roots, rlens, iroo, nchu
            )
            tag = order[itag]
            size = sizes[tag]
            deep = deeps[tag]

            # Navigate the tree from target upward to root to identify the "spine", to
            # calculate special values and intermediates
            _bal_insert_plan(n, itag, *args1, *args2, pairs, diffs, *args3, oops, False)

            # Distribute nodes into chunks such that they have roughly even workloads.
            nc = _bal_avgdist_chunk(
                n, itag, order, sizes, pairs, segs, lvls, oops, enc, chunks, chusegs
            )
            _bal_update_spine(tag, deep, sizes, pairs, ancs)
            lvls[deep] = -1

            # Update balanced average distance matrix through parallelization (both flat
            # and nested).
            _bal_avgdist_flat(n, itag, size, order, adm, adk, diffs, deeps)
            _bal_avgdist_nest(
                itag, deep, adm, *args2, diffs, npots, *args3, nc, chunks, chusegs
            )

            _insert_taxon(k, itag, size, tree, order)
            n += 2

    ### Calculate branch lengths. ###

    _bal_lengths(lens, adm, tree)

    return tree, lens


def _fastnni(dm, tree, order, lens, tol=1e-7, parallel=500, factor=4):
    r"""Perform fast nearest neighbor interchange (FastNNI) on a tree.

    To improve the tree under the minimum evolution (ME) criterion using an OLS
    framework on a distance matrix between taxa.

    Parameters
    ----------
    dm : ndarray of float of shape (m, m)
        Input distance matrix containing distances between taxa.
    tree : ndarray of int of shape (2m - 3, 4)
        Input tree topology array, modified in place.
    order : ndarray of int of shape (2m - 3,)
        Preorder traversal array, modified in place.
    lens : ndarray of float of shape (2m - 3,)
        Output array for estimated branch lengths.
    tol : float
        Minimum decrease in total OLS tree length required to accept a swap
        (default: ``1e-7``).
    parallel : bool or int
        Whether to parallelize (bool) and minimum taxon count to enable
        parallelization (int, default: 500).
    factor : int
        During parallel matrix initialization, partition the tree into chunks of
        available thread count multiplied by this number (default: 4).

    Notes
    -----
    This algorithm was implemented following Section 2.2 and Appendix 4 of Desper and
    Gascuel (2002). Basically, it creates a full average distance matrix between all
    pairs of subtrees, evaluates all possible swaps, then iteratively performs swaps
    that lead to the maximum reduction of overall branch lengths. During this process,
    it needs to update the evaluation of the four corner branches after one branch is
    swapped.

    ---

    The swaps that can reduce overall branch length are stored in a heap. The paper
    suggests using a maxheap, but the following code uses Python's heapq which is a
    minheap. Therefore the length changes are negated (in contrast to `_bnni`). Each
    item in the heap is a tuple consisting of:

        0. Length change (negative; smaller is better)
        1. Corresponding node index
        2. Corresponding side (0: left, 1: right) of child to swap with sibling

    For example, (-0.15, 7, 1) means that swapping the right child and the sibling of
    node 7 will reduce the overall branch length by 0.15.

    Meanwhile, the length change of each node is stored in `lens`. For root and tips,
    this value is 0. For internal nodes, this value is negative or 0. Only negative
    values are stored in the heap. 0 means this node is not useful.

    Additionally, the side information is stored in `sides`.

    When a swap is updated, the new length change (if negative) is pushed into the
    heap, but the old length change won't be deleted from the heap (which would be
    inefficient as O(n)). Instead, a "lazy deletion" mechanism is adopted: When the
    negative-most swap is popped out of the heap, it is checked against the stored
    length change (in `lens`) and side (in `sides`). If they don't match, then
    it means that it is outdated and should be skipped. Otherwise, it is considered
    relevant and the swap will be performed.

    TODO: heapq is a Python module and may not be efficient. Tests showed that the
    code isn't significantly faster than a naive `np.argmax` on then entire `lens`.
    Consider optimization.

    TODO: It should be feasible to rely on `order` alone without `index`, which will
    save multiple O(n) operations (see `_swap_branches` for details). Implementation
    will be less straightforward compared with `_gme` and `_bme`. This is because
    branch length changes are associated with original nodes, not preorder. Updating
    preorder will change this association. A workaround is to track the preorder of
    a node via an O(n) search during each iteration, which should be cheaper than the
    current method (updating `index` via memory reads / writes).

    """
    dtype = dm.dtype
    m = dm.shape[0]
    n = tree.shape[0]

    threads, parallel, factor = _parse_parallel(parallel, factor)
    use_par = bool(parallel) and threads > 1 and m >= parallel

    # preorder index
    index = np.empty(n, dtype=int)
    index[order] = np.arange(n)

    # taxon counts
    tacts = np.empty(n, dtype=int)
    _calc_tacts(n, tree, order, tacts)

    # child side (left: 0, right: 1) of each node to swap
    sides = np.empty(n, dtype=int)

    # intermediate array
    stack = np.empty(n, dtype=int)

    # Calculate average distances between all pairs of subtrees.
    adm = np.empty(_cond_n(n), dtype=dtype)
    if use_par:
        clades = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        roots = np.empty(n, dtype=int)
        skel = np.empty(n, dtype=int)
        iroo, nchu, iskel = _clade_chunk(
            n, order, tacts, threads * factor, clades, chunks, roots, skel, True
        )
        _avgdist_matrix_p(
            adm, dm, tree, order, index, tacts,
            clades, chunks, roots, skel, iroo, nchu, iskel,
        )
    else:
        _avgdist_matrix(adm, dm, tree, order, tacts)

    # Calculate initial OLS branch lengths and total tree length in float64.
    best_L = _ols_lengths(lens, adm, tree, tacts)

    # Calculate length changes of all possible swaps (separate from branch `lens`).
    gains = np.empty(n, dtype=dtype)
    _ols_all_swaps(gains, adm, tree, tacts, sides)

    # Create a heap that stores negative length changes and their nodes and sides.
    heap = [(gains[i], i, sides[i]) for i in np.flatnonzero(gains)]
    heapify(heap)

    # Iteratively swap branches until no swap reduces tree length by more than `tol`.
    # Note: `_ols_swap` omits the 0.5 factor, so `-L` is twice the actual reduction.
    tol2 = 2.0 * tol
    while heap:
        # Pop the swap that reduces the most length.
        L, target, side = heappop(heap)

        if float(L) >= -tol2:
            break

        # Skip if this swap is outdated.
        if L != gains[target] or side != sides[target]:
            continue

        # Reset this swap.
        gains[target] = 0

        # Swap the branches in the tree.
        _swap_branches(target, side, tree, order, index, stack, tacts=tacts)

        # Update average distances after swapping.
        _avgdist_swap(index[target], side, adm, tree, order, tacts, use_par)

        # Verify strict objective decrease > tol; roll back via self-inverse swap if
        # floating-point rounding produced a spurious gain.
        new_L = _ols_lengths(lens, adm, tree, tacts)
        if not (best_L - new_L > tol):
            _swap_branches(target, side, tree, order, index, stack, tacts=tacts)
            _avgdist_swap(index[target], side, adm, tree, order, tacts, use_par)
            _ols_lengths(lens, adm, tree, tacts)
            break
        best_L = new_L

        # Update length reductions of swaps of the four corner branches.
        _ols_corner_swaps(target, heap, gains, adm, tree, tacts, sides)


def _bnni(dm, tree, order, lens, tol=1e-7, parallel=500, factor=4):
    r"""Perform balanced nearest neighbor interchange (BNNI) on a tree.

    To improve the tree under the balanced minimum evolution (BME) criterion given a
    distance matrix between taxa.

    Parameters
    ----------
    dm : ndarray of float of shape (m, m)
        Input distance matrix containing distances between taxa.
    tree : ndarray of int of shape (2m - 3, 4)
        Input tree topology array, modified in place.
    order : ndarray of int of shape (2m - 3,)
        Preorder traversal array, modified in place.
    lens : ndarray of float of shape (2m - 3,)
        Output array for estimated branch lengths.
    tol : float
        Minimum decrease in total balanced tree length required to accept a swap
        (default: ``1e-7``).
    parallel : bool or int
        Whether to parallelize (bool) and minimum taxon count to enable
        parallelization (int, default: 500).
    factor : int
        During parallel matrix initialization, partition the tree into chunks of
        available thread count multiplied by this number (default: 4).

    Notes
    -----
    Implemented according to Section 3.2 and Appendix 5 of Desper and Gascuel (2002).
    Basically, BNNI is similar to FastNNI (see `_fastnni`), but it needs to update
    more than the four corner branches after each swap, as balanced average distances
    are dependent on the topology of the tree.

    ---

    The original paper doesn't explain how to store and update positive swaps. Because
    a large proportion of swaps need to be re-evaluated during every iteration, one
    would expect that a heap structure as suggested for the FastNNI algorithm may not
    be efficient. The current code simply stores all swaps (positive or not) and runs
    `np.argmax` on all of them during each iteration.

    """
    dtype = dm.dtype
    m = dm.shape[0]
    n = tree.shape[0]

    threads, parallel, factor = _parse_parallel(parallel, factor)
    use_par = bool(parallel) and threads > 1 and m >= parallel

    # preorder index
    index = np.empty(n, dtype=int)
    index[order] = np.arange(n)

    # node counts
    sizes = np.empty(n, dtype=int)
    _calc_sizes(n, tree, order, sizes)

    # node depths
    deeps = np.empty(n, dtype=int)
    _calc_deeps(n, tree, order, deeps)

    # Identify all internal branches (those above nodes that are not tips or root).
    # The association between nodes and internal branches are fixed, no matter how tree
    # is swapped.
    # For a tree with m taxa (including root), there should be m - 3 internal branches.
    nodes = np.flatnonzero(tree[1:, 0]) + 1
    nb = nodes.shape[0]

    # overall tree length reduction (larger is better)
    gains = np.zeros(nb, dtype=dtype)

    # child side (left: 0, right: 1) of each node to swap
    sides = np.empty(nb, dtype=int)

    # Calculate balanced average distances between all pairs of subtrees.
    adm = np.empty(_cond_n(n), dtype=dtype)
    if use_par:
        clades = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        roots = np.empty(n, dtype=int)
        skel = np.empty(n, dtype=int)
        iroo, nchu, iskel = _clade_chunk(
            n, order, sizes, threads * factor, clades, chunks, roots, skel
        )
        _bal_avgdist_matrix_p(
            adm, dm, tree, order, index, sizes,
            clades, chunks, roots, skel, iroo, nchu, iskel,
        )
    else:
        _bal_avgdist_matrix(adm, dm, tree, order, sizes)

    # Pre-calculate negative powers of 2.
    npots = np.ldexp(dtype.type(1.0), -np.arange(m))

    diffs = np.empty(n, dtype=dtype)
    stack = np.empty(n, dtype=int)
    ancx = np.empty(n, dtype=int)
    lvls = np.empty(n, dtype=int)

    # Calculate initial balanced branch lengths and total tree length in float64.
    best_L = _bal_lengths(lens, adm, tree)

    # Iteratively swap branches until no swap reduces tree length by more than `tol`.
    # Note: `_bal_all_swaps` omits the 0.25 factor, so `gains` is 4x actual reduction.
    tol4 = 4.0 * tol
    while nb:
        # Calculate length reductions of all possible swaps.
        _bal_all_swaps(gains, sides, nodes, adm, tree, use_par)

        # Find the swap with the maximum length reduction, and stop if <= 4 * tol.
        branch = gains.argmax()
        if float(gains[branch]) <= tol4:
            break
        target, side = nodes[branch], sides[branch]

        # Swap the branches in the tree.
        _swap_branches(
            target, side, tree, order, index, stack, sizes=sizes, deeps=deeps
        )

        # Update balanced average distances after swapping.
        _bal_avgdist_swap(
            adm,
            target,
            side,
            tree,
            order,
            index,
            sizes,
            deeps,
            diffs,
            npots,
            stack,
            ancx,
            lvls,
            use_par,
        )

        # Verify strict objective decrease > tol; roll back via self-inverse swap if
        # floating-point rounding produced a spurious gain (prevents cycling).
        new_L = _bal_lengths(lens, adm, tree)
        if not (best_L - new_L > tol):
            _swap_branches(
                target, side, tree, order, index, stack, sizes=sizes, deeps=deeps
            )
            _bal_avgdist_swap(
                adm,
                target,
                side,
                tree,
                order,
                index,
                sizes,
                deeps,
                diffs,
                npots,
                stack,
                ancx,
                lvls,
                use_par,
            )
            _bal_lengths(lens, adm, tree)
            break
        best_L = new_L


def _spr(dm, tree, order, lens, balanced=True, tol=1e-7, parallel=500, factor=4):
    r"""Perform subtree pruning and regrafting (SPR) on a tree.

    Iteratively applies the steepest-descent SPR move under the balanced (BME) or
    ordinary least squares (OLS) minimum evolution criterion until no move reduces
    total tree length by more than ``tol``.

    Parameters
    ----------
    dm : ndarray of float of shape (m, m)
        Input distance matrix containing distances between taxa.
    tree : ndarray of int of shape (2m - 3, 4)
        Input tree topology array, modified in place.
    order : ndarray of int of shape (2m - 3,)
        Preorder traversal array, modified in place.
    lens : ndarray of float of shape (2m - 3,)
        Output array for estimated branch lengths.
    balanced : bool
        Use the balanced (True, default) or OLS (False) framework.
    tol : float
        Minimum decrease in total tree length required to accept a move
        (default: ``1e-7``).
    parallel : bool or int
        Whether to parallelize (bool) and minimum taxon count to enable
        parallelization (int, default: 500).
    factor : int
        During parallel matrix construction, partition the tree into chunks of
        available thread count multiplied by this number (default: 4).

    """
    dtype = dm.dtype
    m = dm.shape[0]
    n = tree.shape[0]

    threads, parallel, factor = _parse_parallel(parallel, factor)
    use_par = bool(parallel) and threads > 1 and m >= parallel

    # Node counts (`sizes` for balanced) or taxon counts (`tacts` for OLS).
    counts = np.empty(n, dtype=int)
    adm = np.empty(_cond_n(n), dtype=dtype)
    tmp_tree = np.empty_like(tree)

    if use_par:
        clades = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        roots = np.empty(n, dtype=int)
        skel = np.empty(n, dtype=int)

    def _rebuild():
        if balanced:
            _calc_sizes(n, tree, order, counts)
            if use_par:
                iroo, nchu, iskel = _clade_chunk(
                    n, order, counts, threads * factor, clades, chunks, roots, skel
                )
                _bal_avgdist_matrix_p(
                    adm, dm, tree, order, index, counts,
                    clades, chunks, roots, skel, iroo, nchu, iskel,
                )
            else:
                _bal_avgdist_matrix(adm, dm, tree, order, counts)
            return _bal_lengths(lens, adm, tree)
        else:
            _calc_tacts(n, tree, order, counts)
            if use_par:
                iroo, nchu, iskel = _clade_chunk(
                    n, order, counts, threads * factor, clades, chunks, roots, skel,
                    True,
                )
                _avgdist_matrix_p(
                    adm, dm, tree, order, index, counts,
                    clades, chunks, roots, skel, iroo, nchu, iskel,
                )
            else:
                _avgdist_matrix(adm, dm, tree, order, counts)
            return _ols_lengths(lens, adm, tree, counts)

    # Ensure node IDs match preorder (`order[i] == index[i] == i`) before building
    # `adm`; skip remapping when `order` is already `0..n-1` (the public `spr()` path).
    arange_n = np.arange(n, dtype=int)
    if np.array_equal(order, arange_n):
        index = arange_n
    else:
        index = np.empty(n, dtype=int)
        _reindex_preorder(tree, order, tmp_tree, index)
    best_L = _rebuild()

    # Fewer than 4 taxa have only one unrooted binary topology (no SPR moves).
    if m < 4:
        return

    # Scratch arrays for SPR search and in-place topology updates. Row buffers match
    # `adm` dtype; scalar accumulators use float64 to prevent float32 drift.
    n_stk = threads if use_par else 1
    stack = np.empty(n, dtype=int)
    stk_nodes = np.empty((n_stk, n), dtype=int)
    stk_daps = np.empty((n_stk, n), dtype=np.float64)
    stk_dls = np.empty((n_stk, n), dtype=np.float64)
    best_dls = np.empty(n, dtype=np.float64)
    best_dirs = np.empty(n, dtype=int)
    best_regs = np.empty(n, dtype=int)
    if balanced:
        int_nodes = np.empty(n, dtype=int)
        dv1_sub = np.empty(n, dtype=np.float64)
        dv2_sub = np.empty(n, dtype=np.float64)
        row_0 = np.empty(n, dtype=dtype)
        rows_l = np.empty((n_stk, n), dtype=dtype)
        rows_r = np.empty((n_stk, n), dtype=dtype)
        stk_ws = np.empty((n_stk, n), dtype=np.float64)
        best_prunes = np.empty(n, dtype=int)
    else:
        dc12 = np.empty(n, dtype=np.float64)
        na_dv1 = np.empty(n, dtype=np.float64)
        na_dv2 = np.empty(n, dtype=np.float64)
        inv_den = np.empty(n, dtype=np.float64)
        rows_p = np.empty((n_stk, n), dtype=dtype)

    # Pre-allocated rollback buffers to guarantee strict decrease > tol under
    # floating-point rounding (e.g., when `tol=0` or in `float32`).
    prev_tree = np.empty_like(tree)
    prev_lens = np.empty_like(lens)

    while True:
        if balanced:
            dl, prune, pdir, regraft = _bal_spr_search(
                adm, tree, int_nodes, dv1_sub, dv2_sub, row_0, rows_l, rows_r,
                stk_nodes, stk_daps, stk_dls, stk_ws,
                best_dls, best_prunes, best_dirs, best_regs, use_par,
            )
        else:
            dl, prune, pdir, regraft = _ols_spr_search(
                adm, tree, counts, dc12, na_dv1, na_dv2, inv_den, rows_p,
                stk_nodes, stk_daps, stk_dls,
                best_dls, best_dirs, best_regs, use_par,
            )

        if dl >= -tol:
            break

        np.copyto(prev_tree, tree)
        np.copyto(prev_lens, lens)
        _spr_apply(prune, pdir, regraft, tree, order, stack)
        _reindex_preorder(tree, order, tmp_tree, index)
        new_L = _rebuild()
        if not (best_L - new_L > tol):
            np.copyto(tree, prev_tree)
            np.copyto(lens, prev_lens)
            break
        best_L = new_L


def _prepare_dm(dm):
    """Return a redundant, C-contiguous view or copy of a DistanceMatrix."""
    if dm._flags["CONDENSED"]:
        dm = DistanceMatrix(dm)
    data = dm.data
    if (
        isinstance(data, np.ndarray)
        and data.flags.f_contiguous
        and not data.flags.c_contiguous
    ):
        # DistanceMatrix is symmetric, so a Fortran-contiguous array can be transposed
        # zero-copy into a C-contiguous view.
        return data.T
    return np.ascontiguousarray(data)


def _parse_parallel(parallel, factor):
    """Validate and normalize parallelization parameters to Python ints."""
    if isinstance(parallel, (bool, np.bool_)):
        par = 1 if parallel else 0
    else:
        par = operator.index(parallel)
        if par < 0:
            raise ValueError("`parallel` must be non-negative.")

    fac = operator.index(factor)
    if fac <= 0:
        raise ValueError("`factor` must be a positive integer.")

    return _get_num_threads(), par, fac


def _parse_tol(tol):
    """Validate and normalize convergence tolerance to a non-negative float."""
    if isinstance(tol, (bool, np.bool_)):
        raise TypeError("`tol` must be a non-negative number.")
    val = float(tol)
    if not (val >= 0.0):
        raise ValueError("`tol` must be non-negative.")
    return val


def _cond_n(n):
    """Calculate the number of elements in a condensed symmetric matrix."""
    return n * (n - 1) // 2


def _to_treenode(tree, taxa, lens=None, unroot=False):
    r"""Convert an array-based tree structure into a TreeNode object.

    Parameters
    ----------
    tree : (n, 2+) array_like of int
        Tree structure.
    taxa : list of str
        Taxon names in order.
    lens : (n,) array_like of float, optional
        Branch lengths.
    unroot : bool, optional
        If True, generate an unrooted tree in which the root node has three children,
        the last of which is the first taxon. Otherwise leave the first taxon at the
        root node.

    Returns
    -------
    TreeNode
        Converted TreeNode object.

    See Also
    --------
    TreeNode

    Notes
    -----
    This function only needs the first two columns (left child, right child / taxon
    name) of a tree array to generate a TreeNode object.

    """
    nodes = [TreeNode(taxa[0])] + [
        TreeNode(None if a else taxa[b]) for a, b in tree[1:, :2]
    ]
    if lens is not None:
        for node, L in zip(nodes, lens):
            node.length = L
    for node, (left, right, *_) in zip(nodes, tree):
        if left:
            node.extend([nodes[left], nodes[right]], uncache=False)
    tree = nodes[0]
    if unroot:
        tree.append(TreeNode(taxa[0], length=tree.length), uncache=False)
        tree.name = None
        tree.length = None
    return tree


def _from_treenode(obj, taxmap, tree, pos=0):
    r"""Convert a TreeNode object into an array-based tree structure.

    Parameters
    ----------
    obj : TreeNode
        Input tree. It must be strictly bifurcating.
    taxmap : dict of str : int
        Mapping of taxon names to indices.
    tree : (n, 4) ndarray of int
        Tree structure.
    pos : int, optional
        Position (axis 0) in the tree array for new data.

    Returns
    -------
    int
        Number of nodes in the tree.

    Raises
    ------
    ValueError
        If tree is not strictly bifurcating.

    See Also
    --------
    _root_from_treenode

    Notes
    -----
    This function fills in a pre-allocated tree array. It doesn't return any value.

    Nodes in the tree array follows preorder. This may not agree with the order they
    were added to the original tree, if that ever happened. Therefore, one shouldn't
    directly compare the original and generated tree arrays. However, the topologies
    represented by the two tree arrays should be identical.

    The function doesn't fill branch lengths, which aren't required by the downstream
    algorithms. Adding this functionality should be straightforward.

    Parameter ``pos`` is typically set by :func:`_root_from_treenode`. One doesn't need
    to specify it if working with this function alone.

    """
    # create root node
    tree[pos, 2] = 0
    tree[pos, 3] = 0

    # if root node is a tip, just wrap up and return
    if not obj.children:
        tree[pos, 0] = 0
        tree[pos, 1] = taxmap[obj.name]
        return 1

    # Perform preorder traversal, index nodes, fill parent (2) and taxon (1).
    obj._i = pos
    pos_1 = pos + 1
    for i, node in enumerate(obj.preorder(include_self=False)):
        node._i = ni = pos_1 + i
        tree[ni, 2] = node.parent._i
        if not node.children:
            tree[ni, 0] = 0
            tree[ni, 1] = taxmap[node.name]

    size = ni - pos + 1

    # Perform postorder traversal, fill children (0 and 1) and sibling (3).
    for i, node in enumerate(obj.postorder()):
        ni = node._i
        if node.children:
            try:
                left, right = node.children
            except ValueError:
                raise ValueError("Tree is not strictly bifurcating.")
            li, ri = left._i, right._i
            tree[ni, 0] = tree[ri, 3] = li
            tree[ni, 1] = tree[li, 3] = ri
            del left._i
            del right._i

    del obj._i
    return size


def _root_from_treenode(obj, taxa):
    r"""Convert a TreeNode object into a tree array rooted at the first taxon.

    Parameters
    ----------
    obj : TreeNode
        Input tree. It must be strictly bifurcating.
    taxa : list of str
        Taxon names in order (usually as in a distance matrix).

    Returns
    -------
    (n, 4) ndarray of int
        Tree structure.

    Raises
    ------
    ValueError
        If tree is not strictly bifurcating.

    See Also
    --------
    _from_treenode
    TreeNode.unrooted_move

    Notes
    -----
    This function locates the first taxon in the tree, walks from it to the root, and
    rotate nodes along the path such that the first taxon becomes the new root in the
    generated tree array. For example (p: parent, c: clade):

          root           taxon
         /  | \           /  \
        c3 p2 c4         c1  p2
          /  \      =>      /  \
         c2  p1           c2  root
            /  \              /  \
        taxon  c1            c3   c4

    Note that the original parent node always becomes the right child of the current
    node. The first parent (p1) is gone and replaced by the taxon. The output array is
    always preordered.

    """
    errmsg = "Tree is not strictly bifurcating."
    taxmap = {taxon: i for i, taxon in enumerate(taxa)}

    m = len(taxa)  # number of taxa
    n = m * 2 - 3  # number of nodes

    # single-child root node is not supported
    if len(obj.children) == 1:
        raise ValueError(errmsg)

    # allocate tree array
    tree = np.empty((n, 4), dtype=int)

    # position of the current node
    pos = 0

    # position of the previous node
    prev_pos = 0

    # position of the other child of the previous node in the path;
    # it will become the sibling of the current node
    sib_pos = 0

    # helper to add the current node to the array
    def _add_current():
        tree[pos, 2] = prev_pos
        tree[prev_pos, 1] = pos
        tree[sib_pos, 3] = pos
        tree[pos, 3] = sib_pos

    # iterate over ancestors of the first taxon
    curr = obj.find(taxa[0])
    parent = None
    while True:
        prev = curr
        curr = curr.parent
        parent = curr.parent
        siblings = [x for x in curr.children if x is not prev]

        if not siblings:  # singleton branch
            raise ValueError(errmsg)
        n_sibs = len(siblings)
        if n_sibs == 1:
            other = siblings[0]

            # Current node is a regular internal node of the tree (the typical case):
            # Add the current node, then add the other child of it.
            #      parent            prev
            #        |                 |
            #      curr     =>       curr
            #     /   \             /   \
            # other   prev      other   parent
            if parent is not None:
                _add_current()
                prev_pos = pos
                pos += 1

                # add the other child clade
                size = _from_treenode(other, taxmap, tree, pos)
                tree[pos - 1, 0] = pos  # curr's left child
                tree[pos, 2] = pos - 1  # parent (now missing sibling)
                sib_pos = pos
                pos += size

            # Current node is the root of a rooted tree (i.e., it has two children):
            # Don't add the current node, instead add the other child.
            #      curr             prev
            #     /   \     =>      /
            # other   prev      other
            else:
                _from_treenode(other, taxmap, tree, pos)
                if pos:
                    tree[pos, 2] = prev_pos
                    tree[prev_pos, 1] = pos
                    tree[sib_pos, 3] = pos
                    tree[pos, 3] = sib_pos
                break

        elif n_sibs == 2:
            # Current node is the root of an unrooted tree (i.e., it has three
            # children): Add the current node, then add the other two children of it.
            #                         prev
            #       curr               |
            #     /  |  \    =>       curr
            # left right prev        /   \
            #                     left   right
            if parent is None:
                _add_current()
                curr_pos = pos
                pos += 1

                left, right = siblings
                size = _from_treenode(left, taxmap, tree, pos)
                tree[pos, 2] = curr_pos
                left_pos = pos
                tree[curr_pos, 0] = pos
                pos += size

                _from_treenode(right, taxmap, tree, pos)
                tree[pos, 2] = curr_pos
                tree[curr_pos, 1] = pos
                tree[left_pos, 3] = pos
                tree[pos, 3] = left_pos
                break
            else:
                raise ValueError(errmsg)
        else:
            raise ValueError(errmsg)

    return tree


def _insert_taxon_treenode(taxon, target, tree):
    r"""Insert a taxon between a target node and its parent.

    This function resembles :func:`_insert_taxon` but operates on a TreeNode object. It
    is for test purpose. It is not used in the actual algorithms.

    """
    link = TreeNode()
    tip = TreeNode(taxon)
    parent = target.parent
    if parent is None:  # root branch
        link.extend(tree.children)
        tree.append(link)
        tree.append(tip)
    else:  # other branch
        is_left = target is parent.children[0]
        link.append(target)
        link.append(tip)
        parent.append(link)
        if is_left:
            parent.children = parent.children[::-1]


def _avgdist_matrix_naive(adm, dm, tree, order, tacts):
    r"""Calculate a matrix of average distances between all pairs of subtrees.

    This function produces the same result as :func:`_avgdist_matrix`. However, it
    calculates all subtree-to-subtree distances based on the original taxon-to-taxon
    distances, as discussed in Eq. 1 of Desper and Gascuel (2002). instead of adopting
    a recursive strategy (Eq. 2). Therefore, it is significantly slower.

        d(A, B) = \frac{1}{|A||B|} \sum_{i \in A, j \in B} d(i, j)

    This algorithm is implemented as a reference and for comparison purpose. It is not
    used in the actual GME algorithm.

    """
    n = tacts[0] * 2 - 1
    taxas = {}

    # iterate over nodes in reversed preorder (same outcome as postorder)
    for node in order[n - 1 :: -1]:
        left, right = tree[node, 0], tree[node, 1]
        if not left:
            taxas[node] = frozenset([right])
        else:
            taxas[node] = taxas[left] | taxas[right]

    full = taxas[0] | frozenset([0])

    for a in range(n):
        a_taxa = taxas[a]
        a_taxa_r = full - a_taxa
        # adm[a, a] = dm[list(a_taxa)][:, list(a_taxa_r)].mean()  # self distance
        for b in range(a + 1, n):
            # If a is an ancestor (proper superset) of b, flip a's taxon set as the
            # the upper subtree of a will be considered.
            a_taxa_ = a_taxa_r if a_taxa > (b_taxa := taxas[b]) else a_taxa
            adm[a, b] = adm[b, a] = dm[list(a_taxa_)][:, list(b_taxa)].mean()
            # Because this is postorder traversal, a cannot be a descendant (proper
            # subset) of b.


def _avgdist_taxon_naive(adk, taxon, dm, tree, order, tacts):
    """Calculate average distances between a new taxon and existing subtrees.

    This function produces the same result as :func:`_avgdist_taxon`, but it
    calculates all taxon-to-subtree distances based on the original taxon-to-taxon
    distances, as discussed in Eq. 1 of Desper and Gascuel (2002), instead of
    adopting a recursive strategy (Eq. 2). Therefore, it is significantly slower.

    This algorithm is implemented as a reference and for comparison purpose, but not
    used in the actual GME algorithm.

    """
    n = tacts[0] * 2 - 1
    taxas = {}

    # iterate over nodes in reversed preorder (same outcome as postorder)
    for node in order[n - 1 :: -1]:
        left, right = tree[node, :2]
        if not left:
            taxas[node] = frozenset([right])
        else:
            taxas[node] = taxas[left] | taxas[right]

    full = taxas[0] | frozenset([0])

    adkl, adku = adk[0], adk[1]
    dk = dm[taxon]
    for node in range(n):
        taxa_lower = taxas[node]
        adkl[node] = dk[list(taxa_lower)].mean()
        taxa_upper = full - taxa_lower
        adku[node] = dk[list(taxa_upper)].mean()


def _swap_branches_treenode(node1, node2):
    """Swap two nodes in a TreeNode object.

    This function is for testing purpose.

    """
    parent1, parent2 = node1.parent, node2.parent
    parent1.append(node2, False)
    parent2.append(node1, False)
