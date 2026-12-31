# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

# cython: language_level=3, boundscheck=False, wraparound=False, cdivision=True

from cython cimport floating
from cython.parallel cimport prange
from libc.string cimport memcpy, memmove
from heapq import heappush


# This script hosts components of the greedy algorithms for phylogenetic reconstruction
# using the minimum evolution (ME) principle. Specifically, it supports GME and BME for
# de novo tree building, and FastNNI, BNNI, and SPR for tree rearrangement.

# Most functions don't create any intermediate arrays, but repeatedly use pre-allocated
# arrays for all operations. This improves computational efficiency.


cdef extern from *:
    """
    #ifdef _OPENMP
        #include <omp.h>
        int _get_max_threads() { return omp_get_max_threads(); }
        int _get_thread_num() { return omp_get_thread_num(); }
    #else
        int _get_max_threads() { return 1; }
        int _get_thread_num() { return 0; }
    #endif
    """
    int _get_max_threads()
    int _get_thread_num() noexcept nogil


def _get_num_threads():
    """Determine the number of threads that will be used by OpenMP.

    If OpenMP is not installed in the system, it will return 1.

    """
    return _get_max_threads()


# Minimum inner-loop span to spawn an OpenMP parallel region.
cdef Py_ssize_t _PAR_MIN_SPAN = 512

# Chunk size for dynamic OpenMP scheduling over variable-work node loops.
cdef Py_ssize_t _PAR_CHUNK = 64


cdef inline Py_ssize_t _adm_off(
    Py_ssize_t u,
    Py_ssize_t n2,
) noexcept nogil:
    """Calculate row offset of node `u` in `adm`."""
    return ((u * (n2 - u)) >> 1) - 1


cdef inline Py_ssize_t _adm_idx(
    Py_ssize_t a,
    Py_ssize_t off_a,
    Py_ssize_t b,
    Py_ssize_t n2,
) noexcept nogil:
    """Locate index of pair (a, b) (`a != b`) given precomputed row offset of `a`."""
    return off_a + b if a < b else _adm_off(b, n2) + a


cdef inline floating _get_adm(
    floating* adm,
    Py_ssize_t n2,
    Py_ssize_t a,
    Py_ssize_t b,
) noexcept nogil:
    """Read entry (a, b) (`a != b`) from `adm`."""
    if a < b:
        return adm[_adm_off(a, n2) + b]
    return adm[_adm_off(b, n2) + a]


def _preorder(
    Py_ssize_t[::1] order,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] stack,
    Py_ssize_t start = 0,
):
    r"""Perform preorder traversal.

    This function and :func:`_postorder` use stacks to avoid recursion. The stack array
    is pre-allocated. The output (ordered nodes) is also written into a pre-allocated
    array.

    This function and :func:`_postorder` are not actually used in the greedy algorithms
    in this module, which incrementally grow the tree as well as the orders. The two
    functions are implemented for reference and test purpose.

    """
    cdef Py_ssize_t curr, left
    cdef Py_ssize_t order_i = 0  # next index of order
    cdef Py_ssize_t stack_i = 1  # next index of stack
    stack[0] = start
    while stack_i:
        # pop a node from stack into order
        stack_i -= 1
        curr = stack[stack_i]
        order[order_i] = curr
        order_i += 1
        # append children to stack, right first such that left is processed first
        left = tree[curr, 0]
        if left:
            stack[stack_i] = tree[curr, 1]
            stack[stack_i + 1] = left
            stack_i += 2


def _postorder(
    Py_ssize_t[::1] order,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] stack,
    Py_ssize_t start = 0,
):
    """Perform postorder traversal.

    See also :func:`_preorder`.

    """
    cdef Py_ssize_t curr, last, left, right
    cdef Py_ssize_t order_i = 0
    cdef Py_ssize_t stack_i = 1
    cdef Py_ssize_t prev = 0  # last visited node
    stack[0] = start
    curr = tree[start, 0]
    while stack_i:
        if curr:
            stack[stack_i] = curr
            stack_i += 1
            curr = tree[curr, 0]  # go to left child
        else:
            last = stack[stack_i - 1]
            left, right = tree[last, 0], tree[last, 1]
            if left and prev != right:
                curr = right  # go to right child
            else:
                order[order_i] = last
                order_i += 1
                prev = last
                stack_i -= 1


cdef inline void _ols_step1_node(
    Py_ssize_t i,
    Py_ssize_t n2,
    Py_ssize_t dm_stride,
    floating* adm_0,
    floating* dm_0,
    Py_ssize_t* tree_0,
    Py_ssize_t* order_0,
    Py_ssize_t* tacts_0,
) noexcept nogil:
    """Compute non-nested OLS subtree distances from `order[i]` to right cousins."""
    cdef Py_ssize_t a = order_0[i]
    cdef Py_ssize_t a_size = tacts_0[a]
    cdef Py_ssize_t a_taxon, a1 = 0, a2 = 0, a1_size = 0, a2_size = 0
    cdef Py_ssize_t off_a = _adm_off(a, n2), off_a1 = 0, off_a2 = 0
    cdef Py_ssize_t icur, cur, par, lft, isib, j, b, b_size, b1, b2
    cdef floating* dm_a

    if a_size == 1:
        a_taxon = tree_0[a * 4 + 1]
    else:
        a_taxon = 0
        a1, a2 = tree_0[a * 4], tree_0[a * 4 + 1]
        a1_size, a2_size = tacts_0[a1], tacts_0[a2]
        off_a1, off_a2 = _adm_off(a1, n2), _adm_off(a2, n2)

    dm_a = dm_0 + a_taxon * dm_stride
    icur = i
    while icur:
        cur = order_0[icur]
        par = tree_0[cur * 4 + 2]
        if (lft := tree_0[par * 4]) == cur:
            isib = icur + tacts_0[cur] * 2 - 1
            for j in range(isib + tacts_0[tree_0[cur * 4 + 3]] * 2 - 2, isib - 1, -1):
                b = order_0[j]
                b_size = tacts_0[b]
                if b_size == 1 and a_taxon != 0:
                    adm_0[_adm_idx(a, off_a, b, n2)] = dm_a[tree_0[b * 4 + 1]]
                elif a_taxon == 0:
                    adm_0[_adm_idx(a, off_a, b, n2)] = (
                        a1_size * adm_0[_adm_idx(a1, off_a1, b, n2)]
                        + a2_size * adm_0[_adm_idx(a2, off_a2, b, n2)]
                    ) / a_size
                else:
                    b1, b2 = tree_0[b * 4], tree_0[b * 4 + 1]
                    adm_0[_adm_idx(a, off_a, b, n2)] = (
                        tacts_0[b1] * adm_0[_adm_idx(a, off_a, b1, n2)]
                        + tacts_0[b2] * adm_0[_adm_idx(a, off_a, b2, n2)]
                    ) / b_size
            icur -= 1
        else:
            icur -= tacts_0[lft] * 2


cdef inline void _ols_step2(
    Py_ssize_t n,
    floating* adm_0,
    floating* dm_0,
    Py_ssize_t* tree_0,
    Py_ssize_t* order_0,
    Py_ssize_t* tacts_0,
) noexcept nogil:
    """Compute OLS subtree-to-root (taxon 0) distances (A4.1 (b))."""
    cdef Py_ssize_t i, a, a_size, a1, a2
    for i in range(n - 1, 0, -1):
        a = order_0[i]
        a_size = tacts_0[a]
        if a_size == 1:
            adm_0[a - 1] = dm_0[tree_0[a * 4 + 1]]
        else:
            a1, a2 = tree_0[a * 4], tree_0[a * 4 + 1]
            adm_0[a - 1] = (
                tacts_0[a1] * adm_0[a1 - 1] + tacts_0[a2] * adm_0[a2 - 1]
            ) / a_size


cdef inline void _ols_step3_node(
    Py_ssize_t i,
    Py_ssize_t m,
    Py_ssize_t n2,
    floating* adm_0,
    Py_ssize_t* tree_0,
    Py_ssize_t* order_0,
    Py_ssize_t* tacts_0,
) noexcept nogil:
    """Compute nested OLS ancestor-to-descendant distances from `order[i]`."""
    cdef Py_ssize_t a = order_0[i]
    cdef Py_ssize_t par = tree_0[a * 4 + 2]
    cdef Py_ssize_t sib = tree_0[a * 4 + 3]
    cdef Py_ssize_t a_size = m - tacts_0[a]
    cdef Py_ssize_t p_size = m - tacts_0[par]
    cdef Py_ssize_t s_size = tacts_0[sib]
    cdef Py_ssize_t off_a = _adm_off(a, n2)
    cdef Py_ssize_t off_p = _adm_off(par, n2)
    cdef Py_ssize_t off_s = _adm_off(sib, n2)
    cdef Py_ssize_t j, b
    for j in range(i + 1, i + tacts_0[a] * 2 - 1):
        b = order_0[j]
        adm_0[_adm_idx(a, off_a, b, n2)] = (
            s_size * adm_0[_adm_idx(sib, off_s, b, n2)]
            + p_size * adm_0[_adm_idx(par, off_p, b, n2)]
        ) / a_size


def _avgdist_matrix(
    floating[::1] adm,
    floating[:, ::1] dm,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] tacts,
):
    r"""Calculate a matrix of average distances between all pairs of subtrees.

    Updates `adm` in place with pairwise distances between all subtrees in the tree
    (see :mod:`skbio.tree._me` for the layout of `adm`).

    Implemented according to Appendix 4 of Desper and Gascuel (2002). Basically, this
    algorithm traverses the tree and calculates the average distance between each pair
    of subtrees. Here, a "subtree" is identified by a node, but it can be one of the
    two scenarios:

    0. Lower subtree (L): the subtree descending from a node (including the node).
    1. Upper subtree (U): the subtree branching from the node upward. The root of this
       subtree is the node's parent (NOT the node itself). Its immediate children are
       the parent's parent and the node's sibling.

    Then it iteratively applies Eq. 2 to calculate the average distance between two
    subtrees based on the average distances from the children (1 and 2) of one of the
    subtrees (B) to the other (A):

        d(A, B) = (|B_1| * d(A, B_1) + |B_2| * d(A, B_2)) / |B|

    """
    cdef Py_ssize_t i
    cdef floating* dm_0 = &dm[0, 0]
    cdef floating* adm_0 = &adm[0]
    cdef Py_ssize_t* tree_0 = &tree[0, 0]
    cdef Py_ssize_t* order_0 = &order[0]
    cdef Py_ssize_t* tacts_0 = &tacts[0]

    cdef Py_ssize_t dm_stride = dm.shape[1]
    cdef Py_ssize_t m = tacts[0] + 1
    cdef Py_ssize_t n = 2 * m - 3
    cdef Py_ssize_t n2 = 2 * n - 3

    # Step 1: Non-nested subtree-to-subtree distances in reverse preorder (A4.1 (a)).
    for i in range(n - 1, 0, -1):
        _ols_step1_node(i, n2, dm_stride, adm_0, dm_0, tree_0, order_0, tacts_0)

    # Step 2: Subtree to root (taxon 0) distances (A4.1 (b)); pair (0, a) at a - 1.
    _ols_step2(n, adm_0, dm_0, tree_0, order_0, tacts_0)

    # Step 3: Nested ancestor (upper) to descendant (lower) distances (A4.1 (c)).
    for i in range(1, n):
        _ols_step3_node(i, m, n2, adm_0, tree_0, order_0, tacts_0)


def _avgdist_matrix_p(
    floating[::1] adm,
    floating[:, ::1] dm,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] index,
    Py_ssize_t[::1] tacts,
    Py_ssize_t[::1] clades,
    Py_ssize_t[::1] chunks,
    Py_ssize_t[::1] roots,
    Py_ssize_t[::1] skel,
    Py_ssize_t iroo,
    Py_ssize_t nchu,
    Py_ssize_t iskel,
):
    """Parallel version of :func:`_avgdist_matrix` using :func:`_clade_chunk`.

    Reuses a single clade partition for both Step 1 (non-nested pairs, parallel across
    disjoint clades then skeleton rollup with parallel inner loops) and Step 3 (nested
    pairs, upper roots then disjoint clades in parallel). Produces bit-for-bit
    identical results to :func:`_avgdist_matrix`.

    """
    cdef Py_ssize_t ichu, icla, k, r, csize, i, j, s
    cdef Py_ssize_t icur, cur, par, sib, lft, isib, sib_size
    cdef Py_ssize_t a, a_size, a1, a2, a1_size, a2_size, b, p_size, s_size
    cdef Py_ssize_t off_a, off_a1, off_a2, off_p, off_s

    cdef floating* dm_0 = &dm[0, 0]
    cdef floating* adm_0 = &adm[0]
    cdef Py_ssize_t* tree_0 = &tree[0, 0]
    cdef Py_ssize_t* order_0 = &order[0]
    cdef Py_ssize_t* tacts_0 = &tacts[0]

    cdef Py_ssize_t dm_stride = dm.shape[1]
    cdef Py_ssize_t m = tacts[0] + 1
    cdef Py_ssize_t n = 2 * m - 3
    cdef Py_ssize_t n2 = 2 * n - 3

    # Step 1a: Non-nested pairs for all disjoint clades in parallel.
    # Each clade only reads `dm` and pairs whose preorder-earlier node lies inside the
    # same clade (computed earlier by the same thread), so execution is race-free.
    for ichu in prange(nchu, nogil=True, schedule="dynamic"):
        for icla in range(chunks[ichu], chunks[ichu + 1]):
            r = roots[clades[icla]]
            for i in range(r + tacts[order[r]] * 2 - 2, r - 1, -1):
                _ols_step1_node(
                    i, n2, dm_stride, adm_0, dm_0, tree_0, order_0, tacts_0
                )

    # Step 1b: Skeleton nodes (`skel[1..iskel-1]`) in reverse preorder.
    for s in range(iskel - 1, 0, -1):
        a = skel[s]
        i = index[a]
        a_size = tacts[a]
        if a_size == 1:
            _ols_step1_node(i, n2, dm_stride, adm_0, dm_0, tree_0, order_0, tacts_0)
        else:
            a1, a2 = tree[a, 0], tree[a, 1]
            a1_size, a2_size = tacts[a1], tacts[a2]
            off_a = _adm_off(a, n2)
            off_a1, off_a2 = _adm_off(a1, n2), _adm_off(a2, n2)
            icur = i
            while icur:
                cur = order[icur]
                par = tree[cur, 2]
                if (lft := tree[par, 0]) == cur:
                    isib = icur + tacts[cur] * 2 - 1
                    sib_size = tacts[tree[cur, 3]] * 2 - 1
                    for j in prange(
                        isib,
                        isib + sib_size,
                        nogil=True,
                        use_threads_if=sib_size >= _PAR_MIN_SPAN,
                    ):
                        b = order[j]
                        adm_0[_adm_idx(a, off_a, b, n2)] = (
                            a1_size * adm_0[_adm_idx(a1, off_a1, b, n2)]
                            + a2_size * adm_0[_adm_idx(a2, off_a2, b, n2)]
                        ) / a_size
                    icur -= 1
                else:
                    icur -= tacts[lft] * 2

    # Step 2: Subtree to root (taxon 0) distances (O(n), serial).
    _ols_step2(n, adm_0, dm_0, tree_0, order_0, tacts_0)

    # Step 3a: Nested pairs for upper `roots` in preorder (parallel inner loop for
    # large upper clades).
    for k in range(1, iroo):
        i = roots[k]
        a = order[i]
        csize = tacts[a] * 2 - 1
        par, sib = tree[a, 2], tree[a, 3]
        a_size = m - tacts[a]
        p_size = m - tacts[par]
        s_size = tacts[sib]
        off_a = _adm_off(a, n2)
        off_p = _adm_off(par, n2)
        off_s = _adm_off(sib, n2)
        for j in prange(
            i + 1, i + csize, nogil=True, use_threads_if=csize >= _PAR_MIN_SPAN
        ):
            b = order[j]
            adm_0[_adm_idx(a, off_a, b, n2)] = (
                s_size * adm_0[_adm_idx(sib, off_s, b, n2)]
                + p_size * adm_0[_adm_idx(par, off_p, b, n2)]
            ) / a_size

    # Step 3b: Nested pairs within disjoint clades in parallel (excluding clade roots).
    for ichu in prange(nchu, nogil=True, schedule="dynamic"):
        for icla in range(chunks[ichu], chunks[ichu + 1]):
            r = roots[clades[icla]]
            for i in range(r + 1, r + tacts[order[r]] * 2 - 1):
                _ols_step3_node(i, m, n2, adm_0, tree_0, order_0, tacts_0)


cdef inline void _bal_step1_node(
    Py_ssize_t i,
    Py_ssize_t n2,
    Py_ssize_t dm_stride,
    floating* adm_0,
    floating* dm_0,
    Py_ssize_t* tree_0,
    Py_ssize_t* order_0,
    Py_ssize_t* sizes_0,
) noexcept nogil:
    """Compute non-nested balanced subtree distances from `order[i]` to right cousins."""
    cdef Py_ssize_t a = order_0[i]
    cdef Py_ssize_t a_taxon, a1 = 0, a2 = 0
    cdef Py_ssize_t off_a = _adm_off(a, n2), off_a1 = 0, off_a2 = 0
    cdef Py_ssize_t icur, cur, par, lft, isib, j, b
    cdef floating* dm_a

    if tree_0[a * 4] == 0:
        a_taxon = tree_0[a * 4 + 1]
    else:
        a_taxon = 0
        a1, a2 = tree_0[a * 4], tree_0[a * 4 + 1]
        off_a1, off_a2 = _adm_off(a1, n2), _adm_off(a2, n2)

    dm_a = dm_0 + a_taxon * dm_stride
    icur = i
    while icur:
        cur = order_0[icur]
        par = tree_0[cur * 4 + 2]
        if (lft := tree_0[par * 4]) == cur:
            isib = icur + sizes_0[cur]
            for j in range(isib + sizes_0[tree_0[cur * 4 + 3]] - 1, isib - 1, -1):
                b = order_0[j]
                if tree_0[b * 4] == 0 and a_taxon != 0:
                    adm_0[_adm_idx(a, off_a, b, n2)] = dm_a[tree_0[b * 4 + 1]]
                elif a_taxon == 0:
                    adm_0[_adm_idx(a, off_a, b, n2)] = <floating>0.5 * (
                        adm_0[_adm_idx(a1, off_a1, b, n2)]
                        + adm_0[_adm_idx(a2, off_a2, b, n2)]
                    )
                else:
                    adm_0[_adm_idx(a, off_a, b, n2)] = <floating>0.5 * (
                        adm_0[_adm_idx(a, off_a, tree_0[b * 4], n2)]
                        + adm_0[_adm_idx(a, off_a, tree_0[b * 4 + 1], n2)]
                    )
            icur -= 1
        else:
            icur -= sizes_0[lft] + 1


cdef inline void _bal_step2(
    Py_ssize_t n,
    floating* adm_0,
    floating* dm_0,
    Py_ssize_t* tree_0,
    Py_ssize_t* order_0,
) noexcept nogil:
    """Compute balanced subtree-to-root (taxon 0) distances."""
    cdef Py_ssize_t i, a
    for i in range(n - 1, 0, -1):
        a = order_0[i]
        if tree_0[a * 4] == 0:
            adm_0[a - 1] = dm_0[tree_0[a * 4 + 1]]
        else:
            adm_0[a - 1] = <floating>0.5 * (
                adm_0[tree_0[a * 4] - 1] + adm_0[tree_0[a * 4 + 1] - 1]
            )


cdef inline void _bal_step3_node(
    Py_ssize_t i,
    Py_ssize_t n2,
    floating* adm_0,
    Py_ssize_t* tree_0,
    Py_ssize_t* order_0,
    Py_ssize_t* sizes_0,
) noexcept nogil:
    """Compute nested balanced ancestor-to-descendant distances from `order[i]`."""
    cdef Py_ssize_t a = order_0[i]
    cdef Py_ssize_t par = tree_0[a * 4 + 2]
    cdef Py_ssize_t sib = tree_0[a * 4 + 3]
    cdef Py_ssize_t off_a = _adm_off(a, n2)
    cdef Py_ssize_t off_p = _adm_off(par, n2)
    cdef Py_ssize_t off_s = _adm_off(sib, n2)
    cdef Py_ssize_t j, b
    for j in range(i + 1, i + sizes_0[a]):
        b = order_0[j]
        adm_0[_adm_idx(a, off_a, b, n2)] = <floating>0.5 * (
            adm_0[_adm_idx(sib, off_s, b, n2)]
            + adm_0[_adm_idx(par, off_p, b, n2)]
        )


def _bal_avgdist_matrix(
    floating[::1] adm,
    floating[:, ::1] dm,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] sizes,
):
    r"""Calculate a matrix of balanced average distances between all pairs of subtrees.

    This function resembles :func:`_avgdist_matrix`, but it weighs subtrees equally
    regardless of their sizes. Specifically, it replaces Eq. 2 with Eq. 6. of Desper
    and Gascuel (2002):

        d(A, B) = (d(A, B_1) + d(A, B_2)) / 2

    Same for all functions starting with `bal_`.

    """
    cdef Py_ssize_t i
    cdef floating* dm_0 = &dm[0, 0]
    cdef floating* adm_0 = &adm[0]
    cdef Py_ssize_t* tree_0 = &tree[0, 0]
    cdef Py_ssize_t* order_0 = &order[0]
    cdef Py_ssize_t* sizes_0 = &sizes[0]

    cdef Py_ssize_t dm_stride = dm.shape[1]
    cdef Py_ssize_t n = sizes[0]
    cdef Py_ssize_t n2 = 2 * n - 3

    # Step 1: Calculate non-nested subtree to subtree distances.
    for i in range(n - 1, 0, -1):
        _bal_step1_node(i, n2, dm_stride, adm_0, dm_0, tree_0, order_0, sizes_0)

    # Step 2: Calculate subtree to root distances (pair (0, a) at index a - 1).
    _bal_step2(n, adm_0, dm_0, tree_0, order_0)

    # Step 3: Calculate nested subtree to subtree distances.
    for i in range(1, n):
        _bal_step3_node(i, n2, adm_0, tree_0, order_0, sizes_0)


def _bal_avgdist_matrix_p(
    floating[::1] adm,
    floating[:, ::1] dm,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] index,
    Py_ssize_t[::1] sizes,
    Py_ssize_t[::1] clades,
    Py_ssize_t[::1] chunks,
    Py_ssize_t[::1] roots,
    Py_ssize_t[::1] skel,
    Py_ssize_t iroo,
    Py_ssize_t nchu,
    Py_ssize_t iskel,
):
    """Parallel version of :func:`_bal_avgdist_matrix` using :func:`_clade_chunk`.

    Mirrors :func:`_avgdist_matrix_p` under the balanced framework. Produces
    bit-for-bit identical results to :func:`_bal_avgdist_matrix`.

    """
    cdef Py_ssize_t ichu, icla, k, r, csize, i, j, s
    cdef Py_ssize_t icur, cur, par, sib, lft, isib, sib_size
    cdef Py_ssize_t a, a1, a2, b
    cdef Py_ssize_t off_a, off_a1, off_a2, off_p, off_s

    cdef floating* dm_0 = &dm[0, 0]
    cdef floating* adm_0 = &adm[0]
    cdef Py_ssize_t* tree_0 = &tree[0, 0]
    cdef Py_ssize_t* order_0 = &order[0]
    cdef Py_ssize_t* sizes_0 = &sizes[0]

    cdef Py_ssize_t dm_stride = dm.shape[1]
    cdef Py_ssize_t n = sizes[0]
    cdef Py_ssize_t n2 = 2 * n - 3

    # Step 1a: Non-nested pairs for all disjoint clades in parallel.
    for ichu in prange(nchu, nogil=True, schedule="dynamic"):
        for icla in range(chunks[ichu], chunks[ichu + 1]):
            r = roots[clades[icla]]
            for i in range(r + sizes[order[r]] - 1, r - 1, -1):
                _bal_step1_node(
                    i, n2, dm_stride, adm_0, dm_0, tree_0, order_0, sizes_0
                )

    # Step 1b: Skeleton nodes (`skel[1..iskel-1]`) in reverse preorder.
    for s in range(iskel - 1, 0, -1):
        a = skel[s]
        i = index[a]
        if tree[a, 0] == 0:
            _bal_step1_node(i, n2, dm_stride, adm_0, dm_0, tree_0, order_0, sizes_0)
        else:
            a1, a2 = tree[a, 0], tree[a, 1]
            off_a = _adm_off(a, n2)
            off_a1, off_a2 = _adm_off(a1, n2), _adm_off(a2, n2)
            icur = i
            while icur:
                cur = order[icur]
                par = tree[cur, 2]
                if (lft := tree[par, 0]) == cur:
                    isib = icur + sizes[cur]
                    sib_size = sizes[tree[cur, 3]]
                    for j in prange(
                        isib,
                        isib + sib_size,
                        nogil=True,
                        use_threads_if=sib_size >= _PAR_MIN_SPAN,
                    ):
                        b = order[j]
                        adm_0[_adm_idx(a, off_a, b, n2)] = <floating>0.5 * (
                            adm_0[_adm_idx(a1, off_a1, b, n2)]
                            + adm_0[_adm_idx(a2, off_a2, b, n2)]
                        )
                    icur -= 1
                else:
                    icur -= sizes[lft] + 1

    # Step 2: Subtree to root distances (O(n), serial).
    _bal_step2(n, adm_0, dm_0, tree_0, order_0)

    # Step 3a: Nested pairs for upper `roots` in preorder.
    for k in range(1, iroo):
        i = roots[k]
        a = order[i]
        csize = sizes[a]
        off_a = _adm_off(a, n2)
        par, sib = tree[a, 2], tree[a, 3]
        off_p = _adm_off(par, n2)
        off_s = _adm_off(sib, n2)
        for j in prange(
            i + 1, i + csize, nogil=True, use_threads_if=csize >= _PAR_MIN_SPAN
        ):
            b = order[j]
            adm_0[_adm_idx(a, off_a, b, n2)] = <floating>0.5 * (
                adm_0[_adm_idx(sib, off_s, b, n2)]
                + adm_0[_adm_idx(par, off_p, b, n2)]
            )

    # Step 3b: Nested pairs within disjoint clades in parallel (excluding clade roots).
    for ichu in prange(nchu, nogil=True, schedule="dynamic"):
        for icla in range(chunks[ichu], chunks[ichu + 1]):
            r = roots[clades[icla]]
            for i in range(r + 1, r + sizes[order[r]]):
                _bal_step3_node(i, n2, adm_0, tree_0, order_0, sizes_0)


def _clade_chunk(
    Py_ssize_t n,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] counts,
    Py_ssize_t enc,
    Py_ssize_t[::1] clades,
    Py_ssize_t[::1] chunks,
    Py_ssize_t[::1] roots,
    Py_ssize_t[::1] skel=None,
    bint is_tact=False,
):
    r"""Partition a tree into balanced chunks of disjoint clades for parallelization.

    Performs a preorder traversal of the tree, deciding whether the clade descending
    from each visited node (excluding the node itself) can fit into a chunk for
    subsequent parallelization. If the clade fits, it is not traversed and the index
    jumps past it to the next clade. If it is too large, it is decomposed into
    subclades by advancing the traversal one step.

    This generates three structures in preorder:

    - `roots`: preorder indices of all visited upper-tree nodes (`x` and `+` below).
    - `clades` / `chunks`: indices into `roots` identifying the `+` clade roots,
      grouped into roughly even-sized chunks for parallel traversal of their `o`
      interiors.
    - `skel` (optional, "skeleton"): node IDs of only the `x` nodes (ancestors above
      clades plus lone tips attached directly to them), which remain to be rolled up
      serially after parallel bottom-up clade passes (e.g., :func:`_avgdist_taxon_p`).

    In the following example, `x` and `+` are `roots`, `x` alone forms the skeleton
    (`skel`), `+` are the clade roots (`clades`), and `o` are interior nodes processed
    in parallel:

          x
         / \
        x   \
       / \   \
      +   x   +
     / \     / \
    o   o   o   o
       / \
      o   o

    Parameters
    ----------
    n : int
        Active number of nodes in the tree.
    order : ndarray of int
        Node IDs in preorder.
    counts : ndarray of int
        Clade node counts (`sizes`, when ``is_tact=False``) or tip counts (`tacts`,
        when ``is_tact=True``, converted via ``2 * tacts[node] - 1``).
    enc : int
        Expected number of chunks.
    clades, chunks, roots : ndarray of int
        Pre-allocated output buffers.
    skel : ndarray of int, optional
        Pre-allocated output buffer for skeleton (`x`) node IDs.
    is_tact : bool, optional
        Whether `counts` stores tip counts (`tacts`) instead of node counts (`sizes`).

    Returns
    -------
    iroo : int
        Number of entries written to `roots`.
    nchu : int
        Number of chunks written to `chunks` (`chunks[0..nchu]`).
    iskel : int
        Number of entries written to `skel` (0 if ``skel is None``).

    """
    if enc <= 0:
        raise ValueError("The number of chunks must be positive.")

    # chunk capacity and remaining space of current chunk
    cdef Py_ssize_t capacity = 1 + (n - 1) // enc
    cdef Py_ssize_t space = capacity

    cdef Py_ssize_t i = 1      # current node index in preorder
    cdef Py_ssize_t iroo = 1   # current root index
    cdef Py_ssize_t icla = 0   # current clade index
    cdef Py_ssize_t nchu = 1   # current number of chunks
    cdef Py_ssize_t iskel = 0  # current skeleton index
    cdef Py_ssize_t node, size, size_1
    cdef bint has_skel = skel is not None

    roots[0] = 0
    chunks[0] = 0
    if has_skel:
        skel[0] = 0
        iskel = 1

    while i < n:
        node = order[i]
        size = counts[node] * 2 - 1 if is_tact else counts[node]
        size_1 = size - 1

        # add current node to roots
        roots[iroo] = i

        # current node is tip: stays in skeleton, move on
        if size == 1:
            if has_skel:
                skel[iskel] = node
                iskel += 1
            i += 1

        # put clade in current chunk
        elif size_1 <= space:
            clades[icla] = iroo
            icla += 1
            space -= size_1
            i += size

        # put clade in next chunk
        elif size_1 <= capacity:
            chunks[nchu] = icla
            nchu += 1
            clades[icla] = iroo
            icla += 1
            space = capacity - size_1
            i += size

        # too large to fit: mark for decomposition (stays in skeleton)
        else:
            if has_skel:
                skel[iskel] = node
                iskel += 1
            i += 1

        iroo += 1

    chunks[nchu] = icla
    return iroo, nchu, iskel


cdef inline void _ols_adkl_node(
    Py_ssize_t node,
    floating* dm_k,
    floating* adkl,
    Py_ssize_t* tree_0,
    Py_ssize_t* tacts_0,
) noexcept nogil:
    """Compute OLS lower-subtree distance from a new taxon to `node`."""
    cdef Py_ssize_t left = tree_0[node * 4]
    cdef Py_ssize_t right = tree_0[node * 4 + 1]
    if left == 0:
        adkl[node] = dm_k[right]
    else:
        adkl[node] = (
            tacts_0[left] * adkl[left] + tacts_0[right] * adkl[right]
        ) / tacts_0[node]


def _avgdist_taxon(
    floating[:, ::1] adk,
    Py_ssize_t taxon,
    floating[:, ::1] dm,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] tacts,
):
    """Calculate average distances between a new taxon (k) and lower subtrees.

    This function updates row 0 of `adk` (average distances from the taxon to the
    lower subtree of each existing node) via a reverse preorder traversal (Appendix 3
    of Desper and Gascuel, 2002), and initializes the root upper distance `adk[1, 0]`.
    Assumes `dm` is C-contiguous.

    Upper subtree distances for non-root nodes (`adk[1, 1:]`) are computed in a fused
    forward preorder pass inside :func:`_ols_min_branch_d2`.

    """
    cdef Py_ssize_t i
    cdef Py_ssize_t m = tacts[0] + 1
    cdef Py_ssize_t n = 2 * m - 3

    cdef floating* dm_k = &dm[taxon, 0]
    cdef floating* adkl = &adk[0, 0]
    cdef Py_ssize_t* tree_0 = &tree[0, 0]
    cdef Py_ssize_t* tacts_0 = &tacts[0]

    # Calculate the distance between taxon and the lower subtree of each node.
    for i in range(n - 1, -1, -1):
        _ols_adkl_node(order[i], dm_k, adkl, tree_0, tacts_0)

    # Assign upper distance of root.
    adk[1, 0] = dm_k[0]


def _avgdist_taxon_p(
    floating[:, ::1] adk,
    Py_ssize_t taxon,
    floating[:, ::1] dm,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] tacts,
    Py_ssize_t[::1] clades,
    Py_ssize_t[::1] chunks,
    Py_ssize_t[::1] roots,
    Py_ssize_t[::1] skel,
    Py_ssize_t nchu,
    Py_ssize_t iskel,
):
    """Parallel version of :func:`_avgdist_taxon` using :func:`_clade_chunk`.

    Computes lower subtree distances in parallel inside each clade in reverse
    preorder, then rolls up the upper skeleton (`skel`) nodes serially. Assumes `dm`
    is C-contiguous.

    """
    cdef Py_ssize_t ichu, icla, k, j
    cdef floating* dm_k = &dm[taxon, 0]
    cdef floating* adkl = &adk[0, 0]
    cdef Py_ssize_t* tree_0 = &tree[0, 0]
    cdef Py_ssize_t* tacts_0 = &tacts[0]

    for ichu in prange(nchu, nogil=True, schedule="dynamic"):
        for icla in range(chunks[ichu], chunks[ichu + 1]):
            k = roots[clades[icla]]
            for j in range(k + tacts[order[k]] * 2 - 2, k - 1, -1):
                _ols_adkl_node(order[j], dm_k, adkl, tree_0, tacts_0)

    for j in range(iskel - 1, -1, -1):
        _ols_adkl_node(skel[j], dm_k, adkl, tree_0, tacts_0)

    adk[1, 0] = dm_k[0]


cdef inline void _bal_adkl_node(
    Py_ssize_t node,
    floating* dm_k,
    floating* adkl,
    Py_ssize_t* tree_0,
) noexcept nogil:
    """Compute balanced lower-subtree distance from a new taxon to `node`."""
    cdef Py_ssize_t left = tree_0[node * 4]
    cdef Py_ssize_t right = tree_0[node * 4 + 1]
    if left == 0:
        adkl[node] = dm_k[right]
    else:
        adkl[node] = <floating>0.5 * (adkl[left] + adkl[right])


def _bal_avgdist_taxon(
    Py_ssize_t n,
    Py_ssize_t k,
    floating[:, ::1] dm,
    floating[:, ::1] adk,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
):
    r"""Calculate balanced average distances between a new taxon and lower subtrees.

    This function resembles :func:`_avgdist_taxon` but uses the balanced framework:
    it populates lower subtree distances (`adk[0, :n]`) in reversed preorder and
    initializes the root upper distance (`adk[1, 0]`). Upper subtree distances
    (`adk[1, 1:]`) are computed in a fused forward preorder pass inside
    :func:`_bal_min_branch`. Assumes `dm` is C-contiguous.

    """
    cdef Py_ssize_t i
    cdef floating* dm_k = &dm[k, 0]
    cdef floating* adkl = &adk[0, 0]
    cdef Py_ssize_t* tree_0 = &tree[0, 0]

    # Calculate distances to lower subtrees in reversed preorder (bottom-up).
    # This modifies the original algorithm, which is postorder. Both postorder and
    # reversed preorder guarantee that a node is visited after both of its children
    # have been visited.
    for i in range(n - 1, -1, -1):
        _bal_adkl_node(order[i], dm_k, adkl, tree_0)

    # distance to root (upper subtree of taxon 0)
    adk[1, 0] = dm_k[0]


def _bal_avgdist_taxon_p(
    Py_ssize_t k,
    floating[:, ::1] dm,
    floating[:, ::1] adk,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] sizes,
    Py_ssize_t[::1] clades,
    Py_ssize_t[::1] chunks,
    Py_ssize_t[::1] roots,
    Py_ssize_t[::1] skel,
    Py_ssize_t nchu,
    Py_ssize_t iskel,
):
    """Parallel version of :func:`_bal_avgdist_taxon` using :func:`_clade_chunk`.

    Computes balanced lower subtree distances in parallel inside each clade in
    reversed preorder, then rolls up the upper skeleton (`skel`) nodes serially.
    Assumes `dm` is C-contiguous.

    """
    cdef Py_ssize_t ichu, icla, r, j
    cdef floating* dm_k = &dm[k, 0]
    cdef floating* adkl = &adk[0, 0]
    cdef Py_ssize_t* tree_0 = &tree[0, 0]

    for ichu in prange(nchu, nogil=True, schedule="dynamic"):
        for icla in range(chunks[ichu], chunks[ichu + 1]):
            r = roots[clades[icla]]
            for j in range(r + sizes[order[r]] - 1, r - 1, -1):
                _bal_adkl_node(order[j], dm_k, adkl, tree_0)

    for j in range(iskel - 1, -1, -1):
        _bal_adkl_node(skel[j], dm_k, adkl, tree_0)

    adk[1, 0] = dm_k[0]


def _ols_lengths(
    floating[::1] lens,
    floating[::1] adm,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] tacts,
):
    r"""Calculate branch lengths of a tree based on the OLS framework.

    Using an average distance matrix between all pairs of subtrees.

    Implemented according to Eqs. 3 & 4 of Desper and Gascuel (2002). Intermediate
    calculations and the returned total tree length use double precision to avoid
    float32 rounding loss when evaluating convergence.

    Returns
    -------
    float
        Total OLS tree length accumulated in double precision.

    TODO: Can be parallelized. Although this isn't a bottlenecking step.

    """
    cdef Py_ssize_t node, left, right, parent, sibling
    cdef Py_ssize_t l_size, r_size, p_size, s_size
    cdef double lambda_, val, total = 0.0
    cdef Py_ssize_t m = tacts[0] + 1
    cdef Py_ssize_t n = 2 * m - 3
    cdef Py_ssize_t n2 = 2 * n - 3
    cdef floating* adm_0 = &adm[0]

    for node in range(1, n):
        left = tree[node, 0]
        parent = tree[node, 2]
        sibling = tree[node, 3]

        # External (terminal) branch: based on the triplet (iAB) of self (i), parent
        # (A), and sibling (B) (Eq. 4).
        if left == 0:
            val = 0.5 * (
                <double>_get_adm(adm_0, n2, parent, node)
                + <double>_get_adm(adm_0, n2, sibling, node)
                - <double>_get_adm(adm_0, n2, parent, sibling)
            )

        # Internal branch: based on the quartet (AB|CD) of parent (A, upper), sibling
        # (B), and children (C and D) (Eq. 3).
        else:
            right = tree[node, 1]
            l_size = tacts[left]
            r_size = tacts[right]
            p_size = m - tacts[parent]
            s_size = tacts[sibling]
            lambda_ = <double>(p_size * r_size + s_size * l_size) / <double>(
                (p_size + s_size) * (l_size + r_size)
            )
            val = 0.5 * (
                lambda_ * (
                    <double>_get_adm(adm_0, n2, parent, left)
                    + <double>_get_adm(adm_0, n2, sibling, right)
                )
                + (1.0 - lambda_) * (
                    <double>_get_adm(adm_0, n2, parent, right)
                    + <double>_get_adm(adm_0, n2, sibling, left)
                )
                - (
                    <double>_get_adm(adm_0, n2, parent, sibling)
                    + <double>_get_adm(adm_0, n2, left, right)
                )
            )
        lens[node] = <floating>val
        total += val

    # root branch (pair (0, x) sits at index x - 1)
    left, right = tree[0, 0], tree[0, 1]
    val = 0.5 * (
        <double>adm_0[left - 1]
        + <double>adm_0[right - 1]
        - <double>_get_adm(adm_0, n2, left, right)
    )
    lens[0] = <floating>val
    total += val
    return total


def _ols_lengths_d2(
    floating[::1] lens,
    floating[:, ::1] ad2,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] tacts,
):
    r"""Calculate branch lengths of a tree based on an OLS framework.

    Using only average distances between pairs of distant-2 subtrees.

    This function produces the same result as `_ols_lengths`. The latter relies on
    Eq. 3 of Desper and Gascuel (2002), which involves distances between distant-3
    subtrees. Therefore, we need to modify the equation such that it only takes
    distances between distant-2 subtrees as input.

    Specifically, with the following local structure:

                |
              parent
              /   \
           node  sibling
           /  \
        left  right

    We will need to calculate the distances between left / right (lower) and parent
    (upper) / sibling (lower). This can be achieved by (according to Fig. 2a):

        d(left(L), parent(U)) = d(left(L), node(U)) + d(node(L), parent(U))
            - d(node(L), node(U))

    Do the same for d(right(L), parent(U)), d(left(L), sibling(L)), and d(right(L),
    sibling(L)). Plug results into Eq. 3, we will get:

        l(node) = 0.5 * (
            d(left(L), parent(U)) + d(right(L), parent(U)) + d(node(L), parent(U))
            + d(node(L), sibling(U)) - d(sibling(L), parent(U)) - d(left(L), right(L))
        ) - d(node(L), node(U))

    Note that this equation is free of the lambda factor.

    Here, d(node(L), node(U)) is the distance between the lower and upper subtrees of
    the same node. This can be calculated using the equation in A4.1(c):

        d(node(L), node(U)) = (|sibling(L)| * d(node(L), sibling(L)) + |parent(U)|
            * d(node(L), parent(U))) / |node(U)|

    Therefore, we will get l(node).

    """
    cdef Py_ssize_t node, left, sibling
    cdef Py_ssize_t m = tacts[0] + 1
    cdef Py_ssize_t n = 2 * m - 3

    cdef floating* ad2l = &ad2[0, 0]
    cdef floating* ad2u = &ad2[1, 0]

    for node in range(1, n):
        left = tree[node, 0]

        # External (terminal) branch: based on Eq. 4 of the paper.
        if left == 0:
            lens[node] = <floating>0.5 * (
                ad2l[node] + ad2u[node] - ad2u[tree[node, 3]]
            )

        # Internal branch: based on the equation discussed above.
        else:
            sibling = tree[node, 3]
            lens[node] = <floating>0.5 * (
                ad2u[left]
                + ad2u[tree[node, 1]]
                + ad2u[node]
                + ad2l[node]
                - ad2u[sibling]
                - ad2l[left]
            ) - (
                tacts[sibling]
                * ad2l[node]
                + (m - tacts[tree[node, 2]])
                * ad2u[node]
            ) / (m - tacts[node])

    # root branch
    left = tree[0, 0]
    lens[0] = <floating>0.5 * (ad2u[left] + ad2u[tree[0, 1]] - ad2l[left])


def _bal_lengths(
    floating[::1] lens,
    floating[::1] adm,
    Py_ssize_t[:, ::1] tree,
):
    r"""Calculate branch lengths of a tree based on the balanced framework.

    Using a balanced average distance matrix between all pairs of subtrees.

    This function resembles :func:`_ols_lengths` but it uses the balanced framework.
    Intermediate calculations and the returned total tree length use double precision
    to avoid float32 rounding loss when evaluating convergence.

    Implemented according to Eqs. 3 & 4 and the description on top of pg. 691 of Desper
    and Gascuel (2002).

    Returns
    -------
    float
        Total balanced tree length accumulated in double precision.

    """
    cdef Py_ssize_t n = tree.shape[0]
    cdef Py_ssize_t n2 = 2 * n - 3
    cdef Py_ssize_t node, left, right, parent, sibling
    cdef double val, total = 0.0
    cdef floating* adm_0 = &adm[0]

    for node in range(1, n):
        left, parent, sibling = tree[node, 0], tree[node, 2], tree[node, 3]

        # node is tip
        if left == 0:
            val = 0.5 * (
                <double>_get_adm(adm_0, n2, parent, node)
                + <double>_get_adm(adm_0, n2, sibling, node)
                - <double>_get_adm(adm_0, n2, parent, sibling)
            )

        # node is internal
        else:
            right = tree[node, 1]
            val = 0.25 * (
                <double>_get_adm(adm_0, n2, parent, left)
                + <double>_get_adm(adm_0, n2, sibling, right)
                + <double>_get_adm(adm_0, n2, parent, right)
                + <double>_get_adm(adm_0, n2, sibling, left)
            ) - 0.5 * (
                <double>_get_adm(adm_0, n2, parent, sibling)
                + <double>_get_adm(adm_0, n2, left, right)
            )
        lens[node] = <floating>val
        total += val

    left, right = tree[0, 0], tree[0, 1]
    val = 0.5 * (
        <double>adm_0[left - 1]
        + <double>adm_0[right - 1]
        - <double>_get_adm(adm_0, n2, left, right)
    )
    lens[0] = <floating>val
    total += val
    return total


cdef inline floating _ols_branch_step(
    Py_ssize_t node,
    Py_ssize_t m,
    floating* lens,
    floating* ad2l,
    floating* ad2u,
    floating* adkl,
    floating* adku,
    Py_ssize_t* tree,
    Py_ssize_t* tacts,
) noexcept nogil:
    """Update `adku[node]` and OLS length change `lens[node]` for a single node."""
    cdef Py_ssize_t base = node * 4
    cdef Py_ssize_t parent = tree[base + 2]
    cdef Py_ssize_t sibling = tree[base + 3]
    cdef Py_ssize_t size = tacts[node]
    cdef Py_ssize_t tact_p = tacts[parent]
    cdef Py_ssize_t p_size = m - tact_p
    cdef Py_ssize_t s_size = tact_p - size
    cdef floating numerator, lambda_0, lambda_1, L

    # NOTE: `adku[node]` is only read by children (or if `node` is chosen as target),
    # so tips could be skipped via `if size > 1`. However, tips (~50% of nodes) are
    # scattered in preorder, making that branch poorly predicted and slower than
    # computing `adku[node]` unconditionally.
    adku[node] = (p_size * adku[parent] + s_size * adkl[sibling]) / (m - size)

    numerator = s_size + size * p_size
    lambda_0 = numerator / (tact_p * (p_size + 1))
    lambda_1 = numerator / ((m - size) * (size + 1))

    # factor 0.5 is omitted; `<floating>1` avoids float32 -> double promotion
    lens[node] = L = lens[parent] + (
        (lambda_0 - lambda_1) * (adkl[sibling] + ad2u[node])
        + (lambda_1 - <floating>1) * (ad2l[node] + adku[parent])
        + (<floating>1 - lambda_0) * (ad2u[sibling] + adkl[node])
    )
    return L


def _ols_min_branch_d2(
    floating[::1] lens,
    floating[:, ::1] ad2,
    floating[:, ::1] adk,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] tacts,
):
    r"""Find the branch with the minimum length change after inserting a new taxon.

    It returns the preorder index of the node at the lower end of the branch, and
    simultaneously fills upper subtree distances (`adk[1, 1:]`) during the forward
    preorder traversal (fused from Pass 2 of Appendix 3).

    Implemented according to Eq. 7 of Desper and Gascuel (2002).

    IMPORTANT NOTE: Should there are ties (which are common), this function returns
    the first minimum branch seen during preorder traversal. This behavior resembles
    FastME. Alternatively, one can return the first minimum branch by the order of
    addition using `return lens[:n].argmin()`, which could produce different results
    at the presence of ties. It must be noted that all candidates in a tie are equally
    optimal in the current iteration of the greedy algorithm.

    """
    cdef Py_ssize_t i
    cdef floating L
    cdef Py_ssize_t min_i = 0
    cdef floating min_len = 0
    cdef Py_ssize_t m = tacts[0] + 1
    cdef Py_ssize_t n = 2 * m - 3

    cdef floating* lens_0 = &lens[0]
    cdef floating* ad2l = &ad2[0, 0]
    cdef floating* ad2u = &ad2[1, 0]
    cdef floating* adkl = &adk[0, 0]
    cdef floating* adku = &adk[1, 0]
    cdef Py_ssize_t* tree_0 = &tree[0, 0]
    cdef Py_ssize_t* tacts_0 = &tacts[0]

    # Traverse tree in preorder, updating `adku` and calculating length change of each
    # branch from its parent branch.
    for i in range(1, n):
        L = _ols_branch_step(
            order[i], m, lens_0, ad2l, ad2u, adkl, adku, tree_0, tacts_0
        )
        if L < min_len:
            min_len, min_i = L, i

    return min_i


def _ols_min_branch_d2_p(
    floating[::1] lens,
    floating[:, ::1] ad2,
    floating[:, ::1] adk,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] tacts,
    Py_ssize_t[::1] clades,
    Py_ssize_t[::1] chunks,
    Py_ssize_t[::1] roots,
    floating[::1] rlens,
    Py_ssize_t iroo,
    Py_ssize_t nchu,
):
    r"""Parallel version of :func:`_ols_min_branch_d2`.

    Uses the clade chunking produced by :func:`_clade_chunk`: runs a serial forward
    pass over `roots` (skeleton nodes and clade roots), evaluates all disjoint clades
    in parallel, and reduces across `roots` in preorder to preserve exact
    first-minimum tie-breaking.

    """
    cdef Py_ssize_t ichu, icla, k, j
    cdef Py_ssize_t csize, min_i, min_node
    cdef floating L, min_len
    cdef Py_ssize_t m = tacts[0] + 1

    cdef floating* lens_0 = &lens[0]
    cdef floating* ad2l = &ad2[0, 0]
    cdef floating* ad2u = &ad2[1, 0]
    cdef floating* adkl = &adk[0, 0]
    cdef floating* adku = &adk[1, 0]
    cdef Py_ssize_t* tree_0 = &tree[0, 0]
    cdef Py_ssize_t* tacts_0 = &tacts[0]

    # Serial forward pass over skeleton nodes and clade roots.
    rlens[0] = 0.0
    for k in range(1, iroo):
        rlens[k] = _ols_branch_step(
            order[roots[k]], m, lens_0, ad2l, ad2u, adkl, adku, tree_0, tacts_0
        )

    # Parallel forward pass within disjoint clades.
    for ichu in prange(nchu, nogil=True, schedule="dynamic"):
        for icla in range(chunks[ichu], chunks[ichu + 1]):
            k = clades[icla]
            min_i = roots[k]
            min_node = order[min_i]
            min_len = lens[min_node]
            csize = tacts[min_node] * 2 - 1
            for j in range(min_i + 1, min_i + csize):
                L = _ols_branch_step(
                    order[j], m, lens_0, ad2l, ad2u, adkl, adku, tree_0, tacts_0
                )
                if L < min_len:
                    min_len, min_i = L, j
            roots[k] = min_i
            rlens[k] = min_len

    # Serial reduction in preorder (guarantees exact first-minimum tie-breaking).
    min_len = 0.0
    min_i = 0
    for k in range(iroo):
        L = rlens[k]
        if L < min_len:
            min_len, min_i = L, roots[k]
    return min_i


cdef inline floating _bal_branch_step(
    Py_ssize_t node,
    Py_ssize_t n2,
    floating* lens,
    floating* adm,
    floating* adkl,
    floating* adku,
    Py_ssize_t* tree,
) noexcept nogil:
    """Update `adku[node]` and balanced length change `lens[node]` for a node."""
    cdef Py_ssize_t base = node * 4
    cdef Py_ssize_t parent = tree[base + 2]
    cdef Py_ssize_t sibling = tree[base + 3]
    cdef Py_ssize_t pbase = parent * 4
    adku[node] = <floating>0.5 * (adku[parent] + adkl[sibling])
    # NOTE: `node` and `sibling` are looked up via `parent` to stay branchless.
    cdef floating length = lens[parent] + (
        _get_adm(adm, n2, parent, sibling)  # parent-sibling
        + adkl[node]
        - _get_adm(adm, n2, tree[pbase], tree[pbase + 1])  # node-sibling
        - adku[parent]
    )
    lens[node] = length
    return length


def _bal_min_branch(
    Py_ssize_t n,
    floating[::1] lens,
    floating[::1] adm,
    floating[:, ::1] adk,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
):
    """Find the branch with the minimum length change after inserting a new taxon.

    This function resembles :func:`_ols_min_branch_d2` (including filling upper
    subtree distances `adk[1, 1:]` during the forward preorder traversal), but it
    1) uses the balanced framework and 2) calculates based on the entire matrix.
    See also the note of the latter.

    Implemented according to Eq. 10 of Desper and Gascuel (2002).

    """
    cdef Py_ssize_t i
    cdef Py_ssize_t n2 = 2 * order.shape[0] - 3
    cdef floating length

    cdef floating* lens_0 = &lens[0]
    cdef floating* adkl = &adk[0, 0]
    cdef floating* adku = &adk[1, 0]
    cdef floating* adm_0 = &adm[0]
    cdef Py_ssize_t* tree_0 = &tree[0, 0]

    cdef Py_ssize_t min_i = 0
    cdef floating min_len = 0

    # Identify the smallest branch length change through a preorder traversal.
    # NOTE: Length change of root (`lens[0]`) has been set to zero.
    for i in range(1, n):
        length = _bal_branch_step(
            order[i], n2, lens_0, adm_0, adkl, adku, tree_0
        )
        if length < min_len:
            min_len, min_i = length, i

    return min_i


def _bal_min_branch_p(
    floating[::1] lens,
    floating[::1] adm,
    floating[:, ::1] adk,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] sizes,
    Py_ssize_t[::1] clades,
    Py_ssize_t[::1] chunks,
    Py_ssize_t[::1] roots,
    floating[::1] rlens,
    Py_ssize_t iroo,
    Py_ssize_t nchu,
):
    r"""Find the branch with the minimum length change after inserting a new taxon.

    This is the parallel version of :func:`_bal_min_branch`, using the clade chunking
    produced by :func:`_clade_chunk`. It computes length changes serially for `roots`
    (skeleton nodes and clade roots), evaluates all disjoint clades in parallel (updating
    each clade's root entry to its local minimum), and compares across `roots` in
    preorder to guarantee exact first-minimum tie-breaking.

    """
    cdef Py_ssize_t ichu, icla, k, j
    cdef Py_ssize_t min_i, min_node
    cdef Py_ssize_t n2 = 2 * order.shape[0] - 3
    cdef floating length, min_len

    cdef floating* lens_0 = &lens[0]
    cdef floating* adkl = &adk[0, 0]
    cdef floating* adku = &adk[1, 0]
    cdef floating* adm_0 = &adm[0]
    cdef Py_ssize_t* tree_0 = &tree[0, 0]

    # Serial phase: calculate length changes for skeleton nodes and clade roots.
    rlens[0] = 0.0
    for k in range(1, iroo):
        rlens[k] = _bal_branch_step(
            order[roots[k]], n2, lens_0, adm_0, adkl, adku, tree_0
        )

    # Parallel phase: do calculations within chunks of clades.
    for ichu in prange(nchu, nogil=True, schedule="dynamic"):
        for icla in range(chunks[ichu], chunks[ichu + 1]):
            k = clades[icla]
            min_i = roots[k]
            min_node = order[min_i]
            min_len = lens[min_node]
            for j in range(min_i + 1, min_i + sizes[min_node]):
                length = _bal_branch_step(
                    order[j], n2, lens_0, adm_0, adkl, adku, tree_0
                )
                if length < min_len:
                    min_len, min_i = length, j
            roots[k] = min_i
            rlens[k] = min_len

    # Finally, identify the global minimum length change by comparing the roots.
    # Note that "roots" are no longer roots of clades, but can be replaced with
    # nodes descending from them.
    min_len, min_i = 0.0, 0
    for k in range(iroo):
        length = rlens[k]
        if length < min_len:
            min_len, min_i = length, roots[k]

    return min_i


def _avgdist_d2_insert(
    floating[:, ::1] ad2,
    Py_ssize_t itag,
    floating[:, ::1] adk,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] tacts,
    Py_ssize_t[::1] spine,
    Py_ssize_t[::1] sibs,
    floating[::1] sav_sp,
    floating[::1] sav_sb,
    bint parallel=False,
):
    r"""Update average distances between distant-2 subtrees after taxon insertion.

    This function will update `ad2`, a float array of (2, n) representing pairwise
    distances between all distant-2 subtrees in the tree. Here, `distant-2 subtrees`
    refer to subtrees that are two branches away from each other. Specifically, there
    are two scenarios:

    - Row 0 (`ad2l`): Distance between the lower subtree of a node and that of its
      sibling (same value stored on both siblings; 0 at root).
    - Row 1 (`ad2u`): Distance between the lower subtree of each non-root node and
      the upper subtree of its parent.

    This function assumes that the taxon will be inserted into the branch connecting
    the target node and its parent. After insertion, the taxon will become the right
    sibling of the target.

                                    parent
             parent                  /  \
             /  \        =>       link  sibling
        target  sibling           /  \
                             target  taxon (k)

    Every non-root node outside the O(log n) spine and its direct siblings receives
    the same independent update to `ad2u[node]`. We therefore save the O(log n) spine
    and sibling values, run a single contiguous flat loop over `1..n-1` (optionally
    parallelized via `use_threads_if=parallel`), restore the untouched direct
    siblings, and apply the exact spine updates.

    This function should be executed *before* calling :func:`_insert_taxon`, which will
    mutate the tree.

    Implemented according to Eq. 8 of Desper and Gascuel (2002).

    """
    # total taxon count (all tips plus root)
    cdef Py_ssize_t m = tacts[0] + 1

    # total node count
    cdef Py_ssize_t n = 2 * m - 3

    # node indices as in tree
    cdef Py_ssize_t tag = order[itag]   # target node
    cdef Py_ssize_t lnk = n             # link node
    cdef Py_ssize_t kay = n + 1         # new taxon (k)
    cdef Py_ssize_t node, curr          # any node and current node
    cdef Py_ssize_t par, sib, lft, rgt  # parent, sibling, left and right children

    # taxon counts and spine counters
    cdef Py_ssize_t tact = tacts[tag]
    cdef Py_ssize_t tact_1 = tact + 1
    cdef Py_ssize_t cpar, d, s
    cdef floating old_tag_u, old_tag_l

    # row pointers
    cdef floating* ad2l = &ad2[0, 0]
    cdef floating* ad2u = &ad2[1, 0]
    cdef floating* adkl = &adk[0, 0]
    cdef floating* adku = &adk[1, 0]

    ###### Special case: insert into the root branch. ######

    if tag == 0:

        # Assign taxon counts of special nodes.
        tacts[kay] = 1
        tacts[lnk] = tact

        # k (lower) to root (parent, upper): pre-calculated
        ad2u[kay] = adku[0]

        # k (lower) to link (sibling, lower): equals to k to root (lower)
        ad2l[lnk] = ad2l[kay] = adkl[0]

        # Link (lower) to root (parent, upper): de novo calculation according to the
        # equation in A4.1(b). It is basically the distance between the upper and lower
        # subtrees of the root itself.
        lft, rgt = tree[0, 0], tree[0, 1]
        ad2u[lnk] = (tacts[lft] * ad2u[lft] + tacts[rgt] * ad2u[rgt]) / tact

        # Calculate all node (lower) to parent (upper, containing k) distances. These
        # parents include the new link.
        for node in prange(1, n, nogil=True, use_threads_if=parallel):
            cpar = m - tacts[tree[node, 2]]
            ad2u[node] = (adkl[node] + ad2u[node] * cpar) / (cpar + 1)

        # Finally, update the taxon count of root.
        tacts[0] = tact_1

        return

    ###### Regular case: insert into any other branch. ######

    # Walk up the spine (target to child of root) and save old `ad2u` values of spine
    # nodes and their direct siblings before running the contiguous flat update.
    d = 0
    curr = tag
    while curr != 0:
        sib = tree[curr, 3]
        spine[d] = curr
        sibs[d] = sib
        sav_sp[d] = ad2u[curr]
        sav_sb[d] = ad2u[sib]
        d += 1
        curr = tree[curr, 2]

    # Contiguous flat update across all existing nodes 1..n-1: node (lower) to parent
    # (upper, containing k).
    for node in prange(1, n, nogil=True, use_threads_if=parallel):
        cpar = m - tacts[tree[node, 2]]
        ad2u[node] = (adkl[node] + ad2u[node] * cpar) / (cpar + 1)

    # Restore untouched direct siblings (their parent's upper subtree lacks k).
    for s in range(d):
        ad2u[sibs[s]] = sav_sb[s]

    # Assign taxon counts of special nodes.
    tacts[kay] = 1
    tacts[lnk] = tact_1

    # Distances around the insertion point (target, link, k, parent, sibling).
    par = tree[tag, 2]
    sib = sibs[0]
    old_tag_u = sav_sp[0]
    old_tag_l = ad2l[tag]

    # Distance between k (lower) and link (parent, upper) equals to that between k and
    # the upper subtree of target.
    ad2u[kay] = adku[tag]

    # Distance between target (lower) and link (parent, upper) using A4.1(c).
    ad2u[tag] = (tacts[sib] * old_tag_l + (m - tacts[par]) * old_tag_u) / (m - tact)

    # Distance between link (lower, containing k) and parent (upper), and between
    # target and k (siblings under link) and link and sibling (siblings under parent).
    ad2u[lnk] = (adku[par] + old_tag_u * tact) / tact_1
    ad2l[tag] = ad2l[kay] = adkl[tag]
    ad2l[lnk] = ad2l[sib] = (adkl[sib] + old_tag_l * tact) / tact_1

    # Update remaining ancestors along the spine (from parent of target up to root).
    for s in range(1, d):
        curr = spine[s]
        par = tree[curr, 2]
        sib = sibs[s]
        tact = tacts[curr]
        tact_1 = tact + 1
        ad2u[curr] = (adku[par] + sav_sp[s] * tact) / tact_1
        ad2l[curr] = ad2l[sib] = (adkl[sib] + ad2l[curr] * tact) / tact_1
        tacts[curr] = tact_1

    # Add k to taxon count of root.
    tacts[0] += 1


def _bal_avgdist_insert(
    Py_ssize_t n,
    Py_ssize_t itag,
    floating[::1] adm,
    floating[:, ::1] adk,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] sizes,
    Py_ssize_t[::1] deeps,
    floating[::1] diffs,
    floating[::1] npots,
    Py_ssize_t[::1] ancs,
    Py_ssize_t[::1] ancx,
):
    r"""Update balanced average distance matrix after taxon insertion.

    This function resembles :func:`_avgdist_d2_insert` but it 1) uses the balanced
    framework and, 2) updates the entire matrix (`adm`), which makes it the dominant
    term of the entire algorithm.

    This function is the serial version. A parallel version can be found in
    :func:`_bal_avgdist_insert_p`.

    ***

    This function assumes that the taxon will be inserted into the branch connecting
    the target node and its parent. After insertion, the taxon will become the right
    sibling of the target.

                                    parent
             parent                  /  \
             /  \        =>       link  sibling
        target  sibling           /  \
                             target  taxon (k)

    `adm` is sized for the full node capacity ``N = order.shape[0]`` (see module notes
    in ``_me.py``).

                 anc3 (root)
                 /   \
              anc2    x
             /   \
            +    anc1
           /     /   \
          +   link    x
              /  \
         target  taxon (k)
           /
          o
         / \
        o   o

    The tree can be partitioned into two parts: 1) the clade descending from target
    (o) and 2) the clades that are cousins to the target, which in turn are divided
    into left cousins (+) and right cousins (x). These clades can be identified by
    navigating all ancestors of target up to root.

    0. For a tree with N taxa, the number of ancestors (i.e., depth) of any node is
       between O(logN) (balanced tree, best case) and O(N) (skewed tree, worst case).

    The distances to be updated can be divided into two compute-intensive categories:

    1. Within each clade (o, + and x), the distance between the upper subtree of each
       ancestor and the lower subtree of each of its descendants needs to be updated.
       The total number of ancestor-descendant pairs (i.e., sum of depths) is between
       O(nlogn) (balanced tree, best case) and O(n^2) (skewed tree, worst case).

    2. Within each cousin clade (+ and x), the distance between the lower subtree of
       each node and the lower subtree of each ancestor of target needs to be updated.

    ***

    Several additional arrays are involved:

    - `sizes` stores the number of nodes (including self) within the clade descending
      from each node. It facilitates the determination of range of node constituting
      the clade.

    - `deeps` stores the number of branches from each node to root (i.e., depth). It
      facilitates the calculation of path distance between two arbitrary nodes.

    - `npots` is a pre-calculated array of 2^(-l) powers (l is the depth difference
      between two nodes).

    - `ancs` is an integer array storing ancestral nodes of target.

    - `ancx` is an integer array storing condensed row offsets (`_adm_off`) of
      ancestral nodes of target. It facilitates locating individual cells in `adm`.

    """
    # node indices as in tree
    cdef Py_ssize_t a
    cdef Py_ssize_t tag = order[itag]   # target node
    cdef Py_ssize_t lnk = n             # link node
    cdef Py_ssize_t kay = n + 1         # new taxon (k)
    cdef Py_ssize_t par = tree[tag, 2]  # parent
    cdef Py_ssize_t sib = tree[tag, 3]  # sibling
    cdef Py_ssize_t cur                 # current
    cdef Py_ssize_t anc, anc_j          # ancestor
    cdef Py_ssize_t lft                 # left child

    # node indices as in order
    cdef Py_ssize_t i, j
    cdef Py_ssize_t icur, ianc, icuz, istart, iend

    # sizes (number of nodes in clade)
    cdef Py_ssize_t size = sizes[tag]
    cdef Py_ssize_t s_cur, s_cuz

    # depths (number of branches to root)
    cdef Py_ssize_t deep = deeps[tag]

    # intermediate variables
    cdef floating cell    # specific value in `adm` (a matrix)
    cdef floating diff    # difference of distance; usually from `adk`
    cdef floating npot    # negative power of 2; from `npots`
    cdef floating half = 0.5

    cdef floating* adkl = &adk[0, 0]
    cdef floating* adku = &adk[1, 0]
    cdef floating* adm_0 = &adm[0]

    cdef Py_ssize_t deg  # number of branches between two nodes
    cdef Py_ssize_t lvl  # number of branches above target's parent
    cdef Py_ssize_t n2 = 2 * order.shape[0] - 3
    cdef Py_ssize_t off_t, off_a, off_r, idx_ta
    cdef floating* npots_2 = &npots[2]  # power array offset

    sizes[kay] = 1  # k is a tip with size = 1

    ##### Special case: insert into the root branch. #####

    #    root (target)      root
    #    /  \               /  \
    # left  right   =>   link  taxon (k)
    #                    /  \
    #                 left  right

    if itag == 0:
        # Update sizes and deeps (see illustration above).
        sizes[0] = n + 2
        sizes[lnk] = n
        deeps[lnk] = deeps[kay] = 1

        # Transfer distance between k and root (upper); root is node 0 -> index k - 1.
        adm_0[kay - 1] = adku[0]

        # k to link: equals to k to root (lower).
        adm_0[_adm_off(lnk, n2) + kay] = adkl[0]

        # Root to link: de novo calculation according to the equation in A4.1(b). It is
        # basically the distance between the upper and lower subtrees of the root.
        adm_0[lnk - 1] = half * (adm_0[tree[0, 0] - 1] + adm_0[tree[0, 1] - 1])

        # Iterate over all nodes but root (first in preorder). It is important to do
        # this in reverse preorder, such that the intermediates (see below) of all
        # descendants of a node are already calculated when they are used.
        for i in range(n - 1, 0, -1):
            a = order[i]
            off_a = _adm_off(a, n2)

            # Transfer distances between the node (lower) and k.
            adm_0[off_a + kay] = diff = adkl[a]
            cell = adm_0[a - 1]

            # Calculate the distance between the node (lower) and link (upper, with two
            # taxa (0 and k) added) using Eq. 8.
            adm_0[off_a + lnk] = half * (diff + cell)

            # Store intermediate in `diffs` for reuse in the loop below.
            diffs[i] = diff - cell

            # Update depth (entire tree +1 deeper).
            # NOTE: Although depth is unnecessary for tips, having an `if` check here
            # may not benefit performance because interleaved internal/tips are bad for
            # branch prediction.
            deeps[a] = deg = deeps[a] + 1

            # Calculate the distances between the node (upper, containing k) and each
            # of its descendants (lower). We can now reuse the intermediate calculated
            # above. The order of iteration is not important.
            npot = npots[deg]
            for j in range(i + 1, i + sizes[a]):
                adm_0[_adm_idx(a, off_a, order[j], n2)] += npot * diffs[j]

            # NOTE: `npots[deg] * num` can be replaced with `xldexp(num, -deg)`, but
            # tests found the current method is faster.

        return

    ##### Regular case: insert into any other branch. #####

    #     parent               parent
    #     /    \               /    \
    # target  sibling   =>   link  sibling
    #                        /  \
    #                   target  taxon (k)

    ### Step 1: Distances around the insertion point. ###

    # Update sizes and deeps.
    sizes[lnk] = size + 2
    deeps[lnk] = deep = deeps[tag]
    deeps[kay] = deeps[tag] = deep + 1
    off_t = _adm_off(tag, n2)

    # Distance between k (lower) and link (upper) equals to that between k and the
    # upper subtree of target.
    adm_0[_adm_off(lnk, n2) + kay] = adku[tag]

    # Distance between target (lower) and link (upper) needs to be calculated using the
    # equation in A4.1(c). Basically, it is the distance between the lower and upper
    # subtrees of the same target.
    cell = _get_adm(adm_0, n2, tag, sib)
    adm_0[off_t + lnk] = half * (cell + _get_adm(adm_0, n2, par, tag))

    # Transfer pre-calculated distance between target (lower) and k (lower).
    adm_0[off_t + kay] = adkl[tag]

    ### Step 2: Distances within the clade below target. ###

    # Locate the clade below target (excluding target).
    for i in range(itag + size - 1, itag, -1):
        a = order[i]
        off_a = _adm_off(a, n2)

        # Transfer pre-calculated distance between k (lower) and any node within
        # the clade (lower).
        adm_0[off_a + kay] = diff = adkl[a]

        # Distance between any descendant (lower) and link (upper) equals to that to
        # target.
        idx_ta = off_t + a if tag < a else off_a + tag
        adm_0[off_a + lnk] = cell = adm_0[idx_ta]

        # Calculate the distance between each descendant (lower) and target (upper).
        adm_0[idx_ta] = half * (diff + cell)

        diffs[i] = diff - cell
        deeps[a] = deg = deeps[a] + 1

        # Within the clade, find all ancestor (a) - descendant (b) pairs, and calculate
        # the distance between a (upper, with k) and b (lower).
        npot = npots[deg - deep]
        for j in range(i + 1, i + sizes[a]):
            adm_0[_adm_idx(a, off_a, order[j], n2)] += npot * diffs[j]

    ### Step 3: Distances among nodes outside the clade. ###

    # Iterate over ancestors of target in ascending order till root.
    lvl = 0
    deg = 2 - deep
    icur = itag
    s_cur = size
    while icur:
        cur = order[icur]

        # Determine ancestor node and its row offset in `adm`.
        ancs[lvl] = anc = tree[cur, 2]
        ancx[lvl] = off_r = _adm_off(anc, n2)

        # Transfer the pre-calculated distance between k and ancestor (upper).
        adm_0[off_r + kay] = diff = adku[anc]

        # Calculate the distance between link (lower, with k) and ancestor (upper).
        cell = adm_0[off_r + tag if anc < tag else off_t + anc]
        adm_0[off_r + lnk] = half * (diff + cell)

        # Calculate the distance between each previous ancestor (lower, with k)
        # and the current ancestor (upper).
        diff -= cell
        for i in range(lvl):
            anc_j = ancs[i]
            adm_0[off_r + anc_j if anc < anc_j else ancx[i] + anc] += npots_2[i] * diff

        # Determine the preorder bounds of the cousin clade (right or left).
        if (lft := tree[anc, 0]) == cur:
            ianc = icur - 1
            icuz = icur + s_cur
            s_cuz = sizes[order[icuz]]
            istart = icuz + s_cuz - 1
            iend = icuz - 1
        else:
            s_cuz = sizes[lft]
            ianc = icur - s_cuz - 1
            istart = ianc + s_cuz
            iend = ianc

        # Locate the cousin clade descending from the ancestor (including cousin).
        for i in range(istart, iend, -1):
            a = order[i]
            off_a = _adm_off(a, n2)

            # Transfer the pre-calculated distances between k and each descendant
            # (lower).
            adm_0[off_a + kay] = diff = adkl[a]

            # Calculate the distance between link (lower, with k) and each descendant
            # (lower).
            cell = adm_0[off_t + a if tag < a else off_a + tag]
            adm_0[off_a + lnk] = half * (diff + cell)

            diffs[i] = diff = diff - cell  # intermediate

            # Calculate the distance between each previous ancestor (lower, with k)
            # and each descendant (lower).
            for j in range(lvl):
                anc_j = ancs[j]
                adm_0[off_a + anc_j if a < anc_j else ancx[j] + a] += npots_2[j] * diff

            # Calculate the distance between a (upper, with k) and each of its
            # descendants (lower).
            npot = npots[deeps[a] + deg]
            for j in range(i + 1, i + sizes[a]):
                adm_0[_adm_idx(a, off_a, order[j], n2)] += npot * diffs[j]

        # level up
        icur = ianc
        s_cur = sizes[anc]
        sizes[anc] += 2  # every ancestor size +2 (link and k added)
        lvl += 1
        deg += 2


def _calc_tacts(
    Py_ssize_t n,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] tacts,
):
    """Calculate the number of taxa (tips) descending from each node."""
    cdef Py_ssize_t i, node, lft
    for i in range(n - 1, -1, -1):
        node = order[i]
        if lft := tree[node, 0]:
            tacts[node] = tacts[lft] + tacts[tree[node, 1]]
        else:
            tacts[node] = 1


def _calc_sizes(
    Py_ssize_t n,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] sizes,
):
    """Calculate the number of nodes within each clade (including root).

    NOTE: size = tact * 2 - 1

    """
    cdef Py_ssize_t i, node, lft
    for i in range(n - 1, -1, -1):
        node = order[i]
        if lft := tree[node, 0]:
            sizes[node] = sizes[lft] + sizes[tree[node, 1]] + 1
        else:
            sizes[node] = 1


def _calc_deeps(
    Py_ssize_t n,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] deeps,
):
    """Calculate the number of branches from root to each node (i.e., depth)."""
    cdef Py_ssize_t i, node
    deeps[0] = 0  # root
    for i in range(1, n):
        node = order[i]
        deeps[node] = deeps[tree[node, 2]] + 1


def _calc_pairs(
    Py_ssize_t n,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] sizes,
    Py_ssize_t[::1] pairs,
):
    """Calculate the number of ancestor-descendant pairs within each clade.

    This function is executed after completing the serial phase and before entering the
    parallel phase. The `pairs` array is useful in the distribution of workloads across
    threads. It can be updated accumulatively as the tree grows. This function merely
    creates the initial status. Additionally, this function is useful for test purpose.

    The total number of ancestor-descendant pairs equals to the sum of depths of nodes
    within a clade.

    """
    cdef Py_ssize_t i, a, lft, rgt
    for i in range(n - 1, -1, -1):  # traverse tree in reverse preorder
        a = order[i]
        if lft := tree[a, 0]:
            rgt = tree[a, 1]
            pairs[a] = pairs[lft] + pairs[rgt] + sizes[lft] + sizes[rgt]
        else:
            pairs[a] = 0


def _bal_insert_plan(
    Py_ssize_t n,
    Py_ssize_t itag,
    floating[::1] adm,
    floating[:, ::1] adk,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] sizes,
    Py_ssize_t[::1] deeps,
    Py_ssize_t[::1] pairs,
    floating[::1] diffs,
    Py_ssize_t[::1] ancs,
    Py_ssize_t[::1] ancx,
    Py_ssize_t[::1] segs,
    Py_ssize_t[::1] lvls,
    Py_ssize_t[::1] oops,
    bint flat=True,
):
    r"""Update balanced average distance matrix after taxon insertion.

    This function resembles `_bal_avgdist_insert` but it doesn't involve the nested for
    loops to calculate the distances between subtree pairs, which is the dominant part
    of the algorithm (between O(nlogn) and O(n^2)). Instead, it merely identifies these
    pairs for subsequent parallel calculation.

    To do so, it navigates from the target node upward to the root, marking ancestor
    and cousin nodes, which indicate "segments" of the preorder with the same degree
    from the insertion site, thus defining the behavior of the nested calculations in
    each segment.

    Optionally, it calculates the distance between each node and the special nodes (new
    taxon, link, target), which is O(n). In phase 2 (see `_bme`), this is enabled, but
    in phase 3 this is disabled and deferred to a separate parallel function.

    ***

    It is easy to know that there can be no more than n segments (when every node is
    its own segment). The actual bounds are:

    - min. = deep - 1

        When all ancestors are right children of their parents, such that their left
        cousins do not need to be marked.

    - max. = deep * 2 - 1

        When all ancestors are left children, and their right cousins are marked.

    When the tree is extremely skewed and all ancestors are left children, there will
    be n - 2 segments, because target's parent always has 3 children and they are the
    same segment.

    Therefore, filling index n_segs to mark the end of the segment array is safe.

    ***

    An example of the scheme:

    description : root anc3 anc2 anc1 anc0 target rcuz1 rcuz3     n
          depth :    0    1    2    3    4      5     4     2
        segment :    0    5   12   19   31     42    65    73   100
          level :    4    3    2    1    0     -1     1     3
       ancestor :    4    3    2    1    0

    """
    cdef Py_ssize_t a
    cdef Py_ssize_t tag = order[itag]
    cdef Py_ssize_t lnk = n
    cdef Py_ssize_t kay = n + 1
    cdef Py_ssize_t par = tree[tag, 2]
    cdef Py_ssize_t sib = tree[tag, 3]
    cdef Py_ssize_t cur
    cdef Py_ssize_t anc
    cdef Py_ssize_t cuz
    cdef Py_ssize_t lft

    cdef Py_ssize_t i
    cdef Py_ssize_t icur, ianc, icuz
    cdef Py_ssize_t lvl
    cdef Py_ssize_t size = sizes[tag]
    cdef Py_ssize_t s_cuz
    cdef Py_ssize_t deep = deeps[tag]
    cdef Py_ssize_t pair = pairs[tag]

    cdef floating cell, diff
    cdef floating half = 0.5

    cdef floating* adkl = &adk[0, 0]
    cdef floating* adku = &adk[1, 0]
    cdef floating* adm_0 = &adm[0]

    cdef Py_ssize_t n2 = 2 * order.shape[0] - 3
    cdef Py_ssize_t off_t, off_r, off_a, idx_ta

    # Accumulative number of horizontal operations to be assigned to each node in the
    # spine. This number += (cousin size + 1) * (level - 1) at each node.
    cdef Py_ssize_t achori

    # Accumulative number of vertical operations to be subtracted from each node in the
    # spine. This number += (size - 1) at each node.
    cdef Py_ssize_t acvert

    # Left and right indices in the segment array. Ancestors are appended to the left
    # side of the array. Right cousins are appended to the right side.
    cdef Py_ssize_t li, ri

    sizes[kay] = 1
    pairs[kay] = 0

    ###### Special case: insert into the root branch. ######

    if itag == 0:
        sizes[0] = n + 2
        sizes[lnk] = n
        deeps[lnk] = deeps[kay] = 1

        # update pairs
        pairs[lnk] = pair
        pairs[0] += size + 1

        # There is only one segment, which is the entire tree.
        segs[0] = 0
        segs[1] = n
        lvls[0] = 0

        # workload of entire tree (see below).
        oops[0] = pair - size + 1

        adm_0[kay - 1] = adku[0]
        adm_0[_adm_off(lnk, n2) + kay] = adkl[0]
        adm_0[lnk - 1] = half * (adm_0[tree[0, 0] - 1] + adm_0[tree[0, 1] - 1])

        # Unlike the serial version, order is not important here.
        if flat:
            for i in range(1, n):
                a = order[i]
                off_a = _adm_off(a, n2)
                diff, cell = adkl[a], adm_0[a - 1]
                adm_0[off_a + kay] = diff
                adm_0[off_a + lnk] = half * (diff + cell)
                diffs[i] = diff - cell
                deeps[a] += 1
                # this +1 here is important; it cannot be postponed to `_insert_taxon`
                # TODO: double-check the maths

        return

    ###### Regular case: insert into any other branch. ######

    sizes[lnk] = size + 2
    deeps[lnk] = deep
    deeps[kay] = deeps[tag] = deep + 1
    off_t = _adm_off(tag, n2)

    # Pairs of link = pairs of target clade + size of clade (vs. each node) + 1 (k)
    pairs[lnk] = pair + size + 1

    # Initiate accumulative horizontal and vertical operations.
    achori = 0
    acvert = size - 1

    # Depth equals to the number of ancestors of target. Therefore, target is placed at
    # index = deep in the list of segment.
    segs[deep] = itag
    lvls[deep] = 0
    li = deep - 1
    ri = deep + 1

    # Target clade workload = number of pairs - (number of nodes - 1). This is because
    # target node itself is not involved in calculation.
    oops[deep] = pair - acvert

    ### Step 1: Distances around the insertion point. ###

    adm_0[_adm_off(lnk, n2) + kay] = adku[tag]
    cell = _get_adm(adm_0, n2, tag, sib)
    adm_0[off_t + lnk] = half * (cell + _get_adm(adm_0, n2, par, tag))
    adm_0[off_t + kay] = adkl[tag]

    ### Step 2: Distances within the clade below target. ###

    if flat:
        for i in range(itag + 1, itag + size):
            a = order[i]
            off_a = _adm_off(a, n2)
            idx_ta = off_t + a if tag < a else off_a + tag
            diff, cell = adkl[a], adm_0[idx_ta]
            adm_0[off_a + kay] = diff
            adm_0[off_a + lnk] = cell
            adm_0[idx_ta] = half * (diff + cell)
            diffs[i] = diff - cell
            deeps[a] += 1

    ### Step 3: Distances among nodes outside the clade. ###

    lvl = 0
    icur = itag
    while icur:
        cur = order[icur]
        ancs[lvl] = anc = tree[cur, 2]
        ancx[lvl] = off_r = _adm_off(anc, n2)

        # Current is left, cousin is right.
        if (lft := tree[anc, 0]) == cur:
            ianc = icur - 1
            icuz = icur + sizes[cur]
            cuz = order[icuz]
            s_cuz = sizes[cuz]

            # Add right cousin to segments, on the right side of target.
            segs[ri] = icuz
            lvls[ri] = lvl
            oops[ri] = s_cuz * lvl + pairs[cuz]
            ri += 1

        # Cousin is left, current is right.
        else:
            icuz = icur - sizes[lft]
            ianc = icuz - 1
            cuz = order[icuz]
            s_cuz = sizes[cuz]

        if flat:
            for i in range(icuz, icuz + s_cuz):
                a = order[i]
                off_a = _adm_off(a, n2)
                diff = adkl[a]
                cell = adm_0[off_t + a if tag < a else off_a + tag]
                adm_0[off_a + kay] = diff
                adm_0[off_a + lnk] = half * (diff + cell)
                diffs[i] = diff - cell

            # Update ancestor node in the end (because we need `anc_i`).
            diff = adku[anc]
            cell = adm_0[off_r + tag if anc < tag else off_t + anc]
            adm_0[off_r + kay] = diff
            adm_0[off_r + lnk] = half * (diff + cell)
            diffs[ianc] = diff - cell

        # Transfer upper distance to lower distance, which will be utilized later.
        else:
            adkl[anc] = adku[anc]

        # Update accumulative size and pair.
        # +1 because the ancestor itself is added to the clade.
        achori += (s_cuz + 1) * lvl

        # -1 because only descendants but not the clade root are counted.
        acvert += sizes[anc] - 1

        # Add ancestor to segments, on the left side of target.
        segs[li] = ianc
        lvls[li] = lvl
        oops[li] = achori + pairs[anc] - acvert
        li -= 1

        icur = ianc
        lvl += 1

    # Seal the segment array.
    # NOTE: Otherwise, since `segs` is reused across iterations, a later iteration may
    # have fewer segments than a previous one, and the remnant indices in the previous
    # `segs` could confuse. `n` is a value that indices will never reach, thus safe.
    segs[ri] = n


def _bal_avgdist_chunk(
    Py_ssize_t n,
    Py_ssize_t itag,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] sizes,
    Py_ssize_t[::1] pairs,
    Py_ssize_t[::1] segs,
    Py_ssize_t[::1] lvls,
    Py_ssize_t[::1] oops,
    Py_ssize_t enc,
    Py_ssize_t[::1] chunks,
    Py_ssize_t[::1] chusegs,
):
    """Partition tree into chunks of nodes with roughly even workloads.

    This function traverses the tree in preorder and iteratively puts single nodes or
    the entire clade under each node into chunks with a fixed upper limit of workload
    (number of operations). Specifically, it puts a clade into a chunk when there is
    sufficient space left to hold it. Otherwise, it decomposes the clade into smaller
    clades or nodes and tries to put them in subsequent iterations.

    There are two types of workloads:

    1. "Vertical": Ancestor (upper) - descendant (lower) pairs. Applies to all nodes
       except for target and it ancestors.

       For each node, the workload is the number of nodes descending from it, i.e.,
       n - 1.

       For each clade, the workload is the total number of ancestor-descendant pairs,
       which is equal to the sum of depths of all nodes. This number varies between
       O(nlogn) (balanced tree) and O(n^2) (skewed tree). An incrementally updated
       array, `pairs`, stores these numbers.

    2. "Horizontal": direct relative (lower) - cousin (lower) pairs. Applies to all
       nodes outside the clade descending from target's parent.

       For each node, the workload is the number of more recent ancestors descending
       from the ancestor shared with target. This value is stored in `lvls`.

       For each clade, the workload is the number of nodes times `gen`.

    Workloads of segment clades are special and cannot be calculated using the above
    rules. The array `oops` stores the correct values.

    ***

    Because the workload of a clade can be calculated without traversing it, the code
    can "leap" to the next clade when it determines that the current clade can fit into
    a chunk without further decomposing it. Therefore, this function is between O(1)
    (entire tree is a chunk) and O(n) (each node is a chunk).

    ***

    Although each chunk has a fixed capacity. The actual workload per chunk can vary
    below or above this capacity. Specifically:

    1. When the current chunk still has room but the current node cannot fit into it,
       the chunk will be closed and the remaining room won't be utilized. This is the
       most common scenario.

    2. When a single node has a large workload that exceeds the chunk capacity, it will
       be forced to occupy one chunk. This is because each node is the minimum unit of
       parallelization, and cannot further break down. This scenario is rare but could
       happen in theory.

    """
    cdef Py_ssize_t node
    cdef Py_ssize_t size  # number of nodes within each clade

    # workload (number of operations) per node and per clade (subtree)
    cdef Py_ssize_t node_ops, tree_ops

    if enc <= 0:
        raise ValueError("The number of chunks must be positive.")

    # Calculate chunk capacity. Total workload of the tree is `oops[0]`. A ceiling
    # division is performed to divide it into `enc` number of chunks.
    cdef Py_ssize_t total = oops[0]
    cdef Py_ssize_t capacity = 1 + (total - 1) // enc if total > 0 else 1

    ### Initialization: Create the first chunk, and put the first node (root) in it.
    # chunks[0] = 0                # current chunk index (done already)
    # chusegs[0] = 0               # segment index when current chunk starts (done)
    cdef Py_ssize_t i = 1          # current node index
    cdef Py_ssize_t nchu = 1       # current number of chunks
    cdef Py_ssize_t iseg = 1       # next segment index
    cdef Py_ssize_t seg = segs[1]  # next segment start (node)
    cdef Py_ssize_t lvl = lvls[0]  # current segment's level
    cdef Py_ssize_t space = capacity - lvl  # remaining space of current chunk

    while i < n:
        node = order[i]
        size = sizes[node]

        ### Calculate workload per node & clade. ###
        # entering a new segment
        if i == seg:
            lvl = lvls[iseg]

            # when segment start is target or an ancestor of it
            if i <= itag:
                node_ops = lvl
                tree_ops = oops[iseg]

            # when segment start is a right cousin
            else:
                node_ops = size + lvl - 1
                tree_ops = pairs[node] + size * lvl

        # regular scenario (same as right cousin)
        else:
            node_ops = size + lvl - 1
            tree_ops = pairs[node] + size * lvl

        ### Put workload into a chunk. ###
        # put whole clade (and leap to next clade)
        if tree_ops <= space:
            space -= tree_ops
            i += size

        # put node only, and decompose
        elif node_ops <= space:
            space -= node_ops
            i += 1

        # not enough space; has to create a new chunk
        else:
            chunks[nchu] = i
            chusegs[nchu] = iseg
            nchu += 1

            # put whole clade to next chunk
            if tree_ops <= capacity:
                space = capacity - tree_ops
                i += size

            # put node to next chunk and decompose
            else:
                space = capacity - node_ops
                i += 1

        ### Locate next segment start. ###
        # This loop is necessary only when: 1) current node is an ancestor of target,
        # otherwise the entire clade should not cross segments. 2) the whole clade was
        # leaped over, otherwise node index only +1, and one doesn't need a loop to
        # find the next segment. However, having another `if` switch here may not
        # increase performance.
        # This task can be more efficiently achieved with a binary tree search, through
        # the `bisect` module or code from scratch. However, it is anticipated that the
        # next segment is relatively close to the current node. So this optimization
        # may not be necessary.
        # TODO: Revisit later.
        while seg < i:
            iseg += 1
            seg = segs[iseg]
        lvl = lvls[iseg - 1]

    chunks[nchu] = n  # upper bound of last chunk
    return nchu


def _bal_update_spine(
    Py_ssize_t tag,
    Py_ssize_t deep,
    Py_ssize_t[::1] sizes,
    Py_ssize_t[::1] pairs,
    Py_ssize_t[::1] ancs,
):
    """Update size and pair of ancestors of target.

    Each ancestor's size +2 because link and kay are added. Its pair += size of target
    clade (link to target clade) + 1 (link to kay) + 2 * (level + 1) (this and each
    previous ancestor to link).

    This trivial function has to be executed after chunking and before filling.

    """
    cdef Py_ssize_t i, anc
    cdef Py_ssize_t size_3 = sizes[tag] + 3

    for i in range(deep):
        anc = ancs[i]
        sizes[anc] += 2
        pairs[anc] += size_3 + 2 * i


def _bal_avgdist_flat(
    Py_ssize_t n,
    Py_ssize_t itag,
    Py_ssize_t size,
    Py_ssize_t[::1] order,
    floating[::1] adm,
    floating[:, ::1] adk,
    floating[::1] diffs,
    Py_ssize_t[::1] deeps,
):
    r"""Update balanced average distances through a flat loop.

    This function traverses the tree once and updates the distances between each node
    and several special nodes (target, link, and new taxon). It also calculates an
    intermediate variable, which must be completed before entering the nested loop.

    This function is O(n), therefore less costly than `_bal_avgdist_nest`. It is only
    beneficial when the tree is sufficiently large (e.g., over 10k taxa).

    """
    cdef Py_ssize_t i, a, off_a, idx_ta

    cdef Py_ssize_t tag = order[itag]
    cdef Py_ssize_t lnk = n
    cdef Py_ssize_t kay = n + 1

    cdef Py_ssize_t iaft = itag + size
    cdef Py_ssize_t n2 = 2 * order.shape[0] - 3
    cdef Py_ssize_t off_t = _adm_off(tag, n2)

    cdef floating* adkl = &adk[0, 0]
    cdef floating* adm_0 = &adm[0]

    cdef floating diff, cell

    # special case
    if itag == 0:
        for i in prange(1, n, nogil=True):
            a = order[i]
            off_a = _adm_off(a, n2)
            diff = adkl[a]
            cell = adm_0[a - 1]
            adm_0[off_a + kay] = diff
            adm_0[off_a + lnk] = <floating>0.5 * (diff + cell)
            diffs[i] = diff - cell
            deeps[a] += 1

    # regular case
    else:
        for i in prange(n, nogil=True):
            if i == itag:
                continue
            a = order[i]
            off_a = _adm_off(a, n2)
            diff = adkl[a]
            idx_ta = off_t + a if tag < a else off_a + tag
            cell = adm_0[idx_ta]
            adm_0[off_a + kay] = diff

            # within target clade
            if i > itag and i < iaft:
                adm_0[off_a + lnk] = cell
                adm_0[idx_ta] = <floating>0.5 * (diff + cell)
                deeps[a] += 1

            # outside target clade (ancestors and left/right cousins)
            else:
                adm_0[off_a + lnk] = <floating>0.5 * (diff + cell)

            diffs[i] = diff - cell


def _bal_avgdist_nest(
    Py_ssize_t itag,
    Py_ssize_t deep,
    floating[::1] adm,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] sizes,
    Py_ssize_t[::1] deeps,
    floating[::1] diffs,
    floating[::1] npots,
    Py_ssize_t[::1] ancs,
    Py_ssize_t[::1] ancx,
    Py_ssize_t[::1] segs,
    Py_ssize_t[::1] lvls,
    Py_ssize_t nchu,
    Py_ssize_t[::1] chunks,
    Py_ssize_t[::1] chusegs,
):
    r"""Update balanced average distances through nested loops.

    This function is the dominant part of the entire BME algorithm, It is between
    O(nlogn) and O(n^2). Therefore parallelization is desired.

    """
    cdef Py_ssize_t a, anc  # nodes as in tree
    cdef Py_ssize_t i, j    # nodes as in order
    cdef Py_ssize_t size
    cdef Py_ssize_t n2 = 2 * order.shape[0] - 3
    cdef Py_ssize_t off_a
    cdef Py_ssize_t dep2 = deep - 2  # intermediate
    cdef Py_ssize_t ichu  # chunk index
    cdef Py_ssize_t iseg  # segment index
    cdef Py_ssize_t seg   # segment bound

    cdef floating npot, diff
    cdef floating* adm_0 = &adm[0]
    cdef floating* npots_2 = &npots[2]

    # number of branches from insertion point to shared ancestor
    cdef Py_ssize_t lvl

    # number of branches from insertion point to any node
    cdef Py_ssize_t deg

    for ichu in prange(nchu, nogil=True, schedule="dynamic"):
        iseg = chusegs[ichu]  # next segment index
        seg = segs[iseg]
        lvl = lvls[iseg - 1] if iseg else -1  # current segment's level
        deg = 2 * lvl - dep2

        for i in range(chunks[ichu], chunks[ichu + 1]):
            a = order[i]
            off_a = _adm_off(a, n2)
            diff = diffs[i]

            # At or before target, every segment start is target or an ancestor,
            # which is skipped during vertical filling.
            if i <= itag:
                if i == seg:
                    lvl = lvls[iseg]

                    # NOTE: This cannot be written as `iseg += 1`, otherwise Cython
                    # will complain: "Cannot read reduction variable in loop body."
                    iseg = iseg + 1
                    seg = segs[iseg]
                    deg = 2 * lvl - dep2

                # If not in spine, trigger vertical fill.
                elif (size := sizes[a]) > 1:
                    npot = npots[deeps[a] + deg]
                    for j in range(i + 1, i + size):
                        adm_0[_adm_idx(a, off_a, order[j], n2)] += npot * diffs[j]

            # After target, segment starts are right cousins and are vertically filled.
            else:
                if i == seg:
                    lvl = lvls[iseg]
                    iseg = iseg + 1
                    seg = segs[iseg]
                    deg = 2 * lvl - dep2

                if (size := sizes[a]) > 1:
                    npot = npots[deeps[a] + deg]
                    for j in range(i + 1, i + size):
                        adm_0[_adm_idx(a, off_a, order[j], n2)] += npot * diffs[j]

            # horizontal fill (identical for left and right in node-ID `adm`)
            for j in range(lvl):
                anc = ancs[j]
                adm_0[off_a + anc if a < anc else ancx[j] + a] += npots_2[j] * diff


def _insert_taxon(
    Py_ssize_t taxon,
    Py_ssize_t itag,
    Py_ssize_t size,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] preodr,
):
    r"""Insert a taxon between a target node and its parent.

    For example, with the following local structure of the original tree:

          A
         / \
        B   C

    With target=B, this function inserts a taxon into the branch A-B. The structure
    becomes:

            A
           / \
        link  C
         / \
        B  taxon

    The link and taxon will be appended to the end of the tree array, but the pre- and
    postorders need to be muted such that new nodes can be inserted. Specifically:

        Preorder:  A - B - C => A - link - B - taxon - C
        Postorder: B - C - A => B - taxon - link - C - A

    A special case is that the taxon is inserted into the root branch (node=0). The
    tree becomes:

            A
           / \
        link taxon
         / \
        B   C

    The inserted taxon always becomes the right child.

    ***

    This function only maintains preorder in addition to tree topology, as this is
    sufficient for algorithms in this module. Comments are included on maintaining
    preorder index, postorder, and postorder index.

    """
    cdef Py_ssize_t lft, rgt, par, sib
    cdef Py_ssize_t side

    # determine tree dimensions
    cdef Py_ssize_t m = taxon - 1
    cdef Py_ssize_t n = m * 2 - 1
    cdef Py_ssize_t lnk = n
    cdef Py_ssize_t kay = n + 1

    # target node as in tree
    cdef Py_ssize_t tag = preodr[itag]

    # preorder index immediately after target clade
    cdef Py_ssize_t iaft = itag + size

    cdef Py_ssize_t* node

    cdef size_t intsize = sizeof(Py_ssize_t)

    # Special case (root branch): taxon k becomes the sibling of all existing taxa
    # except for the root (taxon 0).
    if tag == 0:
        node = &tree[0, 0]

        # children
        lft, rgt = node[0], node[1]
        tree[lft, 2] = tree[rgt, 2] = lnk

        # root
        node[0] = lnk
        node[1] = kay

        # link
        node = &tree[lnk, 0]
        node[0] = lft
        node[1] = rgt
        node[2] = 0
        node[3] = kay

        # taxon
        node = &tree[kay, 0]
        node[0] = 0
        node[1] = taxon
        node[2] = 0
        node[3] = lnk

        # preorder
        memmove(&preodr[2], &preodr[1], <size_t>((n - 1) * intsize))
        preodr[1] = lnk
        preodr[n + 1] = kay

    # Regular case (any other branch): The link becomes the parent of the target node,
    # and child of its original parent. Taxon k becomes the sibling
    else:
        node = &tree[tag, 0]
        lft = node[0]
        rgt = node[1]
        par = node[2]
        sib = node[3]

        side = int(tree[par, 0] != tag)
        tree[par, side] = lnk
        tree[sib, 3] = lnk
        node[2] = lnk
        node[3] = kay

        # link
        node = &tree[lnk, 0]
        node[0] = tag
        node[1] = kay
        node[2] = par
        node[3] = sib

        # taxon
        node = &tree[kay, 0]
        node[0] = 0
        node[1] = taxon
        node[2] = lnk
        node[3] = tag

        # preorder shift: nodes after clade +2, tip inserted after clade, nodes within
        # clade +1, link inserted before clade
        memmove(&preodr[iaft + 2], &preodr[iaft], <size_t>(
            (n - iaft) * intsize
        ))
        preodr[iaft + 1] = kay
        memmove(&preodr[itag + 1], &preodr[itag], <size_t>(
            (iaft - itag) * intsize
        ))
        preodr[itag] = lnk


def _swap_branches(
    Py_ssize_t target,
    Py_ssize_t side,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] index,
    Py_ssize_t[::1] stack,
    Py_ssize_t[::1] tacts=None,
    Py_ssize_t[::1] sizes=None,
    Py_ssize_t[::1] deeps=None,
):
    r"""Swap one child of the target node with its sibling.

                 |                         |
               parent                    parent
               /   \                     /   \
           target  sibling    =>     target  child
            /  \                      /  \
        other  child              other  sibling

    Target must be an internal node with a parent. The root and tips are not
    allowed.

    This function is specifically designed for nearest neighbor interchange (NNI). It
    may be generalized to swapping non-neighbor branches, but that is not currently
    implemented.

    For FastNNI (OLS framework), provide `tacts`. For BNNI (balanced framework),
    provide `sizes` and `deeps`. Exactly one of `tacts` or `sizes` must be provided.

    """
    if (tacts is None) == (sizes is None):
        raise ValueError("Must specify either `tacts` or `sizes`, not both or neither.")

    cdef Py_ssize_t* t_row = &tree[target, 0]
    cdef Py_ssize_t child = t_row[side]
    cdef Py_ssize_t other = t_row[1 - side]
    cdef Py_ssize_t parent = t_row[2]
    cdef Py_ssize_t sibling = t_row[3]

    cdef Py_ssize_t c_size, o_size, s_size, p_side
    cdef Py_ssize_t c_start, s_start, o_start
    cdef Py_ssize_t c_shift, s_shift, o_shift
    cdef Py_ssize_t start, a, m, b, i, node

    # update connections
    t_row[side] = sibling
    t_row[3] = child

    # update taxon count or node count
    if tacts is not None:
        c_size = tacts[child]
        o_size = tacts[other]
        s_size = tacts[sibling]
        tacts[target] += s_size - c_size
        c_size = c_size * 2 - 1
        o_size = o_size * 2 - 1
        s_size = s_size * 2 - 1
    else:
        c_size = sizes[child]
        o_size = sizes[other]
        s_size = sizes[sibling]
        sizes[target] += s_size - c_size

    p_side = tree[parent, 0] == target  # sibling side of parent
    tree[parent, p_side] = child
    tree[sibling, 2] = target
    tree[sibling, 3] = other
    tree[child, 2] = parent
    tree[child, 3] = target
    tree[other, 3] = sibling

    # locate clades and compute preorder shifts for [A | M | B] -> [B | M | A]
    c_start = index[child]
    s_start = index[sibling]
    o_start = index[other]

    if p_side == 0:
        # sibling is the left child of parent
        start = s_start
        a = s_size
        b = c_size
        index[target] += c_size - s_size
        m = 1 + o_size if side else 1
        s_shift = c_size + m
        c_shift = -(s_size + m)
        o_shift = c_size - s_size if side else 0
    else:
        # sibling is the right child of parent
        start = c_start
        a = c_size
        b = s_size
        m = 0 if side else o_size
        c_shift = s_size + m
        s_shift = -(c_size + m)
        o_shift = 0 if side else s_size - c_size

    # update depths and preorder indices before reordering `order`
    if deeps is not None:
        for i in range(c_start, c_start + c_size):
            node = order[i]
            deeps[node] -= 1
            index[node] += c_shift
        for i in range(s_start, s_start + s_size):
            node = order[i]
            deeps[node] += 1
            index[node] += s_shift
    else:
        for i in range(c_start, c_start + c_size):
            index[order[i]] += c_shift
        for i in range(s_start, s_start + s_size):
            index[order[i]] += s_shift

    if o_shift:
        for i in range(o_start, o_start + o_size):
            index[order[i]] += o_shift

    # reorder `order`: [A (len a) | M (len m) | B (len b)] -> [B | M | A]
    cdef Py_ssize_t* p = &order[start]
    cdef Py_ssize_t* stk = &stack[0]
    cdef size_t intsize = sizeof(Py_ssize_t)

    if a == b:
        if a == 1:
            node = p[0]
            p[0] = p[1 + m]
            p[1 + m] = node
        else:
            memcpy(stk, p, <size_t>(a * intsize))
            memcpy(p, p + a + m, <size_t>(a * intsize))
            memcpy(p + a + m, stk, <size_t>(a * intsize))
    elif a < b:
        memcpy(stk, p + a + m, <size_t>(b * intsize))
        memcpy(p + b + m, p, <size_t>(a * intsize))
        if m:
            memmove(p + b, p + a, <size_t>(m * intsize))
        memcpy(p, stk, <size_t>(b * intsize))
    else:
        memcpy(stk, p, <size_t>(a * intsize))
        memcpy(p, p + a + m, <size_t>(b * intsize))
        if m:
            memmove(p + b, p + a, <size_t>(m * intsize))
        memcpy(p + b + m, stk, <size_t>(a * intsize))


def _avgdist_swap(
    Py_ssize_t itag,
    Py_ssize_t side,
    floating[::1] adm,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] tacts,
    bint parallel=False,
):
    r"""Update average distance matrix after branch swapping.

    Updates `adm` in place after swapping a child of `target` on `side` (0: left,
    1: right) with the sibling of `target`:

                 |                         |
               parent                    parent
               /   \                     /   \
           target  sibling    =>     target  child
            /  \                      /  \
        other  child              other  sibling

    Two categories of average distances will be updated:

        1. From target (upper) to any node within other and sibling.
        2. From target (lower) to any node within parent and child.

    Only target to itself doesn't need to be updated. All other nodes in the tree do.

    This function should be executed *after* calling :func:`_swap_branches`.

    Implemented according to A4.3(b) of Desper and Gascuel (2002).

    """
    cdef Py_ssize_t i, node

    # total numbers of taxa and nodes in the tree
    cdef Py_ssize_t m = tacts[0] + 1
    cdef Py_ssize_t n = 2 * m - 3
    cdef Py_ssize_t n2 = 2 * n - 3

    # target node
    cdef Py_ssize_t target = order[itag]

    # the two branches that were swapped
    cdef Py_ssize_t child = tree[target, 3]  # former child, now sibling
    cdef Py_ssize_t sibling = tree[target, side]  # former sibling, now child

    # the two branches that stay still
    cdef Py_ssize_t other = tree[target, 1 - side]  # the other child
    cdef Py_ssize_t parent = tree[target, 2]  # the parent

    cdef Py_ssize_t c_size = tacts[child]
    cdef Py_ssize_t o_size = tacts[other]
    cdef Py_ssize_t s_size = tacts[sibling]
    cdef Py_ssize_t p_size = m - tacts[parent]

    cdef Py_ssize_t so_size = s_size + o_size
    cdef Py_ssize_t cp_size = c_size + p_size

    cdef floating* adm_0 = &adm[0]
    cdef Py_ssize_t off_t = _adm_off(target, n2)
    cdef Py_ssize_t off_s = _adm_off(sibling, n2)
    cdef Py_ssize_t off_o = _adm_off(other, n2)
    cdef Py_ssize_t off_p = _adm_off(parent, n2)
    cdef Py_ssize_t off_c = _adm_off(child, n2)
    cdef Py_ssize_t off_n

    # Loop over all nodes except for target in one unified pass. Nodes inside target's
    # clade `(itag, iaft)` update against `(parent, child)`; all other nodes update
    # against `(sibling, other)`. Every write hits `{target, node}` and no read touches
    # `target`, so all iterations are independent.
    cdef Py_ssize_t iaft = itag + tacts[target] * 2 - 1

    for i in prange(n, nogil=True, use_threads_if=parallel):
        if i == itag:
            continue
        node = order[i]
        off_n = _adm_off(node, n2)
        if itag < i < iaft:
            adm_0[off_t + node if target < node else off_n + target] = (
                p_size * adm_0[off_p + node if parent < node else off_n + parent]
                + c_size * adm_0[off_c + node if child < node else off_n + child]
            ) / cp_size
        else:
            adm_0[off_t + node if target < node else off_n + target] = (
                s_size * adm_0[off_s + node if sibling < node else off_n + sibling]
                + o_size * adm_0[off_o + node if other < node else off_n + other]
            ) / so_size


def _bal_avgdist_swap(
    floating[::1] adm,
    Py_ssize_t target,
    Py_ssize_t side,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] index,
    Py_ssize_t[::1] sizes,
    Py_ssize_t[::1] deeps,
    floating[::1] diffs,
    floating[::1] npots,
    Py_ssize_t[::1] stack,
    Py_ssize_t[::1] ancx,
    Py_ssize_t[::1] lvls,
    bint parallel=False,
):
    r"""Update balanced average distance matrix after branch swapping.

    This function resembles :func:`_avgdist_swap`, but it uses a balanced framework.
    Specifically, it follows Eq. 18 and Appendix 5.3 of Desper and Gascuel (2002).
    Pre-allocated scratch buffers `stack`, `ancx`, and `lvls` hold spine ancestors,
    their row offsets in `adm`, and per-node clade tags, respectively. When
    ``parallel=True``, all four update passes run in parallel via OpenMP with
    bit-for-bit identical output.

    This function is the dominant term of the entire BNNI algorithm.

    """
    cdef Py_ssize_t node, curr, anc, cousin, a, size, lvl
    cdef Py_ssize_t i, j, ii, anc_i
    cdef floating npot, diff

    cdef Py_ssize_t n = sizes[0]
    cdef Py_ssize_t n2 = 2 * n - 3
    cdef Py_ssize_t child = tree[target, 3]
    cdef Py_ssize_t sibling = tree[target, side]
    cdef Py_ssize_t other = tree[target, 1 - side]
    cdef Py_ssize_t parent = tree[target, 2]

    cdef Py_ssize_t itag = index[target]
    cdef Py_ssize_t etag = itag + sizes[target]
    cdef Py_ssize_t ipar = index[parent]
    cdef Py_ssize_t isib = index[sibling]
    cdef Py_ssize_t esib = isib + sizes[sibling]
    cdef Py_ssize_t ich = index[child]
    cdef Py_ssize_t ech = ich + sizes[child]
    cdef Py_ssize_t ioth = index[other]
    cdef Py_ssize_t eoth = ioth + sizes[other]
    cdef Py_ssize_t dep_p = deeps[parent]

    cdef floating* adm_0 = &adm[0]
    cdef Py_ssize_t off_a, off_c, off_n
    cdef Py_ssize_t off_t = _adm_off(target, n2)
    cdef Py_ssize_t off_s = _adm_off(sibling, n2)
    cdef Py_ssize_t off_o = _adm_off(other, n2)
    cdef Py_ssize_t off_p = _adm_off(parent, n2)
    cdef Py_ssize_t off_ch = _adm_off(child, n2)

    # Step 1: Update distances between subtrees within each of the four clades (Eq. 18
    # and A5.3(a)).

    # 1a: Precompute `diffs[i]` for all nodes in one flat pass. Every read is an
    # inter-clade pair, strictly disjoint from all intra-clade writes in 1b/1c.
    for i in prange(n, nogil=True, use_threads_if=parallel):
        if i == itag or i == ipar:
            continue
        a = order[i]
        off_a = _adm_off(a, n2)
        if isib <= i < esib:
            diffs[i] = (
                adm_0[off_p + a if parent < a else off_a + parent]
                - adm_0[off_o + a if other < a else off_a + other]
            )
        elif ich <= i < ech:
            diffs[i] = (
                adm_0[off_o + a if other < a else off_a + other]
                - adm_0[off_p + a if parent < a else off_a + parent]
            )
        elif ioth <= i < eoth:
            diffs[i] = (
                adm_0[off_ch + a if child < a else off_a + child]
                - adm_0[off_s + a if sibling < a else off_a + sibling]
            )
        else:
            diffs[i] = (
                adm_0[off_s + a if sibling < a else off_a + sibling]
                - adm_0[off_ch + a if child < a else off_a + child]
            )

    # 1b: Walk the spine from `parent` to root, updating ancestor-to-ancestor pairs and
    # tagging every preorder position in `lvls`:
    #   > 0 : upward cousin clade (number of spine ancestors to update)
    #     0 : downward clade below target (`sibling`, `other`)
    #    -1 : downward clade beside target (`child`)
    #    -2 : skipped in 1c (`target` and spine ancestors)
    lvls[itag] = -2
    for i in range(isib, esib):
        lvls[i] = 0
    for i in range(ioth, eoth):
        lvls[i] = 0
    for i in range(ich, ech):
        lvls[i] = -1

    anc_i = 0
    curr = parent
    while True:
        stack[anc_i] = curr
        off_c = _adm_off(curr, n2)
        ancx[anc_i] = off_c
        ii = index[curr]
        lvls[ii] = -2

        # each previous ancestor vs. current ancestor
        if anc_i:
            diff = diffs[ii]
            for i in prange(
                anc_i,
                nogil=True,
                use_threads_if=parallel and anc_i >= _PAR_MIN_SPAN,
            ):
                anc = stack[i]
                adm_0[ancx[i] + curr if anc < curr else off_c + anc] -= (
                    npots[i + 2] * diff
                )

        if not curr:
            break
        anc_i += 1

        cousin = tree[curr, 3]
        ii = index[cousin]
        for i in range(ii, ii + sizes[cousin]):
            lvls[i] = anc_i

        curr = tree[curr, 2]

    # 1c: Update all ancestor-cousin and ancestor-descendant pairs across all four
    # clades in one parallel pass. Every `(a, b)` pair written is unique across `i`.
    for i in prange(
        n,
        nogil=True,
        schedule="dynamic",
        chunksize=_PAR_CHUNK,
        use_threads_if=parallel,
    ):
        lvl = lvls[i]
        if lvl == -2:
            continue
        a = order[i]
        off_a = _adm_off(a, n2)

        # each previous & current ancestor vs. current cousin node
        if lvl > 0:
            diff = diffs[i]
            for j in range(lvl):
                anc = stack[j]
                adm_0[ancx[j] + a if anc < a else off_a + anc] -= (
                    npots[j + 2] * diff
                )

        # current node vs. each strict descendant
        if (size := sizes[a]) > 1:
            if lvl > 0:
                npot = npots[deeps[a] - dep_p + 2 * lvl + 1]
            elif lvl == 0:
                npot = npots[deeps[a] - dep_p]
            else:
                npot = npots[deeps[a] - dep_p + 1]
            for j in range(i + 1, i + size):
                adm_0[_adm_idx(a, off_a, order[j], n2)] -= npot * diffs[j]

    # Step 2: Update distances between subtrees within each side of the target branch
    # and the other end of the branch (A5.3(b)).
    for i in prange(n, nogil=True, use_threads_if=parallel):
        if i == itag:
            continue
        node = order[i]
        off_n = _adm_off(node, n2)
        if itag < i < etag:
            adm_0[off_t + node if target < node else off_n + target] = <floating>0.5 * (
                adm_0[off_p + node if parent < node else off_n + parent]
                + adm_0[off_ch + node if child < node else off_n + child]
            )
        else:
            adm_0[off_t + node if target < node else off_n + target] = <floating>0.5 * (
                adm_0[off_s + node if sibling < node else off_n + sibling]
                + adm_0[off_o + node if other < node else off_n + other]
            )

    # Step 3: Update the distance between the lower and upper subtrees of the target
    # node itself (A5.3(c)).

    # This step is omitted as we will not fill the diagonal of the matrix (i.e., the
    # distance between the lower and upper subtree of the same node). See `_avgdist_
    # matrix`.

    # adm[target, target] = 0.25 * (
    #     adm[parent, sibling]
    #     + adm[parent, other]
    #     + adm[child, sibling]
    #     + adm[child, other]
    # )


cdef void _ols_swap(
    floating* L,
    Py_ssize_t* side,
    Py_ssize_t p_size,
    Py_ssize_t s_size,
    Py_ssize_t l_size,
    Py_ssize_t r_size,
    floating ad_before,
    floating ad_left,
    floating ad_right,
) noexcept nogil:
    r"""Calculate the change in overall tree length after a given swap.

    In a given quartet AB|CD, the swap takes place between subtrees B and C. The
    decrease of overall branch length, delta L (larger is better), can be calculated
    according to Eq. 9 of Desper and Gascuel (2002):

        delta L = ((lambda - 1)(d(A, C) + d(B, D)) - (lambda' - 1)(d(A, B) + d(C, D))
            - (lambda - lambda')(d(A, D) + d(B, C))) / 2

    Where:

        lambda  = (|A||D| + |B||C|) / ((|A| + |B|)(|C| + |D|))
        lambda' = (|A||D| + |B||C|) / ((|A| + |C|)(|B| + |D|))

    This function calculates delta L for two scenarios: 1) swap between left child and
    sibling, and 2) swap between right child and sibling.

    These two calculations share some steps, which are exploited by the following code.

    Factor 0.5 (/2) is omitted. The output value is negated, in order to match Python's
    minheap data structure (smallest popped first).

    Then the smaller change if negative is retained, according to A4.2.

    """
    cdef Py_ssize_t size_0 = p_size * s_size + l_size * r_size
    cdef Py_ssize_t size_1 = p_size * r_size + s_size * l_size
    cdef Py_ssize_t size_2 = p_size * l_size + s_size * r_size

    cdef floating ad_bl = ad_before - ad_left
    cdef floating ad_br = ad_before - ad_right

    cdef floating ad_lr_size = (ad_left - ad_right) / (size_1 + size_2)

    cdef floating L1 = size_1 * (ad_br / (size_0 + size_1) - ad_lr_size) - ad_bl
    cdef floating L2 = size_2 * (ad_bl / (size_0 + size_2) + ad_lr_size) - ad_br

    if L1 >= 0 and L2 >= 0:
        L[0] = 0
    elif L1 <= L2:
        L[0] = L1
        side[0] = 0
    else:
        L[0] = L2
        side[0] = 1


def _ols_all_swaps(
    floating[::1] lens,
    floating[::1] adm,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] tacts,
    Py_ssize_t[::1] sides,
):
    r"""Evaluate all possible swaps at all internal branches of a tree.

    Using an OLS framework.

    The results (length change, smaller is better) are saved to `lens`. The child side
    of each node that achieves this length change is saved to `sides`.

    Implemented according to A4.2(a) of Desper and Gascuel (2002).

    """
    cdef Py_ssize_t m = tacts[0] + 1
    cdef Py_ssize_t n = tree.shape[0]
    cdef Py_ssize_t n2 = 2 * n - 3
    cdef Py_ssize_t node, left, right, parent, sibling
    cdef floating* adm_0 = &adm[0]

    # root is zero
    lens[0] = 0

    # calculate on internal branches (nodes with children)
    for node in range(1, n):
        if tree[node, 0]:
            left = tree[node, 0]
            right = tree[node, 1]
            parent = tree[node, 2]
            sibling = tree[node, 3]

            # calculate length change
            _ols_swap(
                &lens[node],
                &sides[node],
                m - tacts[parent],
                tacts[sibling],
                tacts[left],
                tacts[right],
                _get_adm(adm_0, n2, parent, sibling) + _get_adm(adm_0, n2, left, right),
                _get_adm(adm_0, n2, parent, left) + _get_adm(adm_0, n2, sibling, right),
                _get_adm(adm_0, n2, parent, right) + _get_adm(adm_0, n2, sibling, left),
            )

        # tips are zero
        else:
            lens[node] = 0


def _ols_corner_swaps(
    Py_ssize_t target,
    list heap,
    floating[::1] lens,
    floating[::1] adm,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] tacts,
    Py_ssize_t[::1] sides,
):
    r"""Update swaps of the four corner branches of a swapped branch.

    Using an OLS framework.

    Specifically, the four corner branches concern all nodes illustrated below.

                   |
                   x
                  / \
             parent  x
               /   \
           target  sibling
            /  \      / \
        left  right  x   x
         / \    / \
        x   x  x   x

    Implemented according to A4.2(c) of Desper and Gascuel (2002).

    """
    cdef Py_ssize_t m = tacts[0] + 1
    cdef Py_ssize_t n2 = 2 * tree.shape[0] - 3
    cdef Py_ssize_t node
    cdef Py_ssize_t i, left, right, parent, sibling
    cdef floating* adm_0 = &adm[0]

    # update four corner branches if they are internal
    # 0: left, 1: right, 2: parent, 3: sibling
    # for 0, 1, 3, check left child; for 2, check parent
    for i in range(4):
        node = tree[target, i]
        if (node if i == 2 else tree[node, 0]):
            left = tree[node, 0]
            right = tree[node, 1]
            parent = tree[node, 2]
            sibling = tree[node, 3]

            # calculate length change
            _ols_swap(
                &lens[node],
                &sides[node],
                m - tacts[parent],
                tacts[sibling],
                tacts[left],
                tacts[right],
                _get_adm(adm_0, n2, parent, sibling) + _get_adm(adm_0, n2, left, right),
                _get_adm(adm_0, n2, parent, left) + _get_adm(adm_0, n2, sibling, right),
                _get_adm(adm_0, n2, parent, right) + _get_adm(adm_0, n2, sibling, left),
            )

            # if length is reduced, push the swap into heap
            # TODO: arithmetic error can cause increase?
            if lens[node]:
                heappush(heap, (lens[node], node, sides[node]))


def _bal_all_swaps(
    floating[::1] gains,
    Py_ssize_t[::1] sides,
    Py_ssize_t[::1] nodes,
    floating[::1] adm,
    Py_ssize_t[:, ::1] tree,
    bint parallel=False,
):
    r"""Evaluate possible swaps at all internal branches of a tree.

    Using a balanced framework.

    Implemented according to Eq. 12 and A4.2(a) of Desper and Gascuel (2002).

        \delta L = ((d(A, B) + d(C, D)) - (d(A, C) + d(B, D))) / 4

    Larger and positive \delta L is favored.

    Factor 0.25 (/4) is omitted in the calculation.

    `nodes` contains the indices of internal nodes (excluding root and tips);
    corresponding gains and swap sides are written to `gains` and `sides`.

    """
    cdef Py_ssize_t branch, node, left, right, parent, sibling
    cdef Py_ssize_t n2 = 2 * tree.shape[0] - 3
    cdef floating L1, L2, Lcomm
    cdef floating* adm_0 = &adm[0]
    for branch in prange(nodes.shape[0], nogil=True, use_threads_if=parallel):
        node = nodes[branch]
        left = tree[node, 0]
        if not left:
            continue
        right, parent, sibling = tree[node, 1], tree[node, 2], tree[node, 3]
        Lcomm = _get_adm(adm_0, n2, parent, sibling) + _get_adm(adm_0, n2, left, right)
        L1 = _get_adm(adm_0, n2, parent, left) + _get_adm(adm_0, n2, sibling, right)
        L2 = _get_adm(adm_0, n2, parent, right) + _get_adm(adm_0, n2, sibling, left)
        if L1 >= Lcomm and L2 >= Lcomm:
            gains[branch] = 0
        elif L1 <= L2:
            gains[branch], sides[branch] = Lcomm - L1, 0
        else:
            gains[branch], sides[branch] = Lcomm - L2, 1


def _spr_apply(
    Py_ssize_t prune,
    Py_ssize_t prune_dir,
    Py_ssize_t regraft,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[::1] stack,
):
    r"""Apply a subtree pruning and regrafting (SPR) move in place.

    Supports both directed prune orientations on the rooted-at-taxon-0 flattened tree
    representation, preserving taxon 0 at row 0 without allocating or deleting nodes,
    then rebuilds ``order`` via preorder traversal.

    Parameters
    ----------
    prune : int
        Node index identifying the pruned branch.
    prune_dir : int
        Pruning orientation: ``0`` prunes the lower subtree descending from ``prune``
        (requires ``prune > 0``); ``1`` prunes the upper subtree above ``prune``
        (requires ``prune`` to be an internal node, including root ``0``).
    regraft : int
        Node index identifying the destination branch onto which the pruned subtree is
        regrafted.
    tree : (n, 4) memoryview of int
        Flattened tree topology array, modified in place.
    order : (n,) memoryview of int
        Preorder traversal array, rebuilt in place.
    stack : (n,) memoryview of int
        Pre-allocated scratch array used for path reversal and preorder rebuild.

    """
    cdef Py_ssize_t par, sib, gp, ps, sl, sr, link, ep, es, l0, r0
    cdef Py_ssize_t k, i, curr, u, v, s_curr, s_next, s_after

    if prune_dir == 0:
        # Down-prune: detach lower subtree of `prune` and regraft onto `regraft`.
        par = tree[prune, 2]
        sib = tree[prune, 3]

        if par != 0:
            # Splice `sib` into `par`'s slot under `gp`; reuse `par` as the link node.
            gp = tree[par, 2]
            ps = tree[par, 3]
            tree[sib, 2] = gp
            tree[sib, 3] = ps
            tree[ps, 3] = sib
            if tree[gp, 0] == par:
                tree[gp, 0] = sib
            else:
                tree[gp, 1] = sib
            link = par
        else:
            # `prune` is a child of root 0: promote `sib`'s children into row 0 so
            # taxon 0 stays at row 0, and reuse `sib` as the link node.
            sl = tree[sib, 0]
            sr = tree[sib, 1]
            tree[0, 0] = sl
            tree[0, 1] = sr
            tree[sl, 2] = 0
            tree[sr, 2] = 0
            link = sib

        if regraft != 0:
            # Insert `link` with children `(regraft, prune)` into branch `regraft`.
            ep = tree[regraft, 2]
            es = tree[regraft, 3]
            tree[link, 0] = regraft
            tree[link, 1] = prune
            tree[link, 2] = ep
            tree[link, 3] = es
            tree[es, 3] = link
            if tree[ep, 0] == regraft:
                tree[ep, 0] = link
            else:
                tree[ep, 1] = link
            tree[regraft, 2] = link
            tree[regraft, 3] = prune
            tree[prune, 2] = link
            tree[prune, 3] = regraft
        else:
            # Regraft onto branch 0 (between taxon 0 and root 0): move root 0's
            # existing children under `link` and attach `(link, prune)` to row 0.
            l0 = tree[0, 0]
            r0 = tree[0, 1]
            tree[link, 0] = l0
            tree[link, 1] = r0
            tree[link, 2] = 0
            tree[link, 3] = prune
            tree[l0, 2] = link
            tree[r0, 2] = link
            tree[0, 0] = link
            tree[0, 1] = prune
            tree[prune, 2] = 0
            tree[prune, 3] = link
    else:
        # Up-prune: detach upper subtree of `prune` (which contains taxon 0) and
        # regraft onto `regraft` strictly inside `prune`'s clade. Re-orient the path
        # `regraft -> ... -> prune` so `prune` remains the attachment of its upper
        # subtree and taxon 0 stays at row 0.
        k = 0
        curr = regraft
        while True:
            stack[k] = curr
            if curr == prune:
                break
            curr = tree[curr, 2]
            k += 1

        s_curr = tree[stack[0], 3]
        s_next = tree[stack[1], 3]

        # Attach `(regraft, stack[1])` directly beneath `prune`.
        u = stack[1]
        tree[prune, 0] = regraft
        tree[prune, 1] = u
        tree[regraft, 2] = prune
        tree[regraft, 3] = u
        tree[u, 2] = prune
        tree[u, 3] = regraft

        # Reverse intermediate nodes along the path.
        for i in range(1, k - 1):
            u = stack[i]
            v = stack[i + 1]
            s_after = tree[v, 3]
            tree[u, 0] = s_curr
            tree[u, 1] = v
            tree[s_curr, 2] = u
            tree[s_curr, 3] = v
            tree[v, 2] = u
            tree[v, 3] = s_curr
            s_curr = s_next
            s_next = s_after

        # Close the bottom of the reversed path with the last two side subtrees.
        u = stack[k - 1]
        tree[u, 0] = s_curr
        tree[u, 1] = s_next
        tree[s_curr, 2] = u
        tree[s_curr, 3] = s_next
        tree[s_next, 2] = u
        tree[s_next, 3] = s_curr

    _preorder(order, tree, stack)


def _reindex_preorder(
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] order,
    Py_ssize_t[:, ::1] tmp_tree,
    Py_ssize_t[::1] index,
):
    r"""Renumber node IDs of ``tree`` in place to match preorder traversal.

    After this O(n) pass, ``order[i] == i`` and ``index[i] == i`` for all ``i``,
    every clade spans a contiguous range of node IDs ``[u, u + size - 1]``, and
    every ancestor has a strictly smaller node ID than its descendants.

    """
    cdef Py_ssize_t n = tree.shape[0]
    cdef Py_ssize_t i, old, lft

    for i in range(n):
        index[order[i]] = i

    for i in range(n):
        old = order[i]
        lft = tree[old, 0]
        if lft:
            tmp_tree[i, 0] = index[lft]
            tmp_tree[i, 1] = index[tree[old, 1]]
        else:
            tmp_tree[i, 0] = 0
            tmp_tree[i, 1] = tree[old, 1]
        tmp_tree[i, 2] = index[tree[old, 2]]
        tmp_tree[i, 3] = index[tree[old, 3]]

    memcpy(&tree[0, 0], &tmp_tree[0, 0], n * 4 * sizeof(Py_ssize_t))
    for i in range(n):
        order[i] = i
        index[i] = i


cdef inline void _extract_one_row(
    Py_ssize_t u,
    Py_ssize_t n,
    floating* adm_0,
    floating* row_u,
) noexcept nogil:
    """Extract full row ``u`` of condensed ``adm`` into contiguous ``row_u``."""
    cdef Py_ssize_t c, off = -1, step = n - 2
    for c in range(u):
        row_u[c] = adm_0[off + u]
        off += step
        step -= 1
    if u + 1 < n:
        memcpy(&row_u[u + 1], &adm_0[off + u + 1], (n - u - 1) * sizeof(floating))


cdef inline void _extract_two_rows(
    Py_ssize_t lft,
    Py_ssize_t rgt,
    Py_ssize_t n,
    floating* adm_0,
    floating* row_l,
    floating* row_r,
) noexcept nogil:
    """Extract sibling rows ``lft`` and ``rgt`` (``0 < lft < rgt < n``) in one pass."""
    cdef Py_ssize_t c, off = -1, step = n - 2, off_l, off_r
    for c in range(lft):
        row_l[c] = adm_0[off + lft]
        row_r[c] = adm_0[off + rgt]
        off += step
        step -= 1
    off_l = off
    row_r[lft] = adm_0[off_l + rgt]
    off += step
    step -= 1
    for c in range(lft + 1, rgt):
        row_r[c] = adm_0[off + rgt]
        off += step
        step -= 1
    off_r = off
    memcpy(&row_l[lft + 1], &adm_0[off_l + lft + 1], (n - lft - 1) * sizeof(floating))
    if rgt + 1 < n:
        memcpy(
            &row_r[rgt + 1], &adm_0[off_r + rgt + 1], (n - rgt - 1) * sizeof(floating)
        )


cdef inline void _bal_spr_down_row(
    Py_ssize_t start,
    floating* row_p,
    floating* row_s0,
    double* dv1_sub,
    double* dv2_sub,
    double d_ap_init,
    double dl_init,
    double w_init,
    Py_ssize_t prune,
    Py_ssize_t prune_dir,
    Py_ssize_t* tree_0,
    Py_ssize_t* stk_node,
    double* stk_dap,
    double* stk_dl,
    double* stk_w,
    double* best_dl,
    Py_ssize_t* best_prune,
    Py_ssize_t* best_dir,
    Py_ssize_t* best_reg,
) noexcept nogil:
    """Evaluate balanced SPR regraft branches downward using L2-cached row buffers.

    Tracks ``4 * delta_L`` incrementally in double precision (omitting the constant
    0.25 factor until final selection) using precomputed ``dv1_sub``/``dv2_sub`` and
    contiguous row buffers, eliminating all condensed-matrix indexing inside the DFS
    loop while preventing float32 accumulation drift.

    """
    cdef Py_ssize_t sp = 1
    cdef Py_ssize_t v, c1, c2
    cdef double d_ap, dl, w, w_next, base
    cdef double d_p_c1, d_p_c2, dl1, dl2

    stk_node[0] = start
    stk_dap[0] = d_ap_init
    stk_dl[0] = dl_init
    stk_w[0] = w_init

    while sp:
        sp -= 1
        v = stk_node[sp]
        d_ap = stk_dap[sp]
        dl = stk_dl[sp]
        w = stk_w[sp]

        c1 = tree_0[v * 4]
        c2 = tree_0[v * 4 + 1]
        d_p_c1 = <double>row_p[c1]
        d_p_c2 = <double>row_p[c2]
        base = dl - d_ap

        # Step into left child c1 (side subtree c2).
        dl1 = base + dv2_sub[v] + d_p_c1 + w * (<double>row_s0[c2] - d_p_c2)
        if dl1 < best_dl[0]:
            best_dl[0] = dl1
            best_prune[0] = prune
            best_dir[0] = prune_dir
            best_reg[0] = c1

        # Step into right child c2 (side subtree c1).
        dl2 = base + dv1_sub[v] + d_p_c2 + w * (<double>row_s0[c1] - d_p_c1)
        if dl2 < best_dl[0]:
            best_dl[0] = dl2
            best_prune[0] = prune
            best_dir[0] = prune_dir
            best_reg[0] = c2

        # Push internal children (right first so left is visited first).
        w_next = 0.5 * w
        if tree_0[c2 * 4]:
            stk_node[sp] = c2
            stk_dap[sp] = 0.5 * (d_ap + d_p_c1)
            stk_dl[sp] = dl2
            stk_w[sp] = w_next
            sp += 1
        if tree_0[c1 * 4]:
            stk_node[sp] = c1
            stk_dap[sp] = 0.5 * (d_ap + d_p_c2)
            stk_dl[sp] = dl1
            stk_w[sp] = w_next
            sp += 1


cdef inline void _bal_spr_spine(
    Py_ssize_t prune,
    Py_ssize_t par,
    double d_ap_init,
    floating* row_p,
    floating* row_s0,
    double* dv1_sub,
    double* dv2_sub,
    Py_ssize_t n2,
    floating* adm_0,
    Py_ssize_t* tree_0,
    Py_ssize_t* stk_node,
    double* stk_dap,
    double* stk_dl,
    double* stk_w,
    double* best_dl,
    Py_ssize_t* best_prune,
    Py_ssize_t* best_dir,
    Py_ssize_t* best_reg,
) noexcept nogil:
    """Walk up the spine from ``par`` to root 0 for down-pruned subtree ``prune``."""
    cdef Py_ssize_t prev = par, v, cousin, off_v
    cdef double d_ap = d_ap_init, dl = 0.0, w = 0.5
    cdef double d_p_v, d_p_c, d_v_c, d_prev_v, d_prev_c, base, dl_c

    while True:
        v = tree_0[prev * 4 + 2]
        cousin = tree_0[prev * 4 + 3]
        off_v = _adm_off(v, n2)

        d_p_v = <double>row_p[v]
        d_p_c = <double>row_p[cousin]
        d_v_c = <double>adm_0[off_v + cousin]
        d_prev_v = <double>adm_0[off_v + prev]
        d_prev_c = <double>_get_adm(adm_0, n2, prev, cousin)
        base = dl - d_ap - d_v_c

        # Choice 1: turn into cousin branch (side subtree v^U).
        dl_c = base + d_prev_v + d_p_c + w * (<double>row_s0[v] - d_p_v)
        if dl_c < best_dl[0]:
            best_dl[0] = dl_c
            best_prune[0] = prune
            best_dir[0] = 0
            best_reg[0] = cousin
        if tree_0[cousin * 4]:
            _bal_spr_down_row(
                cousin, row_p, row_s0, dv1_sub, dv2_sub,
                0.5 * (d_ap + d_p_v), dl_c, 0.5 * w,
                prune, 0, tree_0, stk_node, stk_dap, stk_dl, stk_w,
                best_dl, best_prune, best_dir, best_reg,
            )

        # Choice 2: continue upward onto branch v (side subtree cousin^L).
        dl = base + d_prev_c + d_p_v + w * (<double>row_s0[cousin] - d_p_c)
        if dl < best_dl[0]:
            best_dl[0] = dl
            best_prune[0] = prune
            best_dir[0] = 0
            best_reg[0] = v

        if v == 0:
            break
        d_ap = 0.5 * (d_ap + d_p_c)
        w = 0.5 * w
        prev = v


def _bal_spr_search(
    floating[::1] adm,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] int_nodes,
    double[::1] dv1_sub,
    double[::1] dv2_sub,
    floating[::1] row_0,
    floating[:, ::1] rows_l,
    floating[:, ::1] rows_r,
    Py_ssize_t[:, ::1] stk_nodes,
    double[:, ::1] stk_daps,
    double[:, ::1] stk_dls,
    double[:, ::1] stk_ws,
    double[::1] best_dls,
    Py_ssize_t[::1] best_prunes,
    Py_ssize_t[::1] best_dirs,
    Py_ssize_t[::1] best_regs,
    bint parallel=False,
):
    r"""Find the steepest-descent balanced SPR move across a preorder-indexed tree.

    Requires ``tree`` to be indexed in preorder (``order[i] == i``, so every ancestor
    has a strictly smaller node index than its descendants and ``lft < rgt``). Groups
    each internal parent ``par`` with its sibling pair ``(lft, rgt)`` to extract
    ``adm[lft, :]`` and ``adm[rgt, :]`` once into L2-cached row buffers and reuses
    node-local precomputed differences ``dv1_sub``/``dv2_sub``, reducing ``adm`` DRAM
    reads from ~3.5 n^2 to ~1.0 n^2 while accumulating gains in double precision to
    prevent float32 drift.

    Returns
    -------
    best_dl : float
        Actual balanced tree-length change of the best improving move (negative), or
        ``0.0`` if no improving move exists.
    best_prune : int
        Pruned node index of the best move.
    best_dir : int
        Prune orientation (``0``: lower subtree, ``1``: upper subtree).
    best_regraft : int
        Regraft branch node index of the best move.

    """
    cdef Py_ssize_t n = tree.shape[0]
    cdef Py_ssize_t n2 = 2 * n - 3
    cdef Py_ssize_t i, idx, n_int = 0, par, lft, rgt, off_v, tid
    cdef Py_ssize_t loc_p, loc_dir, loc_reg
    cdef double loc_dl, d_c1_c2

    cdef floating* adm_0 = &adm[0]
    cdef Py_ssize_t* tree_0 = &tree[0, 0]
    cdef Py_ssize_t* int_0 = &int_nodes[0]
    cdef double* dv1_0 = &dv1_sub[0]
    cdef double* dv2_0 = &dv2_sub[0]
    cdef floating* r0_0 = &row_0[0]
    cdef floating* rl_0 = &rows_l[0, 0]
    cdef floating* rr_0 = &rows_r[0, 0]
    cdef Py_ssize_t* stk_n_0 = &stk_nodes[0, 0]
    cdef double* stk_d_0 = &stk_daps[0, 0]
    cdef double* stk_l_0 = &stk_dls[0, 0]
    cdef double* stk_w_0 = &stk_ws[0, 0]
    cdef Py_ssize_t stk_stride = stk_nodes.shape[1]
    cdef floating* row_l
    cdef floating* row_r
    cdef floating* row_par
    cdef Py_ssize_t* sn
    cdef double* sd
    cdef double* sl
    cdef double* sw

    # Copy root row `adm[0, 1..n-1]` so `par == 0` has a valid in-bounds row pointer.
    memcpy(&r0_0[1], adm_0, (n - 1) * sizeof(floating))

    # Precompute node-local `adm[v, c1] - adm[c1, c2]` and `adm[v, c2] - adm[c1, c2]`
    # and collect all internal nodes in preorder (`v < c1 < c2`).
    for i in range(n):
        lft = tree_0[i * 4]
        if lft:
            rgt = tree_0[i * 4 + 1]
            off_v = _adm_off(i, n2)
            d_c1_c2 = <double>adm_0[_adm_off(lft, n2) + rgt]
            dv1_0[i] = <double>adm_0[off_v + lft] - d_c1_c2
            dv2_0[i] = <double>adm_0[off_v + rgt] - d_c1_c2
            int_0[n_int] = i
            n_int += 1

    # Each internal node `par` handles down-prune `lft`, down-prune `rgt`, and
    # up-prune `par` using the shared extracted rows `row_l` and `row_r` (~2n work
    # per internal node, providing uniform OpenMP load balance).
    for idx in prange(
        n_int,
        nogil=True,
        schedule="dynamic",
        chunksize=8,
        use_threads_if=parallel,
    ):
        tid = _get_thread_num() if parallel else 0
        row_l = rl_0 + tid * stk_stride
        row_r = rr_0 + tid * stk_stride
        sn = stk_n_0 + tid * stk_stride
        sd = stk_d_0 + tid * stk_stride
        sl = stk_l_0 + tid * stk_stride
        sw = stk_w_0 + tid * stk_stride

        par = int_0[idx]
        lft = tree_0[par * 4]
        rgt = tree_0[par * 4 + 1]
        _extract_two_rows(lft, rgt, n, adm_0, row_l, row_r)
        row_par = r0_0 if par == 0 else adm_0 + _adm_off(par, n2)

        loc_dl = 0.0
        loc_p = 0
        loc_dir = 0
        loc_reg = 0

        # 1. Down-prune `lft` (into `rgt` clade, then up spine from `par`).
        if tree_0[rgt * 4]:
            _bal_spr_down_row(
                rgt, row_l, row_par, dv1_0, dv2_0,
                <double>row_par[lft], 0.0, 0.5, lft, 0,
                tree_0, sn, sd, sl, sw,
                &loc_dl, &loc_p, &loc_dir, &loc_reg,
            )
        if par != 0:
            _bal_spr_spine(
                lft, par, <double>row_l[rgt], row_l, row_r, dv1_0, dv2_0,
                n2, adm_0, tree_0, sn, sd, sl, sw,
                &loc_dl, &loc_p, &loc_dir, &loc_reg,
            )

        # 2. Down-prune `rgt` (into `lft` clade, then up spine from `par`).
        if tree_0[lft * 4]:
            _bal_spr_down_row(
                lft, row_r, row_par, dv1_0, dv2_0,
                <double>row_par[rgt], 0.0, 0.5, rgt, 0,
                tree_0, sn, sd, sl, sw,
                &loc_dl, &loc_p, &loc_dir, &loc_reg,
            )
        if par != 0:
            _bal_spr_spine(
                rgt, par, <double>row_r[lft], row_r, row_l, dv1_0, dv2_0,
                n2, adm_0, tree_0, sn, sd, sl, sw,
                &loc_dl, &loc_p, &loc_dir, &loc_reg,
            )

        # 3. Up-prune `par` (into `lft` and `rgt` clades; `par < c` for all c in clade).
        if tree_0[lft * 4]:
            _bal_spr_down_row(
                lft, row_par, row_r, dv1_0, dv2_0,
                <double>row_par[rgt], 0.0, 0.5, par, 1,
                tree_0, sn, sd, sl, sw,
                &loc_dl, &loc_p, &loc_dir, &loc_reg,
            )
        if tree_0[rgt * 4]:
            _bal_spr_down_row(
                rgt, row_par, row_l, dv1_0, dv2_0,
                <double>row_par[lft], 0.0, 0.5, par, 1,
                tree_0, sn, sd, sl, sw,
                &loc_dl, &loc_p, &loc_dir, &loc_reg,
            )

        best_dls[idx] = loc_dl
        best_prunes[idx] = loc_p
        best_dirs[idx] = loc_dir
        best_regs[idx] = loc_reg

    # Deterministic reduction across internal nodes (lowest parent index breaks ties).
    cdef double g_dl = 0.0
    cdef Py_ssize_t g_p = 0, g_dir = 0, g_reg = 0
    for idx in range(n_int):
        if best_dls[idx] < g_dl:
            g_dl = best_dls[idx]
            g_p = best_prunes[idx]
            g_dir = best_dirs[idx]
            g_reg = best_regs[idx]

    return 0.25 * g_dl, g_p, g_dir, g_reg


cdef inline double _ols_spr_step(
    Py_ssize_t n_a,
    Py_ssize_t n_p,
    Py_ssize_t n_s,
    Py_ssize_t n_r,
    double d_ap,
    double d_sr,
    double d_as,
    double d_pr,
    double d_ar,
    double d_ps,
) noexcept nogil:
    """Compute ``2 * (L_after - L_before)`` for one OLS NNI step along an SPR path.

    Swaps subtrees P and S in quartet (A, P) | (S, R) -> (A, S) | (P, R) following
    Eq. 9 of Desper and Gascuel (2002). Uses double precision throughout to prevent
    cancellation and mantissa loss in float32 mode.

    """
    cdef double num = <double>(n_a * n_r + n_p * n_s)
    cdef double lam = num / <double>((n_a + n_p) * (n_s + n_r))
    cdef double lamp = num / <double>((n_a + n_s) * (n_p + n_r))
    return (
        (lamp - 1.0) * (d_ap + d_sr)
        - (lam - 1.0) * (d_as + d_pr)
        + (lam - lamp) * (d_ar + d_ps)
    )


cdef inline void _ols_spr_down_row(
    Py_ssize_t n_p,
    Py_ssize_t start,
    floating* row_p,
    double* dc12,
    double* na_dv1,
    double* na_dv2,
    double* inv_den,
    double sap_init,
    double dl_init,
    Py_ssize_t prune_dir,
    Py_ssize_t m,
    Py_ssize_t* tree_0,
    Py_ssize_t* tacts_0,
    Py_ssize_t* stk_node,
    double* stk_sap,
    double* stk_dl,
    double* best_dl,
    Py_ssize_t* best_dir,
    Py_ssize_t* best_reg,
) noexcept nogil:
    """Evaluate OLS SPR regraft branches downward using L2-cached row buffers.

    Carries ``sap = n_as * d_ap`` on the stack in double precision to avoid child-push
    divisions and float32 count-subtraction cancellation, reuses ``inv_nas = 1 / n_as``,
    precomputed ``dc12``/``na_dv1``/``na_dv2``/``inv_den``, and ``lam2 = 1 - lam1``,
    cutting 8 divisions to 3 per internal node.

    """
    cdef Py_ssize_t sp = 1
    cdef Py_ssize_t v, c1, c2, n_c1, n_c2, n_as
    cdef double num1, num2
    cdef double sap, dl, inv_nas, d_ap, d_p_c1, d_p_c2, d_as_c1, d_as_c2
    cdef double s0, s1, s2, lam1, lam2, lamp1, lamp2, dl1, dl2

    stk_node[0] = start
    stk_sap[0] = sap_init
    stk_dl[0] = dl_init

    while sp:
        sp -= 1
        v = stk_node[sp]
        sap = stk_sap[sp]
        dl = stk_dl[sp]

        c1 = tree_0[v * 4]
        c2 = tree_0[v * 4 + 1]
        n_c1 = tacts_0[c1]
        n_c2 = tacts_0[c2]
        n_as = m - tacts_0[v] - n_p
        inv_nas = 1.0 / <double>n_as

        d_ap = sap * inv_nas
        d_p_c1 = <double>row_p[c1]
        d_p_c2 = <double>row_p[c2]
        d_as_c1 = (na_dv1[v] - n_p * d_p_c1) * inv_nas
        d_as_c2 = (na_dv2[v] - n_p * d_p_c2) * inv_nas

        s0 = d_ap + dc12[v]
        s1 = d_as_c2 + d_p_c1
        s2 = d_as_c1 + d_p_c2

        num1 = <double>(n_as * n_c1 + n_p * n_c2)
        num2 = <double>(n_as * n_c2 + n_p * n_c1)
        lam1 = num1 * inv_den[v]
        lam2 = 1.0 - lam1
        lamp1 = num1 / <double>((n_as + n_c2) * (n_p + n_c1))
        lamp2 = num2 / <double>((n_as + n_c1) * (n_p + n_c2))

        # Step into left child c1 (side subtree c2).
        dl1 = dl + (lamp1 - 1.0) * s0 - (lam1 - 1.0) * s1 + (lam1 - lamp1) * s2
        if dl1 < best_dl[0]:
            best_dl[0] = dl1
            best_dir[0] = prune_dir
            best_reg[0] = c1

        # Step into right child c2 (side subtree c1).
        dl2 = dl + (lamp2 - 1.0) * s0 - (lam2 - 1.0) * s2 + (lam2 - lamp2) * s1
        if dl2 < best_dl[0]:
            best_dl[0] = dl2
            best_dir[0] = prune_dir
            best_reg[0] = c2

        # Push internal children (right first so left is visited first; 0 divisions).
        if tree_0[c2 * 4]:
            stk_node[sp] = c2
            stk_sap[sp] = sap + n_c1 * d_p_c1
            stk_dl[sp] = dl2
            sp += 1
        if tree_0[c1 * 4]:
            stk_node[sp] = c1
            stk_sap[sp] = sap + n_c2 * d_p_c2
            stk_dl[sp] = dl1
            sp += 1


def _ols_spr_search(
    floating[::1] adm,
    Py_ssize_t[:, ::1] tree,
    Py_ssize_t[::1] tacts,
    double[::1] dc12,
    double[::1] na_dv1,
    double[::1] na_dv2,
    double[::1] inv_den,
    floating[:, ::1] rows_p,
    Py_ssize_t[:, ::1] stk_nodes,
    double[:, ::1] stk_saps,
    double[:, ::1] stk_dls,
    double[::1] best_dls,
    Py_ssize_t[::1] best_dirs,
    Py_ssize_t[::1] best_regs,
    bint parallel=False,
):
    r"""Find the steepest-descent OLS SPR move across the entire tree.

    OLS counterpart of :func:`_bal_spr_search`, using node-local precomputed
    ``dc12``/``na_dv1``/``na_dv2``/``inv_den``, L2-cached per-node row extraction,
    algebraic division reduction, and double-precision scalar accumulation in
    :func:`_ols_spr_down_row`.

    Returns
    -------
    best_dl : float
        Actual OLS tree-length change of the best improving move (negative), or ``0.0``
        if no improving move exists.
    best_prune : int
        Pruned node index of the best move.
    best_dir : int
        Prune orientation (``0``: lower subtree, ``1``: upper subtree).
    best_regraft : int
        Regraft branch node index of the best move.

    """
    cdef Py_ssize_t m = tacts[0] + 1
    cdef Py_ssize_t n = tree.shape[0]
    cdef Py_ssize_t n2 = 2 * n - 3
    cdef Py_ssize_t i, p, tid, par, sib, prev, v, cousin, off_v, lft, rgt
    cdef Py_ssize_t n_p, n_a_orig, n_as, n_v, n_c
    cdef Py_ssize_t loc_dir, loc_reg
    cdef double loc_dl, sap, d_ap, dl, dl_c, inv_nas
    cdef double d_p_v, d_p_c, d_v_c, d_prev_v, d_prev_c, d_as_v, d_as_c

    cdef floating* adm_0 = &adm[0]
    cdef Py_ssize_t* tree_0 = &tree[0, 0]
    cdef Py_ssize_t* tacts_0 = &tacts[0]
    cdef double* dc12_0 = &dc12[0]
    cdef double* nadv1_0 = &na_dv1[0]
    cdef double* nadv2_0 = &na_dv2[0]
    cdef double* iden_0 = &inv_den[0]
    cdef floating* rp_0 = &rows_p[0, 0]
    cdef Py_ssize_t* stk_n_0 = &stk_nodes[0, 0]
    cdef double* stk_s_0 = &stk_saps[0, 0]
    cdef double* stk_l_0 = &stk_dls[0, 0]
    cdef Py_ssize_t stk_stride = stk_nodes.shape[1]
    cdef floating* row_p
    cdef Py_ssize_t* sn
    cdef double* ss
    cdef double* sl

    # Precompute node-local quantities for all internal nodes in O(n).
    for i in range(n):
        lft = tree_0[i * 4]
        if lft:
            rgt = tree_0[i * 4 + 1]
            off_v = _adm_off(i, n2)
            n_a_orig = m - tacts_0[i]
            dc12_0[i] = <double>_get_adm(adm_0, n2, lft, rgt)
            nadv1_0[i] = n_a_orig * <double>adm_0[_adm_idx(i, off_v, lft, n2)]
            nadv2_0[i] = n_a_orig * <double>adm_0[_adm_idx(i, off_v, rgt, n2)]
            iden_0[i] = 1.0 / <double>(n_a_orig * tacts_0[i])

    for p in prange(
        n,
        nogil=True,
        schedule="dynamic",
        chunksize=8,
        use_threads_if=parallel,
    ):
        tid = _get_thread_num() if parallel else 0
        row_p = rp_0 + tid * stk_stride
        sn = stk_n_0 + tid * stk_stride
        ss = stk_s_0 + tid * stk_stride
        sl = stk_l_0 + tid * stk_stride

        _extract_one_row(p, n, adm_0, row_p)

        loc_dl = 0.0
        loc_dir = 0
        loc_reg = 0

        # Part 1: Down-prune lower subtree p^L (all non-root nodes).
        if p > 0:
            n_p = tacts_0[p]
            par = tree_0[p * 4 + 2]
            sib = tree_0[p * 4 + 3]

            # 1a: Slide p^L downward into sibling clade.
            if tree_0[sib * 4]:
                _ols_spr_down_row(
                    n_p, sib, row_p, dc12_0, nadv1_0, nadv2_0, iden_0,
                    (m - tacts_0[par]) * <double>row_p[par],
                    0.0, 0, m, tree_0, tacts_0, sn, ss, sl,
                    &loc_dl, &loc_dir, &loc_reg,
                )

            # 1b: Slide p^L upward along the spine toward root 0 and into cousins.
            if par != 0:
                sap = tacts_0[sib] * <double>row_p[sib]
                dl = 0.0
                prev = par
                while True:
                    v = tree_0[prev * 4 + 2]
                    cousin = tree_0[prev * 4 + 3]
                    off_v = _adm_off(v, n2)

                    n_a_orig = tacts_0[prev]
                    n_as = n_a_orig - n_p
                    n_v = m - tacts_0[v]
                    n_c = tacts_0[cousin]
                    inv_nas = 1.0 / <double>n_as
                    d_ap = sap * inv_nas

                    d_p_v = <double>row_p[v]
                    d_p_c = <double>row_p[cousin]
                    d_v_c = <double>adm_0[_adm_idx(v, off_v, cousin, n2)]
                    d_prev_v = <double>adm_0[_adm_idx(v, off_v, prev, n2)]
                    d_prev_c = <double>_get_adm(adm_0, n2, prev, cousin)

                    d_as_v = (n_a_orig * d_prev_v - n_p * d_p_v) * inv_nas
                    d_as_c = (n_a_orig * d_prev_c - n_p * d_p_c) * inv_nas

                    # Choice 1: turn into cousin branch (side subtree v^U).
                    dl_c = dl + _ols_spr_step(
                        n_as, n_p, n_v, n_c, d_ap, d_v_c, d_as_v, d_p_c, d_as_c, d_p_v
                    )
                    if dl_c < loc_dl:
                        loc_dl = dl_c
                        loc_dir = 0
                        loc_reg = cousin
                    if tree_0[cousin * 4]:
                        _ols_spr_down_row(
                            n_p, cousin, row_p, dc12_0, nadv1_0, nadv2_0, iden_0,
                            sap + n_v * d_p_v,
                            dl_c, 0, m, tree_0, tacts_0, sn, ss, sl,
                            &loc_dl, &loc_dir, &loc_reg,
                        )

                    # Choice 2: continue upward onto branch v (side subtree cousin^L).
                    dl = dl + _ols_spr_step(
                        n_as, n_p, n_c, n_v, d_ap, d_v_c, d_as_c, d_p_v, d_as_v, d_p_c
                    )
                    if dl < loc_dl:
                        loc_dl = dl
                        loc_dir = 0
                        loc_reg = v

                    if v == 0:
                        break
                    sap = sap + n_c * d_p_c
                    prev = v

        # Part 2: Up-prune upper subtree p^U (all internal nodes, including root 0).
        lft = tree_0[p * 4]
        if lft:
            n_p = m - tacts_0[p]
            rgt = tree_0[p * 4 + 1]
            if tree_0[lft * 4]:
                _ols_spr_down_row(
                    n_p, lft, row_p, dc12_0, nadv1_0, nadv2_0, iden_0,
                    tacts_0[rgt] * <double>row_p[rgt],
                    0.0, 1, m, tree_0, tacts_0, sn, ss, sl,
                    &loc_dl, &loc_dir, &loc_reg,
                )
            if tree_0[rgt * 4]:
                _ols_spr_down_row(
                    n_p, rgt, row_p, dc12_0, nadv1_0, nadv2_0, iden_0,
                    tacts_0[lft] * <double>row_p[lft],
                    0.0, 1, m, tree_0, tacts_0, sn, ss, sl,
                    &loc_dl, &loc_dir, &loc_reg,
                )

        best_dls[p] = loc_dl
        best_dirs[p] = loc_dir
        best_regs[p] = loc_reg

    # Deterministic reduction across all pruned nodes (lowest node index breaks ties).
    cdef double g_dl = 0.0
    cdef Py_ssize_t g_p = 0, g_dir = 0, g_reg = 0
    for p in range(n):
        if best_dls[p] < g_dl:
            g_dl = best_dls[p]
            g_p = p
            g_dir = best_dirs[p]
            g_reg = best_regs[p]

    return 0.5 * g_dl, g_p, g_dir, g_reg
