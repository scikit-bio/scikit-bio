# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

# cython: language_level=3, boundscheck=False, wraparound=False, cdivision=True

from cython cimport floating, view
from cython.parallel cimport prange
from libc.math cimport INFINITY

cdef extern from *:
    """
    #ifdef _OPENMP
        #include <omp.h>
        static inline int _nj_get_max_threads(void) { return omp_get_max_threads(); }
    #else
        static inline int _nj_get_max_threads(void) { return 1; }
    #endif
    """
    int _nj_get_max_threads()


def _get_num_threads():
    """Determine the number of threads that will be used by OpenMP.

    If OpenMP is not installed in the system, it will return 1.

    """
    return _nj_get_max_threads()


def nj_minq_cy(floating[:, ::view.contiguous] dm, floating[::1] sums):
    r"""Find the minimum value in a Q-matrix during the NJ algorithm.

    Parameters
    ----------
    dm : (N, N) ndarray
        Distance matrix.
    sums : (N,) ndarray
        Distance sum vector.

    Returns
    -------
    (int, int)
        Row and column indices of the minimum value.

    See Also
    --------
    skbio.tree.nj

    Notes
    -----
    The agglomerative clustering algorithm neighbor joining (NJ) involves converting
    the original distance matrix into a "Q-matrix" and finding the location of the
    minimum _q_ value in the matrix.

    .. math::

        Q(i, j) = (n - 2) d(i, j) - \sum d(i) - \sum d(j)

    This function calculates _q_ values and finds the minimum as the calculation goes,
    and avoids creating the entire Q-matrix, thereby saving compute.

    """
    cdef Py_ssize_t n = dm.shape[0]
    cdef Py_ssize_t i, j
    cdef floating n_2 = n - 2.0

    # current minimum q value and its location
    cdef Py_ssize_t min_i, min_j
    cdef floating min_q = <floating>INFINITY

    # current q value and minimum q value plus \sum d(i)
    cdef floating q_plus, min_q_plus

    # loop the upper-right triangle of the distance matrix
    # i < j is guaranteed
    for i in range(n):
        min_q_plus = min_q + sums[i]
        for j in range(i + 1, n):
            q_plus = dm[i, j] * n_2 - sums[j]
            if q_plus < min_q_plus:
                min_q_plus = q_plus
                min_q = q_plus - sums[i]
                min_i, min_j = i, j

    return min_i, min_j


cdef inline void _row_min(floating[:, ::view.contiguous] dm, floating[::1] sums,
                          Py_ssize_t i, floating n_2, floating[::1] vals,
                          Py_ssize_t[::1] jidx) noexcept nogil:
    """Scan row ``i`` of the upper triangle and slot its minimum.

    Stores the row's minimum q value and the position of its first occurrence
    (lexicographically first on ties, as in ``nj_minq_cy``).
    """
    cdef Py_ssize_t n = dm.shape[0]
    cdef Py_ssize_t j
    cdef floating q_plus
    cdef floating min_v = <floating>INFINITY
    # Writing to vals[i] / jidx[i] inside the branch prevents GCC from
    # if-converting the check into a branchless minsd/cmova pair, whose
    # loop-carried 4-cycle minsd latency cuts per-thread throughput roughly in
    # half. Updates occur only O(log n) times per row, so the conditional
    # branch predicts nearly perfectly.
    vals[i] = min_v
    jidx[i] = i + 1
    for j in range(i + 1, n):
        q_plus = dm[i, j] * n_2 - sums[j]
        if q_plus < min_v:
            min_v = q_plus
            vals[i] = q_plus
            jidx[i] = j


def nj_minq_cy_p(floating[:, ::view.contiguous] dm, floating[::1] sums,
                 floating[::1] vals, Py_ssize_t[::1] jidx):
    r"""Find the Q-matrix minimum during the NJ algorithm, in parallel.

    Parameters
    ----------
    dm : (N, N) ndarray
        Distance matrix.
    sums : (N,) ndarray
        Distance sum vector.
    vals : (N,) ndarray
        Scratch space for per-row minimum q values. May be reused across calls.
    jidx : (N,) ndarray
        Scratch space for per-row minimum positions.

    Returns
    -------
    (int, int)
        Row and column indices of the minimum value.

    See Also
    --------
    nj_minq_cy

    Notes
    -----
    This is a parallel counterpart of ``nj_minq_cy`` computing the same
    quantity:

    .. math::

        Q(i, j) = (n - 2) d(i, j) - \sum d(i) - \sum d(j)

    Rows of the upper triangle are processed in mirrored pairs: group ``g``
    scans rows ``g`` and ``n - 2 - g`` together, whose combined length is
    ``n`` regardless of ``g``, so every group carries the same amount of work
    and can be partitioned into contiguous static chunks across threads
    (avoiding false sharing on adjacent slots of ``vals`` and ``jidx``). Each
    group writes one slot per row; nothing is shared or reduced inside the
    parallel loop.

    The row slots are then combined by a serial loop over rows in increasing
    order, which replays exactly the comparisons and floating-point
    operations of the serial kernel -- ``min_q_plus = min_q + sums[i]``
    followed by a strict comparison against the row's slotted value. The
    selected pair is therefore identical to the serial kernel's result, for
    every input and every number of threads.

    """
    cdef Py_ssize_t n = dm.shape[0]
    cdef Py_ssize_t g, i2, i, min_i = 0, min_j = 1
    cdef floating n_2 = n - 2.0
    cdef floating min_q = <floating>INFINITY
    cdef floating min_q_plus

    for g in prange(n // 2, nogil=True, schedule='static'):
        _row_min(dm, sums, g, n_2, vals, jidx)
        i2 = n - 2 - g
        if i2 != g:
            _row_min(dm, sums, i2, n_2, vals, jidx)

    for i in range(n - 1):
        min_q_plus = min_q + sums[i]
        if vals[i] < min_q_plus:
            min_q = vals[i] - sums[i]
            min_i = i
            min_j = jidx[i]
    return min_i, min_j


def nj_reduce_cy(
    floating[:, ::view.contiguous] mat,
    floating[::1] sums,
    Py_ssize_t i,
    Py_ssize_t j,
    double lam,
    double mu,
    double c,
    bint is_nj=True,
    bint parallel=False,
):
    r"""Reduce one active symmetric matrix and its row sums after a join.

    Called once per step by NJ (``is_nj=True``, ``c = d_ij / 2``) and twice per
    step by BioNJ (once for distances with ``c = c_d`` and once for variances
    with ``c = c_v``, ``is_nj=False``).

    The contiguous row update, row swap, and final row sum run sequentially
    (fitting in L1/L2 cache and guaranteeing bit-identical results across
    thread counts), while the strided column scatters run in OpenMP ``prange``
    when ``parallel`` is True.
    """
    cdef Py_ssize_t n = mat.shape[0]
    cdef Py_ssize_t n_1 = n - 1
    cdef Py_ssize_t k
    cdef floating lam_ = <floating>lam
    cdef floating mu_ = <floating>mu
    cdef floating c_ = <floating>c
    cdef floating half = <floating>0.5
    cdef floating zero = <floating>0.0
    cdef floating a, b, avg, val, s_i

    with nogil:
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

        for k in prange(n, schedule='static', use_threads_if=parallel):
            mat[k, i] = mat[i, k]

        if j != n_1:
            for k in range(n_1):
                mat[j, k] = mat[n_1, k]
            mat[j, j] = zero
            for k in prange(n_1, schedule='static', use_threads_if=parallel):
                mat[k, j] = mat[j, k]
            sums[j] = sums[n_1]

        s_i = zero
        for k in range(n_1):
            s_i += mat[i, k]
        sums[i] = s_i
