# -----------------------------------------------------------------------------
#  Copyright (c) 2021-2021, scikit-bio development team.
#
#  Distributed under the terms of the Modified BSD License.
#
#  The full license is in the file LICENSE.txt, distributed with this software.
# -----------------------------------------------------------------------------

# cython: language_level=3, boundscheck=False, wraparound=False, cdivision=True

cimport cython
import numpy as np
cimport numpy as cnp
cnp.import_array()
from cython.parallel import prange
from libc.math cimport sqrt, fabs


ctypedef cnp.npy_intp intp_t

ctypedef fused TReal:
    float
    double

ctypedef fused floating:
    cnp.float64_t
    cnp.float32_t

ctypedef cnp.float64_t float64_t
ctypedef cnp.float32_t float32_t


cdef inline Py_ssize_t condensed_index(Py_ssize_t i, Py_ssize_t j, Py_ssize_t n) nogil:
    """
    Get index for condensed form from redundant form indices.
    
    This is a Cython implementation of the _condensed_index function
    that can be used in nogil context.
    
    Parameters
    ----------
    i, j : Py_ssize_t
        Matrix coordinates (row, col). Assumes i < j for upper triangular access.
    n : Py_ssize_t
        Sample size of the square matrix.
    
    Returns
    -------
    Py_ssize_t
        Index in the condensed form vector.
    """
    cdef Py_ssize_t i_min, j_max
    
    # Ensure i < j (swap if necessary)
    if i > j:
        i_min = j
        j_max = i
    else:
        i_min = i
        j_max = j
    
    # Formula: i_min * n + j_max - ((i_min + 2) * (i_min + 1)) // 2
    return i_min * n + j_max - ((i_min + 2) * (i_min + 1)) // 2


def is_symmetric_and_hollow_cy(TReal[:, ::1] mat, bint parallel=True):
    """
    Check if mat is symmetric and hollow.
    Equivalent to [not (mat.T != mat).any(), np.trace(mat) == 0]

    Parameters
    ----------
    mat : 2D array_like
        Distance matrix.
    parallel : bool, optional
        Use OpenMP threads if True.

    Result:
    -------
    is_symmetric : bool
        not (mat.T != mat).any()
    is_hollow : bool
        np.trace(mat) == 0
    """
    cdef Py_ssize_t in_n = mat.shape[0]
    cdef Py_ssize_t in2 = mat.shape[1]

    assert in_n == in2

    cdef Py_ssize_t trow,tcol
    cdef Py_ssize_t trow_max,tcol_max
    cdef Py_ssize_t row,col

    cdef TReal testval

    # use int instead of bool for portability
    cdef int is_sym = True
    cdef int is_hollow = True

    # use a tiled approach to maximize memory locality
    for trow in prange(0, in_n, 24, nogil=True, use_threads_if=parallel):
        trow_max = min(trow+24, in_n)
        for tcol in range(0, in_n, 24):
            tcol_max = min(tcol+24, in_n)
            for row in range(trow, trow_max, 1):
                for col in range(tcol, tcol_max, 1):
                   is_sym &= (mat[row,col]==mat[col,row])
            if (trow==tcol): # diagonal block, only ones that can have col==row
                for col in range(tcol, tcol_max, 1):
                   is_hollow &= (mat[col,col]==0)

    return [(is_sym==True), (is_hollow==True)]



def distmat_reorder_cy(TReal[:, ::1] in_mat, intp_t[::1] reorder_vec,
                       TReal[:, ::1] out_mat, bint parallel=True):
    """
    Reorder the rows and columns of a distance matrix
    given a reorder vector.
    Not all of the columns need to be used.

    For example:
     [ [0, 1, 2, 3] ,
       [1, 0, 4, 5] ,
       [2, 4, 0, 6] ,
       [3, 5, 6, 0] ]
     with
     [1,0,3,2]
     will result in
     [ [0, 1, 5, 4] ,
       [1, 0, 3, 2] ,
       [5, 3, 0, 6] ,
       [4, 2, 6, 0] ]

    Note: No error checking is performed.
          The caller must ensure that all values in reorder_vec are valid

    Parameters
    ----------
    in_mat : 2D array_like
        Distance matrix.
    reorder_vec : 1D_array_like
        List of permutation indexes
    out_mat : 2D array_like
        Output, Distance matrix, must be same size as reorder_vec
    parallel : bool, optional
        Use OpenMP threads if True.
    """
    cdef Py_ssize_t in_n = in_mat.shape[0]
    cdef Py_ssize_t in2 = in_mat.shape[1]
    cdef Py_ssize_t out_n = reorder_vec.shape[0]
    cdef Py_ssize_t on2 = out_mat.shape[0]
    cdef Py_ssize_t on3 = out_mat.shape[1]

    assert in_n == in2
    assert out_n == on2
    assert out_n == on3

    cdef Py_ssize_t row,col
    cdef Py_ssize_t vrow

    for row in prange(out_n, nogil=True, use_threads_if=parallel):
        vrow = reorder_vec[row]
        for col in range(out_n):
           out_mat[row,col] = in_mat[vrow, reorder_vec[col]]


def distmat_reorder_condensed_cy(TReal[:, ::1] in_mat, intp_t[::1] reorder_vec,
                                 TReal[::1] out_mat_condensed,
                                 bint parallel=True):
    """
    Reorder the rows and columns of a distance matrix
    given a reorder vector.
    Not all of the columns need to be used.

    For example:
     [ [0, 1, 2, 3] ,
       [1, 0, 4, 5] ,
       [2, 4, 0, 6] ,
       [3, 5, 6, 0] ]
     with
     [1,0,3,2]
     will result in
     [ 1, 5, 4, 3, 2, 6 ]

    Note: No error checking is performed.
          The caller must ensure that all values in reorder_vec are valid

    Parameters
    ----------
    in_mat : 2D array_like
        Distance matrix.
    reorder_vec : 1D_array_like
        List of permutation indexes
    out_mat_condensed : 1D array_like
        Output, condensed distance matrix
    parallel : bool, optional
        Use OpenMP threads if True.
    """
    cdef Py_ssize_t in_n = in_mat.shape[0]
    cdef Py_ssize_t in2 = in_mat.shape[1]
    cdef Py_ssize_t out_n = reorder_vec.shape[0]
    cdef Py_ssize_t on2 = out_mat_condensed.shape[0]

    assert in_n == in2
    assert on2 == ((out_n-1)*out_n)/2

    cdef Py_ssize_t row,col
    cdef Py_ssize_t vrow
    cdef Py_ssize_t idx

    for row in prange(out_n-1, nogil=True, use_threads_if=parallel):
        vrow = reorder_vec[row]
        idx = row*(out_n-1) - ((row-1)*row)//2
        for col in range(out_n-row-1):
           out_mat_condensed[idx+col] = in_mat[vrow, reorder_vec[col+row+1]]



def mantel_perm_pearsonr_cy(TReal[:, ::1] x_data, intp_t[:, ::1] perm_order,
                            TReal xmean, TReal normxm,
                            TReal[::1] ym_normalized,
                            TReal[::1] permuted_stats):
    """
    Fused permute, fma, pearsonr for mantel.

    Replaces the following python code:
    def _mantel_perm_pearsonr_one(x_flat, xmean, normxm, ym_normalized):
        # inline pearsonr, condensed from scipy.stats.pearsonr
        # and reusing some of the known values
        xm_normalized = (x_flat - xmean)/normxm
        one_stat = np.dot(xm_normalized, ym_normalized)
        one_stat = max(min(one_stat, 1.0), -1.0)
        return one_stat

    perm_gen = (_mantel_perm_pearsonr_one(distmat_reorder_condensed(x._data, perm_order[p,:]),
                                          xmean, normxm, ym_normalized)
                for p in range(permutations))
    permuted_stats = np.fromiter(perm_gen, np.float, count=permutations)

    Parameters
    ----------
    x_data : 2D array_like
        Distance matrix.
    perm_order : 2D array_like
        List of permutation orders.
    xmean: real
        Mean value of condensed x_data
    normxm: real
        Norm of pre-processed xm
    ym_normalized : 1D_array_like
        Normalized condensed y_data
    permuted_stats : 1D array_like
        Output, Pearson stats
    """
    cdef Py_ssize_t in_n = x_data.shape[0]
    cdef Py_ssize_t in2 = x_data.shape[1]
    cdef Py_ssize_t perms_n = perm_order.shape[0]
    cdef Py_ssize_t out_n = perm_order.shape[1]
    cdef Py_ssize_t y_n = ym_normalized.shape[0]
    cdef Py_ssize_t on2 = permuted_stats.shape[0]

    assert in_n == in2
    assert y_n == ((out_n-1)*out_n)/2
    assert perms_n == on2

    cdef Py_ssize_t p
    cdef Py_ssize_t row,col,icol
    cdef Py_ssize_t vrow
    cdef Py_ssize_t idx

    cdef TReal mul = 1.0/normxm
    cdef TReal add = -xmean/normxm

    cdef TReal my_ps
    cdef TReal yval
    cdef TReal xval

    for p in prange(perms_n, nogil=True):
        my_ps = 0.0
        for row in range(out_n-1):
            vrow = perm_order[p, row]
            idx = row*(out_n-1) - ((row-1)*row)//2
            for icol in range(out_n-row-1):
               col = icol+row+1
               yval = ym_normalized[idx+icol]
               xval = x_data[vrow, perm_order[p, col]]*mul + add
               # do not use += to avoid having prange consider it for reduction
               my_ps = yval*xval + my_ps

        # Presumably, if abs(one_stat) > 1, then it is only some small artifact of
        # floating point arithmetic.
        if my_ps>1.0:
            my_ps = 1.0
        elif my_ps<-1.0:
            my_ps = -1.0
        permuted_stats[p] = my_ps



def mantel_perm_pearsonr_condensed_cy(TReal[::1] x_data_condensed, 
                                      intp_t[:, ::1] perm_order,
                                      TReal xmean, TReal normxm,
                                      TReal[::1] ym_normalized,
                                      TReal[::1] permuted_stats):
    """
    Fused permute, fma, pearsonr for mantel using condensed distance matrix format.
    
    This is similar to mantel_perm_pearsonr_cy but accepts x_data in condensed form (1D array)
    instead of the full 2D distance matrix.
    
    Parameters
    ----------
    x_data_condensed : 1D array_like
        Condensed distance matrix (lower triangle only).
    perm_order : 2D array_like
        List of permutation orders.
    xmean: real
        Mean value of condensed x_data
    normxm: real
        Norm of pre-processed xm
    ym_normalized : 1D_array_like
        Normalized condensed y_data
    permuted_stats : 1D array_like
        Output, Pearson stats
    """
    cdef Py_ssize_t x_n = x_data_condensed.shape[0]
    cdef Py_ssize_t perms_n = perm_order.shape[0]
    cdef Py_ssize_t out_n = perm_order.shape[1]
    cdef Py_ssize_t y_n = ym_normalized.shape[0]
    cdef Py_ssize_t on2 = permuted_stats.shape[0]

    assert x_n == ((out_n-1)*out_n)/2
    assert y_n == ((out_n-1)*out_n)/2
    assert perms_n == on2

    cdef Py_ssize_t p
    cdef Py_ssize_t row, col, icol
    cdef Py_ssize_t vrow, vcol
    cdef Py_ssize_t idx, x_idx

    cdef TReal mul = 1.0/normxm
    cdef TReal add = -xmean/normxm

    cdef TReal my_ps
    cdef TReal yval
    cdef TReal xval

    for p in prange(perms_n, nogil=True):
        my_ps = 0.0
        for row in range(out_n-1):
            vrow = perm_order[p, row]
            idx = row*(out_n-1) - ((row-1)*row)//2
            for icol in range(out_n-row-1):
                col = icol+row+1
                vcol = perm_order[p, col]

                x_idx = condensed_index(vrow, vcol, out_n)

                yval = ym_normalized[idx+icol]
                xval = x_data_condensed[x_idx]*mul + add
                my_ps = yval*xval + my_ps

        if my_ps>1.0:
            my_ps = 1.0
        elif my_ps<-1.0:
            my_ps = -1.0
        permuted_stats[p] = my_ps



def permanova_f_stat_sW_cy(TReal[:, ::1] distance_matrix,
                           Py_ssize_t[::1] group_sizes,
                           Py_ssize_t[::1] grouping):
    """Compute PERMANOVA pseudo-F partial statistic."""
    cdef Py_ssize_t in_n = distance_matrix.shape[0]
    cdef Py_ssize_t in2 = distance_matrix.shape[1]
    cdef Py_ssize_t in3 = grouping.shape[0]

    assert in_n == in2
    assert in_n == in3

    cdef double s_W = 0.0

    cdef Py_ssize_t group_idx
    cdef double local_s_W
    cdef double val

    cdef Py_ssize_t row, col, rowi, coli
    cdef Py_ssize_t in_n_2 = in_n//2

    for rowi in prange(in_n_2, nogil=True):
        # since columns get shorter, combine first and last
        row=rowi
        local_s_W = 0.0
        group_idx = grouping[row]
        for coli in range(in_n-row-1):
            col = coli+row+1
            if grouping[col] == group_idx:
                val = distance_matrix[row,col]
                local_s_W = local_s_W + val * val
        s_W += local_s_W/group_sizes[group_idx]

        row = in_n-rowi-2
        if row!=rowi: # don't double count
            local_s_W = 0.0
            group_idx = grouping[row]
            for coli in range(in_n-row-1):
                col = coli+row+1
                if grouping[col] == group_idx:
                    val = distance_matrix[row,col]
                    local_s_W = local_s_W + val * val
            s_W += local_s_W/group_sizes[group_idx]

    return s_W


def permanova_f_stat_sW_condensed_cy(TReal[::1] distance_matrix,
                           Py_ssize_t[::1] group_sizes,
                           Py_ssize_t[::1] grouping):
    """Compute PERMANOVA pseudo-F partial statistic."""
    cdef Py_ssize_t condensed_size = distance_matrix.shape[0]
    cdef Py_ssize_t grouping_size = grouping.shape[0]

    # Calculate the redundant form dimension from condensed vector length
    # Formula: n = (1 + sqrt(1 + 8*k)) / 2, where k is the condensed vector length
    cdef Py_ssize_t n = <Py_ssize_t>((1 + sqrt(1.0 + 8.0 * condensed_size)) / 2.0)

    assert n == grouping_size
    assert condensed_size == ((n - 1) * n) // 2

    cdef double s_W = 0.0

    cdef Py_ssize_t group_idx
    cdef double local_s_W
    cdef double val

    cdef Py_ssize_t row, col, rowi, coli, row1, idx_
    cdef Py_ssize_t in_n_2 = n//2

    for rowi in prange(in_n_2, nogil=True):
        # since columns get shorter, combine first and last
        row=rowi
        local_s_W = 0.0
        group_idx = grouping[row]
        row1 = row + 1
        for coli in range(n-row-1):
            col = coli + row1
            if grouping[col] == group_idx:
                idx_ = condensed_index(row, col, n)
                val = distance_matrix[idx_]
                local_s_W += val * val
        s_W += local_s_W / group_sizes[group_idx]

        row = n-rowi-2
        if row!=rowi: # don't double count
            local_s_W = 0.0
            group_idx = grouping[row]
            row1 = row + 1
            for coli in range(n-row-1):
                col = coli + row1
                if grouping[col] == group_idx:
                    idx_ = condensed_index(row, col, n)
                    val = distance_matrix[idx_]
                    local_s_W += val * val
            s_W += local_s_W / group_sizes[group_idx]

    return s_W


def geomedian_axis_one(floating[:, :] X, floating eps=1e-7,
                           size_t maxiters=500):
    """Compute high dimensional median.
    
    This function, its helpers (dist_euclidean, norm_euclidean, sum), and necessary
    type definitions (floating) were ported from hdmedians v0.14.2. The only change was
    changing "cdef" to "def" on the line defining the function. See
    https://github.com/daleroberts/hdmedians for more information.
    """
    cdef size_t p = X.shape[0]
    cdef size_t n = X.shape[1]

    cdef floating[:] y = np.mean(X, axis=1)

    if n == 1:
        return y

    if floating is cnp.float32_t:
        dtype = np.float32
    else:
        dtype = np.float64

    cdef floating[:] D = np.empty(n, dtype=dtype)
    cdef floating[:] Dinv = np.empty(n, dtype=dtype)
    cdef floating[:] W = np.empty(n, dtype=dtype)
    cdef floating[:] T = np.empty(p, dtype=dtype)
    cdef floating[:] y1 = np.empty(p, dtype=dtype)
    cdef floating[:] R = np.empty(p, dtype=dtype)

    cdef floating dist, Dinvs, total, r, rinv, tmp, Di
    cdef size_t nzeros = n
    cdef size_t iteration

    with nogil:
        iteration = 0
        while iteration < maxiters:

            for i in range(n):
                Di = _dist_euclidean(X[:, i], y)
                D[i] = Di
                if fabs(Di) > eps:
                    Dinv[i] = 1. / Di
                else:
                    Dinv[i] = 0.

            nzeros = n
            for i in range(n):
                if fabs(D[i]) > eps:
                    nzeros -= 1

            # Every point coincides with the current estimate, so the estimate
            # is already the median and there is no direction left to move in.
            # This test has to happen before the division below: when it holds,
            # every Dinv[i] is zero, so Dinvs is zero too and the division
            # raises instead of returning the coincident point.
            if nzeros == n:
                break

            Dinvs = _sum(Dinv)

            for i in range(n):
                W[i] = Dinv[i] / Dinvs

            for j in range(p):
                total = 0.
                for i in range(n):
                    if fabs(D[i]) > eps:
                        total += W[i] * X[j, i]
                T[j] = total

            if nzeros == 0:
                y1 = T
            else:
                for j in range(p):
                    R[j] = (T[j] - y[j]) * Dinvs
                r = _norm_euclidean(R)
                if r > eps:
                    rinv = nzeros/r
                else:
                    rinv = 0.
                for j in range(p):
                    y1[j] = max(0, 1-rinv)*T[j] + min(1, rinv)*y[j]

            dist = _dist_euclidean(y, y1)
            if dist < eps:
               break

            y[:] = y1
            iteration = iteration + 1
            
    return y


cdef floating _dist_euclidean(floating[:] x, floating[:] y) noexcept nogil:
    cdef size_t n = x.shape[0]
    cdef float64_t d = 0.
    cdef float64_t tmp
    for i in range(n):
        tmp = x[i] - y[i]
        d += tmp * tmp
    return <floating>sqrt(d)


cdef floating _norm_euclidean(floating[:] x) noexcept nogil:
    cdef size_t n = x.shape[0]
    cdef float64_t d = 0.
    for i in range(n):
        d += x[i] * x[i]
    return <floating>sqrt(d)


cdef floating _sum(floating[:] x) noexcept nogil:
    cdef size_t n = x.shape[0]
    cdef float64_t total = 0.
    for i in range(n):
        total += x[i]
    return <floating>total


cdef inline double _anosim_perm_cW(
    const double* ranks_ptr,
    const cnp.int32_t* grp_p,
    const cnp.int32_t* off_ptr,
    cnp.int32_t* ord_p,
    cnp.int32_t* head_p,
    Py_ssize_t n,
    Py_ssize_t num_groups,
) noexcept nogil:
    cdef Py_ssize_t g, i, a, b, start, end
    cdef cnp.int64_t u, n64 = n, row_base
    cdef double s_w = 0.0

    for g in range(num_groups):
        head_p[g] = off_ptr[g]
    for i in range(n):
        g = grp_p[i]
        ord_p[head_p[g]] = <cnp.int32_t>i
        head_p[g] += 1

    for g in range(num_groups):
        start = off_ptr[g]
        end = off_ptr[g + 1]
        for a in range(start, end - 1):
            u = ord_p[a]
            row_base = u * n64 - ((u + 2) * (u + 1)) // 2
            for b in range(a + 1, end):
                s_w += ranks_ptr[row_base + ord_p[b]]
    return s_w


@cython.initializedcheck(False)
def anosim_sW_condensed_cy(
    const double[::1] ranked_dists,
    const cnp.int32_t[:, ::1] groupings,
    const cnp.int32_t[::1] offsets,
    cnp.int32_t[:, ::1] order_buf,
    cnp.int32_t[:, ::1] heads_buf,
    double[::1] out,
    bint parallel=False,
):
    """Compute within-group sums of condensed ranks for a batch of groupings."""
    cdef Py_ssize_t batch_len = groupings.shape[0]
    cdef Py_ssize_t n = groupings.shape[1]
    cdef Py_ssize_t num_groups = offsets.shape[0] - 1
    cdef Py_ssize_t p

    assert batch_len >= 1 and n >= 2 and num_groups >= 1 and offsets[num_groups] == n
    assert ranked_dists.shape[0] == (<cnp.int64_t>n * (<cnp.int64_t>n - 1)) // 2
    assert order_buf.shape[0] >= batch_len and order_buf.shape[1] >= n
    assert heads_buf.shape[0] >= batch_len and heads_buf.shape[1] >= num_groups
    assert out.shape[0] >= batch_len

    for p in prange(batch_len, nogil=True, schedule="static", use_threads_if=parallel):
        out[p] = _anosim_perm_cW(
            &ranked_dists[0],
            &groupings[p, 0],
            &offsets[0],
            &order_buf[p, 0],
            &heads_buf[p, 0],
            n,
            num_groups,
        )
