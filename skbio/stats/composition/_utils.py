# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import inspect

import numpy as np
import pandas as pd


def _check_metadata(metadata, matrix, samples=None):
    """Format metadata for differential abundance analysis.

    Parameters
    ----------
    metadata : dataframe_like
        Metadata table.
    matrix : ndarray of shape (n_samples, n_features)
        Data matrix.
    samples : array_like of shape (n_samples,), optional
        Sample IDs.

    Returns
    -------
    pd.DataFrame
        Validated metadata table.

    Notes
    -----
    This function resembles `_check_grouping`.

    """
    if not isinstance(metadata, pd.DataFrame):
        try:
            metadata = pd.DataFrame(metadata)
        except Exception:
            raise TypeError(
                "Metadata must be a pandas DataFrame, or a data structure that can be "
                "converted into a pandas DataFrame, such as a NumPy structured or rec "
                "array, or a dictionary."
            )

    # match lengths
    if samples is None or isinstance(metadata.index, pd.RangeIndex):
        if matrix.shape[0] != metadata.shape[0]:
            raise ValueError("Sample counts in table and metadata are not consistent.")

    # match sample IDs
    else:
        if not metadata.index.equals(pd.Index(samples)):
            try:
                metadata = metadata.loc[samples]
            except KeyError:
                raise ValueError(
                    "Metadata contains sample IDs that are absent in the table."
                )

    if metadata.isnull().values.any():
        raise ValueError("Cannot handle missing values in metadata.")

    return metadata


def _check_sig_test(test, n_groups=None):
    """Validate significance test.

    Parameters
    ----------
    test : str or callable
        Statistical testing function or its name.
    n_groups : int, optional
        Number of sample groups.

    Returns
    -------
    callable
        Statistical testing function.

    """
    if isinstance(test, str):
        import scipy.stats

        try:
            func = getattr(scipy.stats, test)
        except AttributeError:
            raise ValueError(f'Function "{test}" does not exist under scipy.stats.')
    else:
        if not callable(test):
            raise TypeError("`sig_test` must be a function or a string.")
        func = test
        test = test.__name__

    if n_groups is not None:
        sig = inspect.signature(func)
        param = next(iter(sig.parameters.values()))

        is_multi = param.kind is inspect.Parameter.VAR_POSITIONAL
        if n_groups > 2 and not is_multi:
            raise ValueError(
                f'"{test}" is a two-way statistical test whereas {n_groups} sample '
                "groups were provided."
            )

    return func


# Canonical names of the supported multiple testing correction methods. The code only
# handles these names; every other accepted name is an alias.
_METHODS = frozenset({
    "bonf", "holm", "sidak", "holm-sidak", "hochberg", "hommel", "bh", "by",
    "fdr_tsbh", "fdr_tsbky", "fdr_gbs", "lfdr",
})  # fmt: skip

# Other accepted names of the methods, which are matched case-insensitively: longer
# names, and the aliases of statsmodels' `multipletests`.
_ALIASES = {
    "bonferroni": "bonf", "b": "bonf",
    "holm-bonferroni": "holm", "h": "holm",
    "s": "sidak",
    "hs": "holm-sidak",
    "simes-hochberg": "hochberg", "sh": "hochberg",
    "ho": "hommel",
    "benjamini-hochberg": "bh", "fdr_bh": "bh", "fdr_i": "bh", "fdr_p": "bh",
    "fdri": "bh", "fdrp": "bh",
    "benjamini-yekutieli": "by", "fdr_by": "by", "fdr_n": "by", "fdr_c": "by",
    "fdrn": "by", "fdrcorr": "by",
    "fdr_2sbh": "fdr_tsbh", "fdr_2sbky": "fdr_tsbky", "fdr_twostage": "fdr_tsbky",
}  # fmt: skip

# Methods that require an integer number of tests (`n_tests`). Hommel's procedure
# pads the family with unobserved p-values of one. The adaptive procedures (two-stage
# and GBS) estimate the number of true null hypotheses from how many of the given
# number of hypotheses are rejected, for which no error-control guarantee is
# established when that number is fractional. The other methods only evaluate
# thresholds that grow with the number of tests, so any real number at least as large
# as the true one is conservative.
_INTEGER_N_TESTS = frozenset({"hommel", "fdr_tsbh", "fdr_tsbky", "fdr_gbs", "lfdr"})


# Methods that control the family wise error rate (FWER), as opposed to the false
# discovery rate. Some do so under assumptions on the dependence of the p-values.
_FWER_METHODS = frozenset({
    "bonf", "holm", "sidak", "holm-sidak", "hochberg", "hommel",
})  # fmt: skip


def _method_key(method):
    """Canonical name of a multiple testing correction method.

    A name that is not supported is returned in lower case, as it is not in `_METHODS`.
    """
    key = method.lower()
    return _ALIASES.get(key, key)


def _is_fwer_method(method):
    """Whether a correction method controls the family wise error rate."""
    return isinstance(method, str) and _method_key(method) in _FWER_METHODS


def _accepts_fractional_n_tests(method):
    """Whether a correction method accepts a non-integer number of tests."""
    return method is None or _method_key(method) not in _INTEGER_N_TESTS


def _hommel(sp, total):
    r"""Calculate Hommel adjusted p-values from sorted p-values, in O(n log n) time.

    Parameters
    ----------
    sp : ndarray of float of shape (n,)
        Observed p-values in ascending order.
    total : int
        Number of tests, at least `n`. The ``total - n`` unobserved tests have a
        p-value of one, as in R's `p.adjust`.

    Returns
    -------
    ndarray of float of shape (n,)
        Adjusted p-values of the observed tests.

    Notes
    -----
    Hommel's procedure [1]_ is an exact shortcut of closed testing with the Simes
    test, and its adjusted p-values [2]_ can be calculated in four steps [3]_. Let
    :math:`p_1 \le \dots \le p_N` be the p-values of all :math:`N` = `total` tests.

    1. For :math:`m = 1, \dots, N`, the Simes p-value of the :math:`m` largest
       p-values, capped at one, is
       :math:`a^*_m = \min(1, m \min_{k > N - m} p_k / (k - (N - m)))`.
    2. :math:`a_m = \max_{j \ge m} a^*_j`, the suffix maxima, which are
       non-increasing, and :math:`a_{N + 1} = 0`.
    3. :math:`t_i = \max \{j \le N + 1: (j - 1) p_i \le a_j\}`.
    4. The adjusted p-value of :math:`p_i` is :math:`\min(t_i p_i, a_{t_i})`.

    The minimum in step 1 is the smallest slope from the point :math:`(N - m, 0)` to
    the points :math:`(k, p_k)` on its right, which is reached at a vertex of the
    lower convex hull of all points. The vertex moves left as :math:`m` increases,
    so a single pass of a pointer over the hull, built in one pass over the sorted
    p-values, finds the minima for all :math:`m` in linear time. Steps 2 to 4 are
    vectorized; :math:`t_i` is found by binary search, as the condition in step 3
    holds for a prefix of :math:`j`. R's `p.adjust` and statsmodels instead
    evaluate step 1 for each :math:`m` separately, which takes quadratic time.

    The unobserved tests lie at :math:`(k, 1)` for :math:`n < k \le N`, of which
    only :math:`(N, 1)` can be nearest to a point on the x-axis. For
    :math:`m \le N - n`, step 1 gives :math:`a^*_m = 1` and the :math:`a_j` of those
    :math:`m` are one. Therefore only :math:`n` values are calculated, and no array
    of size `total` is created, regardless of the number of unobserved tests.

    References
    ----------
    .. [1] Hommel, G. (1988). A stagewise rejective multiple test procedure based on
       a modified Bonferroni test. Biometrika, 75(2), 383-386.
    .. [2] Wright, S. P. (1992). Adjusted P-values for simultaneous inference.
       Biometrics, 48(4), 1005-1013.
    .. [3] Meijer, R. J., Krebs, T. J. P., & Goeman, J. J. (2019). Hommel's
       procedure in linear time. Biometrical Journal, 61(1), 73-82.

    """
    n = sp.size
    if total < 2:  # a single test needs no adjustment
        return sp.copy()
    pad = total - n

    # Points (k, p_k). The unobserved tests are represented by (total, 1).
    xs = list(range(1, n + 1))
    ys = sp.tolist()
    if pad:
        xs.append(total)
        ys.append(1.0)

    # Lower convex hull of the points (Andrew's monotone chain)
    hx, hy = [], []
    for x, y in zip(xs, ys):
        while len(hx) > 1 and (hx[-1] - hx[-2]) * (y - hy[-2]) <= (hy[-1] - hy[-2]) * (
            x - hx[-2]
        ):
            hx.pop()
            hy.pop()
        hx.append(x)
        hy.append(y)

    # Step 1, for the m = pad + 1, ..., total whose Simes p-value is not trivially
    # one, i.e., s = total - m = n - 1, ..., 0. Slopes from (s, 0) are compared by
    # cross-multiplication to avoid division.
    a_star = np.empty(n)
    j = len(hx) - 1
    for s in range(n - 1, -1, -1):
        while (
            j > 0
            and hx[j - 1] > s
            and hy[j - 1] * (hx[j] - s) <= hy[j] * (hx[j - 1] - s)
        ):
            j -= 1
        a_star[n - s - 1] = (total - s) * hy[j] / (hx[j] - s)
    np.minimum(a_star, 1.0, out=a_star)

    # Step 2. a[u - 1] is a_j for j = pad + u; a_j is one for j <= pad. For the Simes
    # test a* is already non-increasing (adding a smaller p-value to a set cannot
    # raise its Simes p-value), so the suffix maxima only remove rounding noise,
    # which keeps the binary search below valid.
    a = np.maximum.accumulate(a_star[::-1])[::-1]

    # Step 3. (j - 1) p_i <= a_j  <=>  p_i <= g_j := a_j / (j - 1), and g_j is
    # non-increasing in j. At j = 1 the condition always holds.
    j_minus_1 = np.arange(pad, pad + n)
    g = np.divide(a, j_minus_1, out=np.full(n, np.inf), where=j_minus_1 > 0)
    count = np.searchsorted(-g, -sp, side="right")  # j > pad satisfying it
    t = pad + count

    # Step 4. t = pad if no j > pad satisfies the condition, where a_j is one.
    a_t = np.where(count > 0, a[np.maximum(count, 1) - 1], 1.0)
    return np.minimum(np.minimum(t * sp, a_t), 1.0)


def _bonferroni(pval, total, out=None):
    """Calculate Bonferroni adjusted p-values elementwise.

    Parameters
    ----------
    pval : ndarray of float
        P-values. NaN stays NaN.
    total : float64 or ndarray of float64
        Number of tests of each family, broadcasting against `pval`.
    out : ndarray of float, optional
        Work space and result, of the shape of `pval` and a precision of at least
        float64. Can be `pval` itself. If None, a new array is created.

    Returns
    -------
    ndarray of float
        Adjusted p-values, of a precision of at least float64. This is `out` if given.

    Notes
    -----
    The product is calculated and capped at one in at least float64, and only then
    stored in a lower-precision output, if any: for p-values of low precision, such as
    float16, the uncapped product can overflow it.

    """
    if out is None:
        out = np.empty(pval.shape, dtype=np.promote_types(pval.dtype, np.float64))
    np.multiply(pval, total, out=out)
    np.minimum(out, 1, out=out)
    return out


def _sidak(pval, total, out=None):
    """Calculate Sidak adjusted p-values elementwise, as ``1 - (1 - p) ^ m``.

    It is computed stably for small p-values. The parameters and the result are as in
    :func:`_bonferroni`. The logarithm is calculated in the precision of `pval`, and
    the rest in at least float64.
    """
    dtype = np.promote_types(pval.dtype, np.float64)
    if out is None:
        out = np.empty(pval.shape, dtype=dtype)
    with np.errstate(divide="ignore"):  # p = 1 gives log1p(-1) = -inf
        if pval.dtype == dtype:
            np.negative(pval, out=out)
            np.log1p(out, out=out)
        else:
            out[...] = np.log1p(-pval)
    np.multiply(out, total, out=out)
    np.expm1(out, out=out)
    np.negative(out, out=out)
    return out


def _two_stage(sp, total, alpha, fact):
    """Calculate two-stage step-up adjusted p-values from sorted p-values.

    Parameters
    ----------
    sp : ndarray of float of shape (n,)
        Observed p-values in ascending order.
    total : int
        Number of tests, at least `n`. The unobserved tests have p-values of one.
    alpha : float
        FDR level.
    fact : float
        1 for the method of Benjamini and Hochberg [1]_, or 1 + `alpha` for that of
        Benjamini, Krieger and Yekutieli [2]_ (their Definition 6).

    Returns
    -------
    ndarray of float of shape (n,)
        Adjusted p-values, in the order of `sp`. They are specific to `alpha`.

    Notes
    -----
    Stage one runs the linear step-up (BH) procedure at level ``alpha / fact``, and
    its number of rejections r1 estimates the number of true null hypotheses as
    ``total - r1``. Stage two multiplies the BH adjusted p-values by
    ``(total - r1) / total``, unless every hypothesis is rejected, and by `fact`.

    References
    ----------
    .. [1] Benjamini, Y., & Hochberg, Y. (2000). On the adaptive control of the false
       discovery rate in multiple testing with independent statistics. Journal of
       Educational and Behavioral Statistics, 25(1), 60-83.
    .. [2] Benjamini, Y., Krieger, A. M., & Yekutieli, D. (2006). Adaptive linear
       step-up procedures that control the false discovery rate. Biometrika, 93(3),
       491-507.

    """
    n = sp.size
    adjusted = sp * (np.float64(total) / np.arange(1, n + 1))
    np.minimum.accumulate(adjusted[::-1], out=adjusted[::-1])
    np.minimum(adjusted, 1, out=adjusted)
    # Stage 1: BH at alpha / fact estimates the number of true nulls. Count
    # rejections from the raw p-values against the BH thresholds, as statsmodels
    # does: adjusted p-values are rounded (e.g., p * total can exceed alpha by one
    # ulp when p = alpha / total), which would miss a rejection exactly at the
    # threshold.
    passed = sp <= np.arange(1, n + 1) / total * (alpha / fact)
    r1 = passed.nonzero()[0][-1] + 1 if passed.any() else 0
    if r1 < total:
        adjusted *= (total - r1) / total
    adjusted *= fact
    np.minimum(adjusted, 1, out=adjusted)
    return adjusted


# Number of distinct p-values above which `_lfdr` prunes vertices in bulk. Below it, the
# few calls of NumPy cost more than the pooling they save.
_LFDR_PRUNE_MIN = 512


def _lfdr(sp, total):
    """Calculate local false discovery rates by the support line procedure.

    Parameters
    ----------
    sp : ndarray of float of shape (n,)
        Observed p-values in ascending order.
    total : int
        Number of tests, at least `n`. The unobserved tests have p-values of one.

    Returns
    -------
    ndarray of float of shape (n,)
        Estimated local false discovery rates, in the order of `sp`.

    Notes
    -----
    The density of the p-values is estimated by the Grenander estimator, which is the
    slope of the least concave majorant of their empirical distribution function [1]_.
    The local false discovery rate is ``min(1, 1 / slope)``, assuming that all tests are
    null (a proportion of true nulls of one), as in statsmodels' `multipletests`.

    The slope is computed by pooling adjacent violators on the distinct p-values: a
    block of ``c`` observations spanning a width ``w`` of the p-value axis has a slope
    of ``c / (total * w)``. With many distinct p-values, those that are not on the
    majorant are first dropped in bulk, which is several times faster. A p-value of
    zero has an infinite density, and a local false discovery rate of zero. (Statsmodels
    raises an error for it.) Tied p-values share a support point.

    The unobserved tests only enter through `total`. Adding them as p-values of one
    would pool them with the blocks before them into a slope of at most one, as the
    slopes average to one over the unit interval, and any block of slope above one
    ends before them. Capped at one, the local false discovery rates are the same.

    References
    ----------
    .. [1] Soloff, J. A., Xiang, D., & Fithian, W. (2024). The edge of discovery:
       Controlling the local false discovery rate at the margin. The Annals of
       Statistics, 52(2), 580-601.

    """
    n = sp.size
    if not n:
        return np.empty(0, dtype=np.float64)

    # Vertices (p-value, number of p-values up to it) of the empirical distribution
    # function: its distinct p-values, found in one pass as `sp` is sorted.
    ends = np.append(np.flatnonzero(sp[1:] != sp[:-1]), n - 1)
    x = np.concatenate(([0.0], sp[ends]))
    y = np.concatenate(([0], ends + 1)).astype(np.float64)

    # The slopes of the least concave majorant are those between the vertices that stay
    # on its upper hull. For many vertices, first drop in bulk those that cannot: a
    # vertex on or below the line between its neighbors. Every round removes a large
    # share of them for ordinary data, but one vertex at a time in the worst case (a
    # long, strictly concave run before a mass at one), so stop once it removes less
    # than a twentieth, and leave the rest to the sequential pooling below.
    while x.size > _LFDR_PRUNE_MIN:
        dy_l, dy_r = y[1:-1] - y[:-2], y[2:] - y[1:-1]
        dx_l, dx_r = x[1:-1] - x[:-2], x[2:] - x[1:-1]
        drop = dy_l * dx_r <= dy_r * dx_l  # left slope <= right slope
        k = np.count_nonzero(drop)
        if not k:
            break
        keep = np.ones(x.size, dtype=bool)
        keep[1:-1] = ~drop
        x, y = x[keep], y[keep]
        if k * 20 < x.size + k:
            break

    # Pool adjacent violators: blocks of (number of observations, width), whose slopes
    # must not increase. Compared by cross-multiplication, to allow a width of zero
    # (an infinite slope).
    cnt, wid = [], []
    for c, w in zip(np.diff(y).tolist(), np.diff(x).tolist()):
        while cnt and cnt[-1] * w <= c * wid[-1]:
            c += cnt.pop()
            w += wid.pop()
        cnt.append(c)
        wid.append(w)

    # local false discovery rate of each block, 1 / slope, repeated for its observations
    cnt = np.array(cnt, dtype=np.intp)
    block = np.minimum(total * np.array(wid) / cnt, 1.0)
    return np.repeat(block, cnt)


def _gbs(sp, total):
    """Calculate GBS adjusted p-values from sorted p-values, overwriting them.

    Parameters
    ----------
    sp : ndarray of float of shape (n,)
        Observed p-values in ascending order. They are overwritten, so a copy must be
        passed if they are needed afterwards.
    total : int
        Number of tests, at least `n`. The unobserved tests have p-values of one.

    Returns
    -------
    ndarray of float of shape (n,)
        Adjusted p-values, in the order of `sp`.

    Notes
    -----
    The adaptive step-down procedure of Gavrilov, Benjamini and Sarkar [1]_ rejects
    the ``i``-th smallest p-value if it is below ``i * alpha / (total + 1 - i * (1 -
    alpha))``, and all those before it. The adjusted p-value is the running maximum of
    the ``alpha`` that makes each threshold equal to its p-value,
    ``(total + 1 - i) / i * p / (1 - p)``, capped at one. It does not depend on the
    FDR level.

    References
    ----------
    .. [1] Gavrilov, Y., Benjamini, Y., & Sarkar, S. K. (2009). An adaptive step-down
       procedure with proven FDR control under independence. The Annals of
       Statistics, 37(2), 619-629.

    """
    n = sp.size
    # (total + 1 - i) / i * p / (1 - p) in place and in this order. Writing the first
    # factor as (total + 1) / i - 1 would lose precision for i close to the total, by
    # subtracting nearly equal numbers.
    i = np.arange(1, n + 1, dtype=float)
    adjusted = np.float64(total) + 1 - i
    adjusted /= i
    adjusted *= sp
    np.subtract(1, sp, out=sp)
    with np.errstate(divide="ignore"):  # p = 1 gives inf
        adjusted /= sp
    # Step-down: the running maximum is already non-decreasing
    np.maximum.accumulate(adjusted, out=adjusted)
    np.minimum(adjusted, 1, out=adjusted)
    return adjusted


def _adjust_pvalues(pval, method="bh", *, alpha=0.05, axis=0, n_tests=None, out=None):
    """Perform multiple testing correction of p-values.

    Parameters
    ----------
    pval : array_like of float
        Real p-values in [0, 1], optionally containing NaNs. A ValueError is raised
        for any value outside the range, including infinities.
    method : str or None, optional
        Method to correct p-values. Options are: Bonferroni ("bonf" or "bonferroni"),
        Holm-Bonferroni ("holm" or "holm-bonferroni"), Benjamini-Hochberg ("bh" or
        "benjamini-hochberg") (default), and Benjamini-Yekutieli ("by" or
        "benjamini-yekutieli"), Sidak ("sidak"), Holm-Sidak ("holm-sidak") and
        Hochberg ("simes-hochberg" or "hochberg"), Hommel ("hommel"), two-stage
        Benjamini-Hochberg ("fdr_tsbh"), two-stage Benjamini-Krieger-Yekutieli
        ("fdr_tsbky"), adaptive Gavrilov-Benjamini-Sarkar ("fdr_gbs") and the local
        false discovery rate by the support line procedure ("lfdr"). The
        method names and aliases of statsmodels' `multipletests` are also accepted.
        Case-insensitive. If None, no correction will be performed.
    alpha : float, optional
        FDR level in (0, 1), used by the two-stage methods ("fdr_tsbh" and
        "fdr_tsbky") to estimate the number of true null hypotheses, and ignored by
        all other methods. Default is 0.05. See Notes.
    axis : int or None, optional
        Axis along which correction will be performed. Each vector on this axis is
        considered as an independent family of p-values. Default is 0. If None, the
        entire array is treated as one family.
    n_tests : int or float, optional
        Effective number of hypotheses in each family, including unobserved tests.
        Must be finite and at least the non-NaN count of every family (otherwise a
        ValueError is raised), which is counted along `axis`, and does not include
        NaNs. Zero is therefore valid only if no family has a non-NaN p-value, in
        which case the result is all NaN. If None, use each family's non-NaN count.
        Integer sizes correspond to padding with p-values of one. A fractional size is
        a formal device for an inflated family size, as in the mixed directional FDR
        (mdFDR) correction of ANCOM-BC2: the formulas of the method are evaluated at
        that size, as R's `p.adjust` does for the methods it provides. It is supported
        by Bonferroni, Holm, Hochberg, Sidak, Holm-Sidak, Benjamini-Hochberg and
        Benjamini-Yekutieli, whose adjusted p-values never decrease as the size grows.
        Hommel's procedure, the two-stage methods and GBS require an integer number of
        tests, and raise a ValueError otherwise. Ignored when no correction is
        requested.
    out : ndarray of float, optional
        Location to store the result. Must have the same shape and data type as `pval`.
        Can be `pval` itself for in-place correction. If not provided, a new array will
        be allocated.

    Returns
    -------
    ndarray of float
        Corrected p-values, preserving the shape, floating data type and NaN values of
        the input. Returns `out` if supplied.

    Notes
    -----
    This function corrects p-values independently along an axis within an N-dimensional
    array. The expected use cases involve large feature-by-covariate matrices, in which
    p-values of each covariate are to be corrected independently.

    Bonferroni and Sidak are computed on the whole array at once. The other methods
    iterate over individual families of p-values, rather than sorting the whole array,
    which is memory inefficient. Certain calculations are
    performed prior to iteration for re-use. Overall, this function is more efficient
    than statsmodels' `multipletests`.

    The adjusted p-values of the two-stage methods depend on `alpha`: stage one
    rejects hypotheses at that FDR level, and the number of rejections scales the
    stage-two correction. They are valid only for deciding significance at the same
    level (reject if adjusted p-value <= `alpha`). Compare them to a different level,
    or reuse them after changing `alpha`, and the FDR guarantee is lost; recompute
    them instead. Pass the significance level that will be used to call results
    significant. The other methods give the same adjusted p-values for any `alpha`.

    NaN p-values are omitted from the calculation. This behavior matches R's `p.adjust`,
    whereas `multipletests` has inconsistent behavior in some methods. This is important
    because ill-conditioned features and covariates often produce non-estimable model
    parameters and p-values.

    A fractional `n_tests` does not mean that the error-control guarantee of a method
    holds for a fractional number of hypotheses. It is a conservative device for the
    methods listed above, because their adjusted p-values do not decrease with the
    size. For Hommel's procedure and the adaptive two-stage and GBS procedures, which
    estimate the number of true null hypotheses from the rejections among the
    given number of hypotheses, no such guarantee is established, so an integer is
    required.

    With explicit `n_tests`, the native methods account for unobserved tests
    without padding. BY uses H_floor(n) = digamma(floor(n) + 1) + Euler's
    constant, matching R while avoiding a rank array of length `n_tests`.
    Hommel treats unobserved tests as p-values of one, as R does, but does not
    create them. It takes O(n log n) time and O(n) memory per family, where n is
    the number of observed p-values, regardless of `n_tests`, whereas R's
    `p.adjust` and statsmodels take quadratic time and memory in the total number
    of tests (see `_hommel` for the algorithm and references).

    """
    # As a future optimization path, batch calculation may be more efficient than
    # per-family iteration. However, because the number of covariates is usually small
    # compared with the number of features, this optimization may not be necessary.

    # TODO: This function casts integer factors into float64 to prevent overflow when
    # the input has a low-precision floating dtype (e.g., float16). This approach is
    # safe with NumPy and CPU, but it needs revision when adopting GPU or Array API
    # backends.

    # TODO: array-like and array API adoption
    pval = np.asarray(pval)
    if not np.issubdtype(pval.dtype, np.floating):
        raise TypeError("`pval` must have a floating-point data type.")
    dtype = pval.dtype

    # TODO: There should be a generic helper validating provided `out`.
    if out is None:
        out = np.empty_like(pval, dtype=dtype)
    elif not isinstance(out, np.ndarray):
        raise TypeError("`out` must be a NumPy array.")
    elif out.shape != pval.shape or out.dtype != dtype:
        raise ValueError(
            f"`out` must have the shape {pval.shape} and data type {dtype} of "
            f"`pval`, not {out.shape} and {out.dtype}."
        )

    # No correction; just return input.
    if method is None:
        if out is not pval:
            out[...] = pval
        return out

    # Validate the declared family size. That it covers every family is checked
    # below, after the method is known, and before anything is written to `out`.
    if n_tests is not None and (
        isinstance(n_tests, bool)
        or not isinstance(n_tests, (int, float, np.integer, np.floating))
        or not np.isfinite(n_tests)
        or n_tests < 0
    ):
        raise ValueError(f"`n_tests` must be a finite, non-negative number, not "
                         f"{n_tests!r}.")  # fmt: skip

    # Empty input
    if not pval.size:
        return out

    # P-values must be in [0, 1] (NaN is allowed and ignored by fmin and fmax). Others,
    # including infinities, would give invalid logarithms or meaningless ratios.
    if np.fmin.reduce(pval, axis=None) < 0 or np.fmax.reduce(pval, axis=None) > 1:
        raise ValueError("`pval` must be in the range [0, 1] (or NaN).")

    size = pval.size if axis is None else pval.shape[axis]
    total = size if n_tests is None else n_tests

    # Resolve the method once, as a canonical name
    key = _method_key(method)
    if key not in _METHODS:
        raise ValueError(
            f"'{method}' is not an available multiple testing correction method."
        )
    if n_tests is not None and key in _INTEGER_N_TESTS:
        if n_tests != int(n_tests):
            raise ValueError(
                f"Fractional `n_tests` is not supported for method {method!r}, which "
                "requires an integer number of tests."
            )
        n_tests = int(n_tests)
    if n_tests is not None:
        # Every family must fit within `n_tests`. Families are counted by their
        # non-NaN p-values, which are the only ones tested. A family without any
        # needs no correction, so `n_tests` = 0 suits only when all are empty.
        largest = int(np.max(np.count_nonzero(~np.isnan(pval), axis=axis)))
        if n_tests < largest:
            raise ValueError(
                f"`n_tests` ({n_tests}) must be at least the number of non-NaN "
                f"p-values in every family, but the largest family has {largest}."
            )
        if largest == 0:  # nothing to correct (every p-value is NaN)
            if out is not pval:
                out[...] = pval
            return out
    if key in ("fdr_tsbh", "fdr_tsbky"):
        if (
            isinstance(alpha, bool)
            or not isinstance(alpha, (int, float, np.integer, np.floating))
            or not 0 < alpha < 1
        ):
            raise ValueError(
                f"`alpha` must be a number within 0 and 1 for method {method!r}, "
                f"not {alpha!r}."
            )
        alpha = float(alpha)
    if key == "holm":
        factors = total - np.arange(size, dtype=float)
    elif key in ("bh", "by"):
        rank = np.arange(1, size + 1, dtype=float)
        factors = rank / total
        if key == "by":
            if n_tests is None:
                harmonic = np.cumsum(1 / rank)
            else:
                from scipy.special import digamma

                harmonic = digamma(np.floor(n_tests) + 1) + np.euler_gamma

    if key in ("bonf", "sidak") and pval.dtype == out.dtype == np.promote_types(
        out.dtype, np.float64
    ):
        # These are elementwise once the size of each family is known: no sorting, and
        # no Python loop over families, which dominates the time when there are many
        # short ones. The whole array is processed at once only if `out` can serve as
        # the work space (precision of at least float64). Otherwise a work array of
        # the size of the matrix would be needed, so each family is done below.
        if n_tests is not None:
            sizes = np.float64(n_tests)
        elif np.isfinite(pval.sum()):  # a finite sum proves that there is no NaN
            sizes = np.float64(size)
        else:  # NaN p-values stay NaN, and are not counted
            nans = np.isnan(pval).sum(axis=axis, keepdims=True, dtype=np.float64)
            sizes = size - nans
        (_bonferroni if key == "bonf" else _sidak)(pval, sizes, out)
        return out

    # Determine p-value family axis
    if axis is None:
        slices = ((pval.ravel(), out.flat),)
    else:
        pval_ = np.moveaxis(pval, axis, -1)
        qval_ = np.moveaxis(out, axis, -1)
        slices = ((pval_[idx], qval_[idx]) for idx in np.ndindex(pval_.shape[:-1]))

    for col, dest in slices:
        # Mask NaN values
        valid = ~np.isnan(col)
        if missing := not valid.all():
            values = col[valid]  # Gather before clearing the output to allow out=pval.
            dest[:] = np.nan
            if not values.size:
                continue
            result = values
        else:
            values, result = col, dest

        # Per-method calculation, simple methods in place
        n = values.size
        total = n if n_tests is None else n_tests
        if key == "bonf":
            result[:] = _bonferroni(values, np.float64(total))
        elif key == "sidak":
            result[:] = _sidak(values, np.float64(total))
        elif key in ("holm-sidak", "hochberg"):
            order = np.argsort(values)
            scale = np.float64(total) - np.arange(n, dtype=float)
            if key == "holm-sidak":  # step-down
                with np.errstate(divide="ignore"):
                    adjusted = -np.expm1(scale * np.log1p(-values[order]))
                np.maximum.accumulate(adjusted, out=adjusted)
            else:  # step-up
                adjusted = values[order] * scale
                np.minimum.accumulate(adjusted[::-1], out=adjusted[::-1])
            np.minimum(adjusted, 1, out=adjusted)
            result[order] = adjusted
        elif key in ("holm", "bh", "by"):
            order = np.argsort(values)
            if key == "holm":
                scale = factors[-n:] if n_tests is None else factors[:n]
                adjusted = values[order] * scale
                np.maximum.accumulate(adjusted, out=adjusted)
                np.minimum(adjusted, 1, out=adjusted)
            else:
                scale = (
                    factors[:n] if n_tests is not None or n == size else rank[:n] / n
                )
                adjusted = values[order] / scale
                np.minimum.accumulate(adjusted[::-1], out=adjusted[::-1])
                if key == "by":
                    adjusted *= harmonic[n - 1] if n_tests is None else harmonic
                if key == "by" or n_tests is not None:
                    np.minimum(adjusted, 1, out=adjusted)
            result[order] = adjusted
        else:  # computed from the sorted p-values
            order = np.argsort(values)
            sp = values[order]  # a copy
            if key == "hommel":
                adjusted = _hommel(sp, total)
            elif key == "fdr_gbs":
                adjusted = _gbs(sp, total)  # overwrites `sp`
            elif key == "lfdr":
                adjusted = _lfdr(sp, total)
            elif key in ("fdr_tsbh", "fdr_tsbky"):  # depend on the FDR level `alpha`
                fact = 1.0 + alpha if key == "fdr_tsbky" else 1.0
                adjusted = _two_stage(sp, total, alpha, fact)
            else:  # a method of `_METHODS` that is not implemented above
                raise NotImplementedError(f"Method {key!r} is not implemented.")
            result[order] = adjusted

        if missing:
            dest[valid] = result
    return out


def _check_grouping(grouping, matrix, samples=None):
    """Format grouping for differential abundance analysis.

    Parameters
    ----------
    grouping : 1-D array_like
        Vector indicating the assignment of samples to groups. For example,
        these could be strings or integers denoting which group a sample
        belongs to.
    matrix : ndarray of shape (n_samples, n_features)
        Data matrix.
    samples : array_like of shape (n_samples,), optional
        Sample IDs.

    Returns
    -------
    groups : ndarray of (n_groups,)
        Class names.
    labels : ndarray of (n_samples,)
        Class indices by sample.

    Notes
    -----
    If `grouping` is indexed and `samples` is provided, `grouping` will be filtered and
    reordered to match `samples`. Otherwise, `grouping` and `matrix` must have the same
    length, with the assumption that samples are in the same order.

    """
    # match sample IDs
    if samples is not None and isinstance(grouping, pd.Series):
        try:
            grouping = grouping.loc[samples]
        except KeyError:
            raise ValueError(
                "`table` contains sample IDs that are absent in `grouping`."
            )
        else:
            grouping = grouping.to_numpy()

    # match lengths
    else:
        grouping = np.asarray(grouping)

        if grouping.ndim != 1:
            raise ValueError("`grouping` must be convertible to a 1-D vector.")

        if matrix.shape[0] != grouping.shape[0]:
            raise ValueError(
                "Sample counts in `table` and `grouping` are not consistent."
            )

    # The following code achieves what `pd.isnull` does with NumPy.
    null_errmsg = "Cannot handle missing values in `grouping`."
    if np.isdtype(grouping.dtype, "numeric"):
        if np.isnan(grouping).any():
            raise ValueError(null_errmsg)
    else:
        if (grouping != grouping).any() or np.equal(grouping, None).any():
            raise ValueError(null_errmsg)

    return np.unique(grouping, return_inverse=True)


def _check_trt_ref_groups(treatment, reference, groups, labels):
    """Extract treatment and reference group indices.

    Parameters
    ----------
    treatment : str, int or None
        Treatment group label.
    reference : str, int or None
        Reference group label.
    groups : ndarray of (n_groups,)
        Class names.
    labels : ndarray of (n_samples,)
        Class indices by sample.

    Returns
    -------
    trt_idx : ndarray of (n_samples_in_treatment,)
        Sample indices in the treatment group.
    ref_idx : ndarray of (n_samples_in_reference,)
        Sample indices in the reference group.

    Raises
    ------
    ValueError
        If treatment or reference group is not found.
    ValueError
        If treatment and reference groups are the same.
    ValueError
        If there are less than two groups.

    """
    if len(groups) < 2:
        raise ValueError("There must be at least two groups in grouping.")

    if treatment is not None:
        try:
            (trt_i,) = np.flatnonzero(groups == treatment)
        except ValueError:
            raise ValueError(f"Treatment group {treatment} is not found in grouping.")
    else:
        trt_i = 0
    trt_idx = np.flatnonzero(labels == trt_i)

    if reference is not None:
        try:
            (ref_i,) = np.flatnonzero(groups == reference)
        except ValueError:
            raise ValueError(f"Reference group {reference} is not found in grouping.")
        if trt_i == ref_i:
            raise ValueError("Treatment and reference groups must not be identical.")
        ref_idx = np.flatnonzero(labels == ref_i)
    else:
        ref_idx = np.flatnonzero(labels != trt_i)

    return trt_idx, ref_idx


def _build_dmatrix(formula, metadata, dtype=None):
    """Build a design matrix from sample metadata using Patsy.

    Metadata values are passed to Patsy unchanged. Therefore, Patsy infers whether
    factors are numerical or categorical from their existing data types and the
    formula specification.

    Parameters
    ----------
    formula : str or generic Formula object
        Formula defining the model.
    metadata : pd.DataFrame
        Sample metadata containing factors referenced in `formula`.
    dtype : dtype_like, optional
        Data type of the resulting design matrix. If omitted, use Patsy's
        default output data type.

    Returns
    -------
    patsy.DesignMatrix
        Design matrix generated from the formula and metadata.

    Notes
    -----
    TODO: patsy has been superseded by formulaic. Consider a replacement.

    """
    if dtype is None:
        from patsy import dmatrix

        return dmatrix(formula, metadata, eval_env=1, return_type="matrix")

    from patsy import build_design_matrices, incr_dbuilder

    def data_iter_maker():
        return iter([metadata])

    design_info = incr_dbuilder(formula, data_iter_maker, eval_env=1)
    return build_design_matrices(
        [design_info], metadata, return_type="matrix", dtype=dtype
    )[0]
