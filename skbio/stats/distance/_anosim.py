# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from __future__ import annotations

from functools import partial
from typing import Any, TYPE_CHECKING

import array_api_compat as _aac
import numpy as np
from scipy.stats import rankdata

from ._base import (
    DistanceMatrix,
    _build_results,
    _preprocess_input,
    _preprocess_input_sng,
    _run_monte_carlo_stats,
    _vec_to_shape,
)
from skbio.util._array import ingest_array
from skbio.util._decorator import array_api_doc, params_aliased

if TYPE_CHECKING:  # pragma: no cover
    from collections.abc import Sequence
    from numpy.typing import ArrayLike, NDArray
    import pandas as pd
    from skbio.util._typing import SeedLike


@params_aliased([("distmat", "distance_matrix", "0.7.0", False)])
@array_api_doc(backends=["numpy", "jax", "torch", "cupy"])
def anosim(
    distmat: DistanceMatrix,
    grouping: pd.DataFrame | ArrayLike,
    column: str | None = None,
    permutations: int = 999,
    seed: SeedLike | None = None,
) -> pd.Series:
    r"""Test for significant differences between groups using ANOSIM.

    Analysis of Similarities (ANOSIM) is a non-parametric method that tests
    whether two or more groups of objects (e.g., samples) are significantly
    different based on a categorical factor. The ranks of the distances in the
    distance matrix are used to calculate an R statistic, which ranges between
    -1 (anti-grouping) to +1 (strong grouping), with an R value of 0 indicating
    random grouping.

    Statistical significance is assessed via a permutation test. The assignment
    of objects to groups (`grouping`) is randomly permuted a number of times
    (controlled via `permutations`). An R statistic is computed for each
    permutation and the p-value is the proportion of permuted R statistics that
    are equal to or greater than the original (unpermuted) R statistic.

    Parameters
    ----------
    distmat : DistanceMatrix
        Distance matrix containing distances between objects (e.g., distances
        between samples of microbial communities).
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
    permutations : int, optional
        Number of permutations to use when assessing statistical
        significance. Must be greater than or equal to zero. If zero,
        statistical significance calculations will be skipped and the p-value
        will be ``np.nan``.
    seed : int, Generator or RandomState, optional
        A user-provided random seed or random generator instance. See
        :func:`details <skbio.util.get_rng>`.

        .. versionadded:: 0.6.3

    Returns
    -------
    pandas.Series
        Results of the statistical test, including ``test statistic`` and
        ``p-value``.

    See Also
    --------
    permanova

    Notes
    -----
    See [1]_ for the original method reference. The general algorithm and
    interface are similar to ``vegan::anosim``, available in R's vegan package
    [2]_.

    The p-value will be ``np.nan`` if `permutations` is zero.

    References
    ----------
    .. [1] Clarke, KR. "Non-parametric multivariate analyses of changes in
       community structure." Australian journal of ecology 18.1 (1993):
       117-143.

    .. [2] http://cran.r-project.org/web/packages/vegan/index.html

    Examples
    --------
    Load a 4x4 distance matrix and grouping vector denoting 2 groups of
    objects:

    >>> from skbio import DistanceMatrix
    >>> dm = DistanceMatrix([[0, 1, 1, 4],
    ...                      [1, 0, 3, 2],
    ...                      [1, 3, 0, 3],
    ...                      [4, 2, 3, 0]],
    ...                     ['s1', 's2', 's3', 's4'])
    >>> grouping = ['Group1', 'Group1', 'Group2', 'Group2']

    Run ANOSIM using 99 permutations to calculate the p-value. The seed is to
    make the output deterministic. You may skip it if that's not necessary.

    >>> from skbio.stats.distance import anosim
    >>> anosim(dm, grouping, permutations=99, seed=42)
    method name               ANOSIM
    test statistic name            R
    sample size                    4
    number of groups               2
    test statistic              0.25
    p-value                     0.66
    number of permutations        99
    Name: ANOSIM results, dtype: object

    The return value is a ``pandas.Series`` object containing the results of
    the statistical test.

    To suppress calculation of the p-value and only obtain the R statistic,
    specify zero permutations:

    >>> anosim(dm, grouping, permutations=0)
    method name               ANOSIM
    test statistic name            R
    sample size                    4
    number of groups               2
    test statistic              0.25
    p-value                      NaN
    number of permutations         0
    Name: ANOSIM results, dtype: object

    You can also provide a ``pandas.DataFrame`` and a column denoting the
    grouping instead of a grouping vector. The following ``DataFrame``'s
    ``Group`` column specifies the same grouping as the vector we used in the
    previous examples:

    >>> # make output deterministic; not necessary for normal use
    >>> import pandas as pd
    >>> df = pd.DataFrame.from_dict(
    ...     {'Group': {'s2': 'Group1', 's3': 'Group2', 's4': 'Group2',
    ...                's5': 'Group3', 's1': 'Group1'}})
    >>> anosim(dm, df, column='Group', permutations=99, seed=42)
    method name               ANOSIM
    test statistic name            R
    sample size                    4
    number of groups               2
    test statistic              0.25
    p-value                     0.66
    number of permutations        99
    Name: ANOSIM results, dtype: object

    The results match the first example above.

    Note that when providing a ``DataFrame``, the ordering of rows and/or
    columns does not affect the grouping vector that is extracted. The
    ``DataFrame`` must be indexed by the distance matrix IDs (i.e., the row
    labels must be distance matrix IDs).

    If IDs (rows) are present in the ``DataFrame`` but not in the distance
    matrix, they are ignored. The previous example's ``s5`` ID illustrates this
    behavior: note that even though the ``DataFrame`` had 5 objects, only 4
    were used in the test (see the "Sample size" row in the results above to
    confirm this). Thus, the ``DataFrame`` can be a superset of the distance
    matrix IDs. Note that the reverse is not true: IDs in the distance matrix
    *must* be present in the ``DataFrame`` or an error will be raised.

    """
    if not isinstance(distmat, DistanceMatrix):
        raise TypeError("Input must be a DistanceMatrix.")

    if not _aac.is_numpy_array(distmat.data):
        return _anosim_array_api(distmat, grouping, column, permutations, seed)

    sample_size, num_groups, grouping, tri_idxs, distances = _preprocess_input(
        distmat, grouping, column
    )

    divisor = sample_size * ((sample_size - 1) / 4)
    ranked_dists = rankdata(distances, method="average")

    test_stat_function = partial(_compute_r_stat, tri_idxs, ranked_dists, divisor)
    stat, p_value = _run_monte_carlo_stats(
        test_stat_function, grouping, permutations, seed
    )

    return _build_results(
        "ANOSIM", "R", sample_size, num_groups, stat, p_value, permutations
    )


def _compute_r_stat(
    tri_idxs: tuple[NDArray[np.int_], NDArray[np.int_]],
    ranked_dists: NDArray[np.float64],
    divisor: float,
    grouping: NDArray[np.number],
) -> np.floating[Any]:
    """Compute ANOSIM R statistic (between -1 and +1)."""
    # Create a matrix where True means that the two objects are in the same
    # group. This ufunc requires that grouping is a numeric vector (e.g., it
    # won't work with a grouping vector of strings).
    grouping_matrix = np.equal.outer(grouping, grouping)

    # Extract upper triangle from the grouping matrix. It is important to
    # extract the values in the same order that the distances are extracted
    # from the distance matrix (see ranked_dists). Extracting the upper
    # triangle (excluding the diagonal) preserves this order.
    grouping_tri = grouping_matrix[tri_idxs]

    # within
    r_W = np.mean(ranked_dists[grouping_tri])

    # between
    r_B = np.mean(ranked_dists[np.invert(grouping_tri)])

    return (r_B - r_W) / divisor


def _upper_tri_xp(xp, n, device=None):
    """Upper-triangular (k=1) index pair ``(iu0, iu1)`` in ``xp``."""
    idx = xp.arange(n, device=device)
    ones = xp.ones(n, dtype=idx.dtype, device=device)
    ii = idx[:, None] * ones[None, :]
    jj = ones[:, None] * idx[None, :]
    mask = idx[:, None] < idx[None, :]
    return xp.astype(ii[mask], idx.dtype), xp.astype(jj[mask], idx.dtype)


def _xp_rank_average(xp, a):
    """Average-tie ranks, matching ``scipy.stats.rankdata`` (method='average')."""
    n = a.shape[0]
    dev = getattr(a, "device", None)
    sorter = xp.argsort(a, stable=True)
    inv = xp.argsort(sorter)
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


def _anosim_array_api(
    distmat: DistanceMatrix | ArrayLike,
    grouping: pd.DataFrame | ArrayLike,
    column: str | None = None,
    permutations: int = 999,
    seed: SeedLike | None = None,
    ids: Sequence[str] | None = None,
) -> pd.Series:
    """ANOSIM on an array-API (e.g. GPU-resident) distance matrix.

    Mirrors the DistanceMatrix path but ranks distances and computes the R
    statistic with the ``xp`` namespace so the distance matrix stays on its
    device. ``ids`` align a DataFrame/Series grouping to the matrix rows.
    Permutations reuse the shared Monte-Carlo driver so the p-value matches
    the NumPy path exactly.
    """
    if isinstance(distmat, DistanceMatrix):
        ids = distmat.ids
        sample_size = distmat.shape[0]
        xp, distances = ingest_array(distmat.condensed_form())
    else:
        xp, dm = ingest_array(distmat)
        if dm.ndim == 2:
            sample_size = dm.shape[0]
            iu0, iu1 = _upper_tri_xp(
                xp, sample_size, device=getattr(dm, "device", None)
            )
            distances = dm[iu0, iu1]
        else:
            sample_size = _vec_to_shape(dm)
            distances = dm

    num_groups, grouping = _preprocess_input_sng(ids, sample_size, grouping, column)

    dev = getattr(distances, "device", None)
    iu0, iu1 = _upper_tri_xp(xp, sample_size, device=dev)
    ranked_dists = _xp_rank_average(xp, distances)
    total_rank_sum = xp.sum(ranked_dists)
    num_pairs = float(ranked_dists.shape[0])
    divisor = sample_size * ((sample_size - 1) / 4)

    def _test_stat(grp):
        grp = xp.asarray(grp, device=dev)
        w_mask = xp.astype(grp[iu0] == grp[iu1], xp.float64)
        n_W = xp.sum(w_mask)
        sum_W = xp.sum(ranked_dists * w_mask)
        r_W = sum_W / n_W
        r_B = (total_rank_sum - sum_W) / (num_pairs - n_W)
        return float((r_B - r_W) / divisor)

    stat, p_value = _run_monte_carlo_stats(_test_stat, grouping, permutations, seed)
    return _build_results(
        "ANOSIM", "R", sample_size, num_groups, stat, p_value, permutations
    )
