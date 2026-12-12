# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from scipy.stats import rankdata

from ._base import DistanceMatrix, _build_results, _preprocess_input_sng
from ._cutils import anosim_sW_condensed_cy
from skbio.util import get_rng
from skbio.util._decorator import params_aliased

if TYPE_CHECKING:  # pragma: no cover
    from numpy.typing import ArrayLike
    import pandas as pd
    from skbio.util._typing import SeedLike


@params_aliased([("distmat", "distance_matrix", "0.7.0", False)])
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

    This function uses parallel computation for improved performance. See the
    :ref:`parallelization guide <parallelization>` for information on
    controlling the number of threads used.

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

    sample_size = distmat.shape[0]
    num_groups, grouping = _preprocess_input_sng(
        distmat.ids, sample_size, grouping, column
    )

    if permutations < 0:
        raise ValueError(
            "Number of permutations must be greater than or equal to zero."
        )
    rng = get_rng(seed)

    counts = np.bincount(grouping)
    n_pairs = sample_size * (sample_size - 1) // 2
    n_W = int((counts * (counts - 1) // 2).sum())
    n_B = n_pairs - n_W

    offsets = np.zeros(num_groups + 1, dtype=np.int32)
    np.cumsum(counts, dtype=np.int32, out=offsets[1:])

    # Center ranks around (n_pairs + 1) / 2 so R = -2 * out_cW / (n_W * n_B).
    ranked_dists = rankdata(
        np.asarray(distmat.condensed_form(), dtype=np.float64), method="average"
    )
    ranked_dists -= 0.5 * (n_pairs + 1)

    codes = np.ascontiguousarray(grouping, dtype=np.int32)
    n_total = permutations + 1
    width = min(n_total, 256, max(16, 1_048_576 // sample_size))

    buf = np.empty((width, sample_size), dtype=np.int32)
    order_buf = np.empty((width, sample_size), dtype=np.int32)
    heads_buf = np.empty((width, max(num_groups, 16)), dtype=np.int32)
    out_cW = np.empty(n_total, dtype=np.float64)

    buf[0] = codes
    for start in range(0, n_total, width):
        end = min(start + width, n_total)
        batch_len = end - start
        for idx in range(1 if start == 0 else 0, batch_len):
            buf[idx] = rng.permutation(codes)

        parallel = batch_len >= 16 and batch_len * n_W >= 250_000
        anosim_sW_condensed_cy(
            ranked_dists,
            buf[:batch_len],
            offsets,
            order_buf,
            heads_buf,
            out_cW[start:end],
            parallel,
        )

    stat = np.float64((-2.0 * out_cW[0]) / (n_W * n_B) + 0.0)
    p_value = (
        np.float64(((out_cW[1:] <= out_cW[0]).sum() + 1) / n_total)
        if permutations
        else np.nan
    )

    return _build_results(
        "ANOSIM", "R", sample_size, num_groups, stat, p_value, permutations
    )
