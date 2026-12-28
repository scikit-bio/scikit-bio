# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import numpy as np

from skbio.diversity._util import _validate_counts_matrix


def chao_jaccard(u_counts, v_counts):
    r"""Calculate Chao's abundance-based Jaccard distance.

    Parameters
    ----------
    u_counts, v_counts : array_like of shape (n_taxa,)
        Vectors of counts of taxa for two samples. Must be equal length.

    Returns
    -------
    float
        Chao-Jaccard distance between the two samples.

    See Also
    --------
    chao_sorensen

    Notes
    -----
    This metric accounts for shared taxa that were missed in one or both samples. It is
    one minus the similarity index introduced in [1]_:

    .. math::

       d = 1 - \frac{UV}{U + V - UV}

    where :math:`U` and :math:`V` are the estimated total relative abundances of the
    shared taxa in the two communities. For samples :math:`X` and :math:`Y` with
    :math:`n` and :math:`m` individuals, summing over the observed shared taxa:

    .. math::

       U = \sum_i \frac{X_i}{n} + \frac{m - 1}{m} \frac{f_{+1}}{2 f_{+2}}
       \sum_i \frac{X_i}{n} I(Y_i = 1)

    where :math:`f_{+1}` and :math:`f_{+2}` are the numbers of shared taxa observed
    exactly once and twice in :math:`Y`. If :math:`f_{+2} = 0`, it is replaced by 1. If
    :math:`U > 1`, it is replaced by 1. :math:`V` is calculated likewise with the two
    samples swapped.

    The input must be raw counts, because the correction relies on taxa observed once or
    twice. The distance is 1 if no taxon is shared, and 0 if both samples are empty.

    References
    ----------
    .. [1] Chao, A., Chazdon, R. L., Colwell, R. K., & Shen, T. J. (2005). A new
       statistical approach for assessing similarity of species composition with
       incidence and abundance data. Ecology Letters, 8(2), 148-159.

    Examples
    --------
    >>> from skbio.diversity.beta import chao_jaccard
    >>> u = [6, 1, 2, 1, 0, 8, 0, 2]
    >>> v = [5, 2, 1, 1, 30, 0, 1, 0]
    >>> print(round(chao_jaccard(u, v), 3))
    0.745

    """
    counts = _validate_counts_matrix([u_counts, v_counts])
    return _chao_pdist(counts, "chao_jaccard")[0, 1]


def chao_sorensen(u_counts, v_counts):
    r"""Calculate Chao's abundance-based Sørensen distance.

    Parameters
    ----------
    u_counts, v_counts : array_like of shape (n_taxa,)
        Vectors of counts of taxa for two samples. Must be equal length.

    Returns
    -------
    float
        Chao-Sørensen distance between the two samples.

    See Also
    --------
    chao_jaccard

    Notes
    -----
    This metric is defined as:

    .. math::

       d = 1 - \frac{2UV}{U + V}

    See :func:`chao_jaccard` for :math:`U` and :math:`V`, the requirement on the input,
    and the reference.

    """
    counts = _validate_counts_matrix([u_counts, v_counts])
    return _chao_pdist(counts, "chao_sorensen")[0, 1]


def _chao_pdist(counts, metric):
    """Calculate Chao distances between all pairs of samples (rows)."""
    counts = counts.astype(float)
    present = (counts > 0).astype(float)
    once, twice = (counts == 1).T, (counts == 2).T

    # Element (i, j): individuals in sample i that belong to taxa shared with sample j
    shared = counts @ present.T
    n = shared.diagonal()[:, None]
    empty = n == 0
    n = np.where(empty, 1, n)

    # Equations 7 and 8 of Chao et al. (2005)
    ratio = (present @ once) / (2 * np.maximum(present @ twice, 1))
    unseen = (n.T - 1) / n.T * ratio * (counts @ once)
    u = np.minimum((shared + unseen) / n, 1)
    u[empty & empty.T] = 1  # two empty samples are identical
    v = u.T

    # Equations 9 and 10
    if metric == "chao_jaccard":
        num, den = u * v, u + v - u * v
    else:
        num, den = 2 * u * v, u + v
    den[den == 0] = 1  # no shared taxa
    return 1 - num / den
