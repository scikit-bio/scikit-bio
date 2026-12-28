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

    .. versionadded:: 0.7.5

    This abundance-based version of the Jaccard distance accounts for shared taxa that
    were missed during sampling. It is defined as:

    .. math::

       d = 1 - \frac{UV}{U + V - UV}

    where :math:`U` and :math:`V` are the estimated proportions of individuals in the
    two communities that belong to shared taxa. For samples :math:`X` and :math:`Y`
    with :math:`n` and :math:`m` individuals, :math:`U` is calculated over the observed
    shared taxa as:

    .. math::

       U = \frac{1}{n} \left(\sum_i X_i +
       \frac{m - 1}{m} \frac{F_1}{2 F_2} \sum_{Y_i = 1} X_i\right)

    where :math:`F_1` and :math:`F_2` are the numbers of shared taxa observed once and
    twice in :math:`Y`. :math:`V` is calculated likewise, with the samples swapped.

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
    The metric was originally described in [1]_ as a similarity index. As suggested
    there, :math:`F_2` is replaced by 1 if it is 0, and :math:`U` and :math:`V` cannot
    exceed 1.

    The input should be raw counts, since the correction relies on taxa observed once
    or twice.

    References
    ----------
    .. [1] Chao, A., Chazdon, R. L., Colwell, R. K., & Shen, T. J. (2005). A new
       statistical approach for assessing similarity of species composition with
       incidence and abundance data. Ecology Letters, 8(2), 148-159.

    """
    counts = _validate_counts_matrix([u_counts, v_counts])
    return _chao_pdist(counts, "chao_jaccard")[0, 1]


def chao_sorensen(u_counts, v_counts):
    r"""Calculate Chao's abundance-based Sørensen distance.

    .. versionadded:: 0.7.5

    It is defined as :math:`d = 1 - 2UV / (U + V)`. See :func:`chao_jaccard` for the
    definitions of :math:`U` and :math:`V`, notes and reference.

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
