# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import functools

import numpy as np

from skbio.util._decorator import params_aliased
from ._base import _validate_alpha


def _validate_method(func):
    """Reject an unknown `method` before `_validate_alpha` can return early."""

    @functools.wraps(func)
    def wrapper(counts, method="rectangles"):
        if method not in ("rectangles", "trapezoids"):
            raise ValueError(
                "Method '%s' not implemented. Available methods: "
                "'rectangles', 'trapezoids'." % method
            )
        return func(counts, method)

    return wrapper


@params_aliased([("counts", "data", "0.7.5", True)])
@_validate_method
@_validate_alpha(empty=np.nan)
def gini_index(counts, method="rectangles"):
    r"""Calculate the Gini index.

    The Gini index is defined as:

    .. math::

       G=\frac{A}{A+B}

    where :math:`A` is the area between :math:`y=x` and the Lorenz curve and
    :math:`B` is the area under the Lorenz curve. Simplifies to :math:`1-2B`
    since :math:`A+B=0.5`.

    Parameters
    ----------
    counts : 1-D array_like
        Vector of counts, abundances, proportions, etc. All entries must be
        non-negative.
    method : {'rectangles', 'trapezoids'}
        Method for calculating the area under the Lorenz curve. If
        ``'rectangles'``, connects the Lorenz curve points by lines parallel to
        the x axis. This is the correct method (in our opinion) though
        ``'trapezoids'`` might be desirable in some circumstances. If
        ``'trapezoids'``, connects the Lorenz curve points by linear segments
        between them. Basically assumes that the given sampling is accurate and
        that more features of given data would fall on linear gradients between
        the values of this data.

    Returns
    -------
    float
        Gini index. ``NaN`` if the community is empty (no taxa, or all counts
        are zero), consistent with the other alpha diversity metrics.

    Raises
    ------
    ValueError
        If ``method`` isn't one of the supported methods for calculating the
        area under the curve.

    .. versionchanged:: 0.7.5
        Zero counts are now dropped before calculation, consistent with other
        alpha diversity metrics.

    Notes
    -----
    The Gini index was introduced in [1]_. The formula for
    ``method='rectangles'`` is:

    .. math::

       dx\sum_{i=1}^n h_i

    The formula for ``method='trapezoids'`` is:

    .. math::

       dx(\frac{h_0+h_n}{2}+\sum_{i=1}^{n-1} h_i)

    References
    ----------
    .. [1] Gini, C. (1912). "Variability and Mutability", C. Cuppini, Bologna,
       156 pages. Reprinted in Memorie di metodologica statistica (Ed. Pizetti
       E, Salvemini, T). Rome: Libreria Eredi Virgilio Veschi (1955).

    """
    lorenz_points = _lorenz_curve(counts)
    B = _lorenz_curve_integrator(lorenz_points, method)
    return max(0.0, 1 - 2 * B)


def _lorenz_curve(data):
    """Calculate the Lorenz curve for input data.

    Notes
    -----
    Formula available on wikipedia.

    """
    sorted_data = np.sort(data)
    Sn = sorted_data.sum()
    n = sorted_data.shape[0]
    return np.arange(1, n + 1) / n, sorted_data.cumsum() / Sn


def _lorenz_curve_integrator(lc_pts, method):
    """Calculate the area under a Lorenz curve.

    Notes
    -----
    Could be utilized for integrating other simple, non-pathological
    "functions" where width of the trapezoids is constant.

    """
    x, y = lc_pts

    # each point differs by 1/n
    dx = 1 / x.shape[0]

    if method == "trapezoids":
        # 0 percent of the population has zero percent of the goods
        h_0 = 0.0
        h_n = y[-1]
        # the 0th entry is at x=1/n
        sum_hs = y[:-1].sum()
        return dx * ((h_0 + h_n) / 2 + sum_hs)
    elif method == "rectangles":
        return dx * y.sum()
    else:
        raise ValueError(
            "Method '%s' not implemented. Available methods: "
            "'rectangles', 'trapezoids'." % method
        )
