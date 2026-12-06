# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from numbers import Integral
from warnings import warn

import numpy as np
import pandas as pd

from scipy.linalg import eigh as scipy_eigh

from skbio._config import _resolve_engine
from skbio.util import get_rng
from skbio.stats.distance import DistanceMatrix
from skbio.table._tabular import _create_table, _create_table_1d
from ._ordination_results import OrdinationResults
from ._utils import center_distance_matrix as center_distance_matrix_np, scale
from skbio.binaries import (
    pcoa_fsvd_available as _skbb_pcoa_fsvd_available,
    pcoa_fsvd as _skbb_pcoa_fsvd,
)
from skbio.util._decorator import params_aliased, array_api_doc
from skbio.util._array import ingest_array, _to_numpy


# Double centering (Gower centering) of distance matrix for PCoA
# Transforms squared distances to centered inner product matrix via:
#   E_matrix: E = -D^2 / 2
#   F_matrix: Double-centers E by removing row/column/grand means
# This is required for eigendecomposition.
#
# Based on implementation by Igor Sfiligoi
def e_matrix(distance_matrix):
    return distance_matrix * distance_matrix / -2


def f_matrix(E_matrix):
    row_means = E_matrix.mean(axis=1, keepdims=True)
    col_means = E_matrix.mean(axis=0, keepdims=True)
    matrix_mean = E_matrix.mean()
    return E_matrix - row_means - col_means + matrix_mean


@array_api_doc(backends=["numpy", "jax", "torch", "cupy"])
def center_distance_matrix(distance_matrix, inplace=False, engine=None):
    """Center a distance matrix.

    Parameters
    ----------
    distance_matrix : 2D array_like
        Distance matrix.
    inplace : bool, optional
        Whether to center the given distance matrix in-place, which is more efficient
        in terms of memory and computation. Ignored for JAX and CuPy arrays (see
        Notes).
    engine : {'cython', 'numba', 'fast'}, optional
        Compute engine for centering NumPy arrays. Ignored for other array backends.
        If None (default), use the global ``compute_engine`` setting. 'fast' selects
        Cython. See :ref:`compute_engines` for details.

        .. versionadded:: 0.7.4

    Returns
    -------
    ndarray or array
        The centered distance matrix, of the same type and on the same device
        as the input.

    Notes
    -----
    For JAX arrays (immutable) and CuPy arrays (GPU), the ``inplace`` argument is
    accepted for API compatibility but ignored. The function always returns a centered
    array.

    """
    # For true NumPy arrays, use the Cython- or Numba-accelerated
    # implementation, which also supports in-place modification.
    if isinstance(distance_matrix, np.ndarray):
        return center_distance_matrix_np(
            distance_matrix, inplace=inplace, engine=engine
        )

    # For JAX/CuPy and other array-API backends, use the generic
    # double-centering path; `inplace` is ignored for these backends.
    xp, distance_matrix = ingest_array(distance_matrix)
    return f_matrix(e_matrix(distance_matrix))


# Compute partial eigendecomposition on host via SciPy LAPACK for JAX/CuPy.
# Transfers to NumPy (JAX doesn't support subset_by_index), computes, returns to device.
def _host_partial_eigh(matrix_any, subidx):
    xp, matrix_any = ingest_array(matrix_any)

    device = getattr(matrix_any, "device", None)

    mat_np = _to_numpy(matrix_any)
    if mat_np.dtype != np.float64:
        mat_np = mat_np.astype(np.float64, copy=False)
    mat_np = np.ascontiguousarray(mat_np)

    eigvals_np, eigvecs_np = scipy_eigh(mat_np, subset_by_index=subidx)

    if device is not None:
        return (
            xp.asarray(eigvals_np, device=device),
            xp.asarray(eigvecs_np, device=device),
        )
    return xp.asarray(eigvals_np), xp.asarray(eigvecs_np)


def _pcoa_signed(distmat, dimensions, warn_neg_eigval):
    """PCoA coordinates and signs, retaining the negative eigenvalue axes.

    Private to ordination: public ``pcoa`` returns Euclidean coordinates and
    zeros negative axes, while distance-based dispersion needs both subspaces.
    """
    n = distmat.shape[0]
    if not isinstance(dimensions, Integral) or dimensions < 0:
        raise ValueError("dimensions must be a non-negative integer for PERMDISP.")
    if dimensions == 0 and n > 10:
        warn(
            "EIGH: since no value for dimensions is specified, PCoA for all "
            "dimensions will be computed, which may result in long computation "
            "time if the original distance matrix is large.",
            RuntimeWarning,
        )
    if warn_neg_eigval and not 0 <= warn_neg_eigval <= 1:
        raise ValueError(
            "warn_neg_eigval must be Boolean or a floating-point number between 0 "
            "and 1."
        )

    centered = center_distance_matrix(distmat.data)
    xp, centered = ingest_array(centered)
    if 0 < dimensions < n:
        centered_np = np.ascontiguousarray(_to_numpy(centered), dtype=np.float64)
        min_eigval = float(
            scipy_eigh(centered_np, subset_by_index=[0, 0], eigvals_only=True)[0]
        )
        if min_eigval >= 0 or np.isclose(min_eigval, 0):
            eigvals, eigvecs = scipy_eigh(
                centered_np, subset_by_index=[n - dimensions, n - 1]
            )
        else:
            eigvals, eigvecs = xp.linalg.eigh(centered)
            eigvals = _to_numpy(eigvals)
            eigvecs = _to_numpy(eigvecs)
    else:
        eigvals, eigvecs = xp.linalg.eigh(centered)
        eigvals = _to_numpy(eigvals)
        eigvecs = _to_numpy(eigvecs)
    eigvals = np.where(np.isclose(eigvals, 0), 0.0, eigvals)
    order = np.argsort(eigvals)[::-1]
    eigvals, eigvecs = eigvals[order], eigvecs[:, order]
    if (
        warn_neg_eigval
        and eigvals[-1] < 0
        and (warn_neg_eigval is True or -eigvals[-1] > eigvals[0] * warn_neg_eigval)
    ):
        warn(
            "The result contains negative eigenvalues that are large in magnitude, "
            "which may suggest result inaccuracy. See PCoA Notes for details. "
            f"The negative-most eigenvalue is {eigvals[-1]} whereas the largest "
            f"positive one is {eigvals[0]}.",
            RuntimeWarning,
        )

    positive = np.flatnonzero(eigvals > 0)
    negative = np.flatnonzero(eigvals < 0)
    # ``dimensions`` limits real axes; every imaginary axis is still needed
    # to compute the signed distance. Zero means all real axes.
    keep = np.concatenate((positive[:dimensions] if dimensions else positive, negative))
    values = eigvals[keep]
    return eigvecs[:, keep] * np.sqrt(np.abs(values)), np.where(values > 0, 1.0, -1.0)


@params_aliased(
    [
        ("dimensions", "number_of_dimensions", "0.7.0", False),
        ("distmat", "distance_matrix", "0.7.0", False),
    ]
)
@array_api_doc(backends=["numpy", "jax", "torch", "cupy"])
def pcoa(
    distmat,
    method="eigh",
    dimensions=0,
    inplace=False,
    seed=None,
    warn_neg_eigval=0.01,
    output_format=None,
    engine=None,
):
    r"""Perform Principal Coordinate Analysis (PCoA).

    PCoA is an ordination method similar to Principal Components Analysis (PCA), with
    the difference that it operates on distance matrices, calculated using meaningful
    and typically non-Euclidian methods.

    Parameters
    ----------
    distmat : DistanceMatrix
        The input distance matrix.
    method : str, optional
        Matrix decomposition method to use. Default is 'eigh' (eigendecomposition),
        which computes exact eigenvectors and eigenvalues for all dimensions. The
        alternate is 'fsvd' (fast singular value decomposition), a heuristic that can
        compute only a given number of dimensions.
    dimensions : int or float, optional
        Dimensions to reduce the distance matrix to. This number determines how many
        eigenvectors and eigenvalues will be returned. If an integer is provided, the
        exact number of dimensions will be retained. If a float between 0 and 1, it
        represents the fractional cumulative variance to be retained. Default is 0,
        which will retain the same number of dimensions as the distance matrix.
    inplace : bool, optional
        If True, the input distance matrix will be centered in-place to reduce memory
        consumption, at the cost of losing the original distances. Default is False.
    seed : int or np.random.Generator, optional
        A user-provided random seed or random generator instance for method 'fsvd'.
        See :func:`details <skbio.util.get_rng>`.

        .. versionadded:: 0.6.3

    warn_neg_eigval : bool or float, optional
        Raise a warning if any negative eigenvalue is obtained and its magnitude
        exceeds the specified fraction threshold compared to the largest positive
        eigenvalue, which suggests potential inaccuracy in the PCoA result. Default is
        0.01. Set True to warn regardless of the magnitude. Set False to disable
        warning completely.

        .. versionadded:: 0.6.3

    output_format : optional
        Standard table parameters. See :ref:`table_params` for details.
    engine : {'cython', 'numba', 'fast'}, optional
        Compute engine for centering NumPy-backed distance matrices. If None (default),
        use the global ``compute_engine`` setting. 'fast' selects Cython. See
        :ref:`compute_engines` for details.

        .. versionadded:: 0.7.4

    Returns
    -------
    OrdinationResults
        Object that stores the PCoA results, including eigenvalues, the proportion
        explained by each of them, and transformed sample coordinates.

    See Also
    --------
    OrdinationResults

    Notes
    -----
    This function uses parallel computation for improved performance.
    See the :ref:`parallelization guide <parallelization>` for information on
    controlling the number of threads used.

    Selecting ``engine='numba'`` bypasses scikit-bio-binaries.
    Low-level acceleration is available for this function. See
    :ref:`binary_acceleration` for more information.

    Principal Coordinate Analysis (PCoA) was first described in [1]_.

    This function uses a choice of two methods for matrix decomposition: The default
    method, ``eigh``, performs eigendecomposition, an exact method that computes all
    eigenvectors and eigenvalues. The alternative method, ``fsvd``, performs fast
    singular value decomposition (FSVD) [2]_, an efficient heuristic method that
    allows a custom number of dimensions to be specified to reduce calculation at the
    cost of losing accuracy. The degree of accuracy lost is dependent on dataset.

    Note that the default method ``eigh`` does not natively support a given number of
    dimensions to reduce a matrix to. Therefore, if this parameter is specified, all
    eigenvectors and eigenvalues will be simply be computed with no speed gain, and
    only the specified number of dimensions will be returned.

    Eigenvalues represent the magnitude of individual principal coordinates, and
    they are usually positive. However, negative eigenvalues can occur when the
    distances were calculated using a non-Euclidean metric that does not satisfy
    triangle inequality. If the negative eigenvalues are small in magnitude compared
    to the largest positive eigenvalue, it is usually safe to ignore them. However,
    large negative eigenvalues may indicate result inaccuracy, in which case a warning
    message will be displayed. The parameter ``warn_neg_eigval`` controls the threshold
    for the warning.

    PCoA on Euclidean distances is equivalent to Principal Component Analysis (PCA).
    However, in ecology, the Euclidean distance preserved by PCA is often not a good
    choice because it deals poorly with double zeros. For example, species have
    unimodal distributions along environmental gradients. If a species is absent from
    two sites simultaneously, it can't be known if an environmental variable is too
    high in one of them and too low in the other, or too low in both, etc. On the other
    hand, if a species is present in two sites, that means that the sites are similar.

    Note that the returned eigenvectors are not normalized to unit length.

    References
    ----------
    .. [1] Gower, J. C. (1966). Some distance properties of latent root and vector
       methods used in multivariate analysis. Biometrika, 53(3-4), 325-338.

    .. [2] Halko, N., Martinsson, P. G., Shkolnisky, Y., & Tygert, M. (2011). An
       algorithm for the principal component analysis of large data sets. SIAM
       Journal on Scientific computing, 33(5), 2580-2594.

    Examples
    --------
    >>> import pandas as pd
    >>> from skbio import DistanceMatrix
    >>> from skbio.stats.ordination import pcoa

    A survey records which fish taxa are present in riffles and pools. We will use PCoA
    to explore whether sites with similar taxa are grouped by habitat. This synthetic
    matrix contains Jaccard distances between six sites. To calculate these distances
    from a presence-absence table, use :func:`~skbio.diversity.beta_diversity` with
    ``metric="jaccard"``.

    >>> ids = ["R1", "R2", "R3", "P1", "P2", "P3"]
    >>> dm = DistanceMatrix([
    ...     [0.000, 0.200, 0.500, 0.875, 1.000, 0.714],
    ...     [0.200, 0.000, 0.333, 0.889, 1.000, 0.750],
    ...     [0.500, 0.333, 0.000, 0.889, 1.000, 0.750],
    ...     [0.875, 0.889, 0.889, 0.000, 0.200, 0.333],
    ...     [1.000, 1.000, 1.000, 0.200, 0.000, 0.500],
    ...     [0.714, 0.750, 0.750, 0.333, 0.500, 0.000],
    ... ], ids=ids)

    Run PCoA.

    >>> ordination = pcoa(dm)

    The ``samples`` table has one row per sample (site) and one column per axis.

    >>> ordination.samples.round(3)  # doctest: +SKIP
          PC1    PC2    PC3    PC4    PC5  PC6
    R1 -0.402  0.220  0.032 -0.010  0.007  0.0
    R2 -0.440  0.032  0.079  0.015 -0.010  0.0
    R3 -0.398 -0.275 -0.041 -0.007  0.004  0.0
    P1  0.443  0.001  0.015 -0.057 -0.003  0.0
    P2  0.555 -0.042  0.145  0.035  0.003  0.0
    P3  0.242  0.065 -0.230  0.024 -0.001  0.0

    .. note::
        An axis can flip sign across implementations but the distances between samples
        are usually preserved.

    The first two axes account for about 93% of the variation represented by the
    ordination, so they provide a useful two-dimensional view of these
    dissimilarities.

    >>> coordinates = ordination.samples[["PC1", "PC2"]]
    >>> percent = 100 * ordination.proportion_explained.loc[coordinates.columns]
    >>> percent.round(1)
    PC1    83.1
    PC2    10.1
    dtype: float64

    Sites that appear close together in this view tend to share a larger fraction of
    their taxa. For example, compare the distance from riffle ``R1`` to another riffle
    (``R2``) and to a pool (``P1``) using the first two coordinates.

    >>> offsets = coordinates.loc[["R2", "P1"]] - coordinates.loc["R1"]
    >>> (offsets.pow(2).sum(axis=1) ** 0.5).round(2)
    R2    0.19
    P1    0.87
    dtype: float64

    With Matplotlib installed, use site metadata to color a scatter plot by habitat and
    label the axes with their proportions of variation explained.

    >>> metadata = pd.DataFrame({"habitat": ["riffle"] * 3 + ["pool"] * 3}, index=ids)
    >>> fig = ordination.plot(
    ...     metadata, column="habitat", axes=(0, 1), cmap="Set1",
    ...     axis_labels=[f"{axis} ({value:.1f}%)" for axis, value in percent.items()],
    ... )
    >>> fig.axes[0].set_aspect("equal")

    The riffle and pool sites separate along PC1 in this example, suggesting that
    the taxa detected differ by habitat. To test for a group difference, use
    :func:`~skbio.stats.distance.permanova` with the original distance matrix and
    habitat labels.

    """
    # A condensed input is expanded below into a new matrix that only this
    # function holds, so it can be centered in place without touching the
    # caller's data, which saves one full-size copy.
    condensed_input = (
        isinstance(distmat, DistanceMatrix) and distmat._flags["CONDENSED"]
    ) or getattr(distmat, "ndim", None) == 1
    # this converts to redundant form, regardless of input type
    distmat = DistanceMatrix(distmat)
    inplace = inplace or condensed_input

    # If no dimension specified, by default will compute all eigenvectors
    # and eigenvalues
    if dimensions == 0:
        if method == "fsvd" and distmat.data.shape[0] > 10:
            warn(
                "FSVD: since no value for dimensions is specified, "
                "PCoA for all dimensions will be computed, which may "
                "result in long computation time if the original "
                "distance matrix is large.",
                RuntimeWarning,
            )
        elif method == "eigh" and distmat.data.shape[0] > 10:
            warn(
                "EIGH: since no value for dimensions is specified, "
                "PCoA for all dimensions will be computed, which may "
                "result in long computation time if the original "
                "distance matrix is large.",
                RuntimeWarning,
            )

        # distmat is guaranteed to be square
        dimensions = distmat.data.shape[0]
    elif dimensions < 0:
        raise ValueError(
            "Invalid operation: cannot reduce distance matrix "
            "to negative dimensions using PCoA. Did you intend "
            'to specify the default value "0", which sets '
            "the dimensions equal to the "
            "dimensionality of the given distance matrix?"
        )
    elif dimensions > distmat.data.shape[0]:
        raise ValueError("Invalid operation: cannot extend distance matrix size.")
    elif not isinstance(dimensions, Integral) and dimensions > 1:
        raise ValueError(
            "Invalid operation: A floating-point number greater than 1 cannot be "
            "supplied as the number of dimensions."
        )

    if warn_neg_eigval and not 0 <= warn_neg_eigval <= 1:
        raise ValueError(
            "warn_neg_eigval must be Boolean or a floating-point number between 0 "
            "and 1."
        )

    # new parameter for ndim = number of dimensions (accounting for
    # non-int values)
    ndim = dimensions

    # Resolve the global setting before deciding whether to use optional binaries.
    if isinstance(distmat.data, np.ndarray):
        engine = _resolve_engine(engine, ("cython", "numba"))

    # Perform eigendecomposition
    if method == "eigh":
        long_method_name = "Principal Coordinate Analysis"
        # Center distance matrix, a requirement for PCoA here
        matrix_data = center_distance_matrix(
            distmat.data, inplace=inplace, engine=engine
        )
        if 0 < dimensions < 1:
            if matrix_data.shape[0] > 10:
                warn(
                    "EIGH: since value for dimensions is specified as float,"
                    " PCoA for all dimensions will be computed, which may"
                    " result in long computation time if the original"
                    " distance matrix is large."
                    " Consider specifying an integer value to optimize performance.",
                    RuntimeWarning,
                )
            ndim = matrix_data.shape[0]
        subidx = [matrix_data.shape[0] - ndim, matrix_data.shape[0] - 1]
        xp, matrix_data = ingest_array(matrix_data)
        # For JAX/CuPy, we compute the partial eigendecomposition on host via SciPy
        # LAPACK, since they don't support subset_by_index.
        if ndim < matrix_data.shape[0]:
            eigvals, eigvecs = _host_partial_eigh(matrix_data, subidx)
        else:
            eigvals, eigvecs = xp.linalg.eigh(matrix_data)
    elif method == "fsvd":
        long_method_name = "Approximate Principal Coordinate Analysis using FSVD"
        if 0 < dimensions < 1:
            if distmat.data.shape[0] > 10:
                warn(
                    "FSVD: since value for dimensions is specified as float,"
                    " PCoA for all dimensions will be computed, which may"
                    " result in long computation time if the original"
                    " distance matrix is large."
                    " Consider specifying an integer value to optimize performance.",
                    RuntimeWarning,
                )
            ndim = distmat.data.shape[0]
        if engine != "numba" and _skbb_pcoa_fsvd_available(
            distmat.data, dimensions, inplace, seed
        ):  # pragma: no cover
            # unlikely to throw here, but just in case
            try:
                eigvals, coordinates, proportion_explained = _skbb_pcoa_fsvd(
                    distmat.data, dimensions, inplace, seed
                )
                xp_eigvals, eigvals = ingest_array(eigvals)
                xp_coordinates, coordinates = ingest_array(coordinates)
                xp_proportion_explained, proportion_explained = ingest_array(
                    proportion_explained
                )
                eigvals, coordinates, proportion_explained = (
                    xp_eigvals.asarray(eigvals),
                    xp_coordinates.asarray(coordinates),
                    xp_proportion_explained.asarray(proportion_explained),
                )
                return _encapsulate_pcoa_result(
                    long_method_name,
                    eigvals,
                    coordinates,
                    proportion_explained,
                    distmat.ids,
                    output_format,
                )
            except Exception as e:
                warn(
                    "Attempted to use binaries.pcoa_fsvd but failed, "
                    "using regular logic instead.",
                    RuntimeWarning,
                )
        # if we got here, we could not use skbb
        # Center distance matrix, a requirement for PCoA here
        matrix_data = center_distance_matrix(
            distmat.data, inplace=inplace, engine=engine
        )

        eigvals, eigvecs = _fsvd(matrix_data, ndim, seed=seed)
    else:
        raise ValueError(
            "PCoA eigendecomposition method {} not supported.".format(method)
        )
    # Ensure dimensions does not exceed available dimensions
    # dimensions = min(dimensions, eigvals.shape[0])

    # cogent makes eigenvalues positive by taking the
    # abs value, but that doesn't seem to be an approach accepted
    # by L&L to deal with negative eigenvalues. We raise a warning
    # in that case. First, we make values close to 0 equal to 0.
    xp, eigvals = ingest_array(eigvals)
    negative_close_to_zero = xp.isclose(eigvals, xp.zeros_like(eigvals))
    eigvals = xp.where(negative_close_to_zero, 0, eigvals)

    # eigvals might not be ordered, so we first sort them, then analogously
    # sort the eigenvectors by the ordering of the eigenvalues too
    idxs_descending = xp.flip(eigvals.argsort(), axis=0)
    eigvals = eigvals[idxs_descending]
    eigvecs = eigvecs[:, idxs_descending]

    # large negative eigenvalues suggest result inaccuracy
    # see: https://github.com/scikit-bio/scikit-bio/issues/1410
    # convert to float because JAX may return a DeviceArray,
    # which cannot be directly compared to a float
    if warn_neg_eigval and float(eigvals[-1]) < 0:
        if warn_neg_eigval is True or -eigvals[-1] > eigvals[0] * warn_neg_eigval:
            warn(
                "The result contains negative eigenvalues that are large in magnitude,"
                " which may suggest result inaccuracy. See Notes for details. The"
                " negative-most eigenvalue is {0} whereas the largest positive one is"
                " {1}.".format(eigvals[-1], eigvals[0]),
                RuntimeWarning,
            )

    # If we return only the coordinates that make sense (i.e., that have a
    # corresponding positive eigenvalue), then Jackknifed Beta Diversity
    # won't work as it expects all the OrdinationResults to have the same
    # number of coordinates. In order to solve this issue, we return the
    # coordinates that have a negative eigenvalue as 0
    xp, eigvecs = ingest_array(eigvecs)
    # assume same backend for eigvals and eigvecs
    num_positive = (eigvals >= 0).sum()
    # Create a mask to set negative eigenvalues to 0 and their corresponding
    # eigenvectors to 0 because JAX does not have in-place operations.
    # `num_positive` lives on the eigenvalues' device, so `idx` has to be created
    # there as well; otherwise the comparison mixes a host and a device array.
    idx = xp.arange(eigvals.shape[0], device=eigvals.device)
    mask = idx < num_positive

    eigvals = xp.where(mask, eigvals, 0)
    eigvecs = eigvecs * mask

    if ndim != distmat.data.shape[0]:
        # Since the dimension parameter, hereafter referred to as 'd',
        # restricts the number of eigenvalues and eigenvectors that FSVD
        # computes, we need to use an alternative method to compute the sum
        # of all eigenvalues, used to compute the array of proportions
        # explained. Otherwise, the proportions calculated will only be
        # relative to d number of dimensions computed; whereas we want
        # it to be relative to the entire dimensionality of the
        # centered distance matrix.

        # An alternative method of calculating th sum of eigenvalues is by
        # computing the trace of the centered distance matrix.
        # See proof outlined here: https://goo.gl/VAYiXx
        xp_mat, matrix_data = ingest_array(matrix_data)
        sum_eigenvalues = xp_mat.trace(matrix_data)
    else:
        # Calculate proportions the usual way
        sum_eigenvalues = xp.sum(eigvals)

    proportion_explained = eigvals / sum_eigenvalues
    if 0 < dimensions < 1:
        xp_prop, proportion_explained = ingest_array(proportion_explained)
        cumulative_variance = xp_prop.cumsum(proportion_explained)
        ndim = xp_prop.searchsorted(cumulative_variance, dimensions, side="left") + 1
        # gives the number of dimensions needed to reach specified variance
        # updates number of dimensions to reach the requirement of variance.
        dimensions = ndim

    # In case eigh is used, eigh computes all eigenvectors and -values.
    # So if dimensions was specified, we manually need to ensure
    # only the requested number of dimensions
    # (number of eigenvectors and eigenvalues, respectively) are returned.
    eigvecs = eigvecs[:, :dimensions]
    eigvals = eigvals[:dimensions]
    proportion_explained = proportion_explained[:dimensions]

    # Scale eigenvalues to have length = sqrt(eigenvalue). This
    # works because np.linalg.eigh returns normalized
    # eigenvectors. Each row contains the coordinates of the
    # objects in the space of principal coordinates. Note that at
    # least one eigenvalue is zero because only n-1 axes are
    # needed to represent n points in a euclidean space.
    coordinates = eigvecs * xp.sqrt(eigvals)

    return _encapsulate_pcoa_result(
        long_method_name,
        eigvals,
        coordinates,
        proportion_explained,
        distmat.ids,
        output_format,
    )


def _encapsulate_pcoa_result(
    long_method_name, eigvals, coordinates, proportion_explained, ids, output_format
):
    r"""Format PCoA results

    Helper function for converting raw buffers of the pcoa function
    into proper OrdinationResult object.

    Parameters
    ----------
    long_method_name: str
        The verbose name of the method used.
    eigvals: ndarray
        Eigenvalues
    coordinates: ndarray
        Sample coordinates
    proportion_explained: ndarray
        Proportions explained
    ids: array
        Distance matrix ids
    output_format : optional
        Standard table parameters. See :ref:`table_params` for details.

    Returns
    -------
    OrdinationResults
        Object that stores the PCoA results, including eigenvalues, the proportion
        explained by each of them, and transformed sample coordinates.

    See Also
    --------
    OrdinationResults
    """

    dimensions = eigvals.shape[0]
    axis_labels = ["PC%d" % i for i in range(1, dimensions + 1)]
    return OrdinationResults(
        short_method_name="PCoA",
        long_method_name=long_method_name,
        eigvals=_create_table_1d(eigvals, index=axis_labels, backend=output_format),
        samples=_create_table(
            coordinates,
            index=ids,
            columns=axis_labels,
            backend=output_format,
        ),
        proportion_explained=_create_table_1d(
            proportion_explained, index=axis_labels, backend=output_format
        ),
    )


@params_aliased([("dimensions", "number_of_dimensions", "0.7.0", False)])
def _fsvd(centered_distance_matrix, dimensions=10, seed=None):
    """Perform singular value decomposition.

    More specifically in this case eigendecomposition, using fast heuristic algorithm
    nicknamed "FSVD" (FastSVD), adapted and optimized from the algorithm described
    by Halko et al (2011).

    Parameters
    ----------
    centered_distance_matrix : ndarray
       Numpy matrix representing the distance matrix for which the
       eigenvectors and eigenvalues shall be computed
    dimensions : int
       Number of dimensions to keep. Must be lower than or equal to the
       rank of the given distance_matrix.
    seed : int or np.random.Generator, optional
        A user-provided random seed or random generator instance.

    Returns
    -------
    ndarray
       Array of eigenvectors, each with dimensions length.
    ndarray
       Array of eigenvalues, a total number of dimensions.

    Notes
    -----
    The algorithm is based on [1]_.

    Ported from MATLAB implementation described in [2]_.

    References
    ----------
    .. [1] Halko, N., Martinsson, P. G., Shkolnisky, Y., & Tygert, M. (2011). An
       algorithm for the principal component analysis of large data sets. SIAM
       Journal on Scientific computing, 33(5), 2580-2594.

    .. [2] https://stats.stackexchange.com/a/11934/211065

    """
    m, n = centered_distance_matrix.shape

    # Number of levels of the Krylov method to use.
    # For most applications, num_levels=1 or num_levels=2 is sufficient.
    num_levels = 1

    # Changes the power of the spectral norm, thus minimizing the error).
    use_power_method = False

    # Note: a (conjugate) transpose is removed for performance, since we
    # only expect square matrices.
    if m != n:
        raise ValueError("FSVD expects square distance matrix")

    if dimensions > m or dimensions > n:
        raise ValueError(
            "FSVD: dimensions cannot be larger than"
            " the dimensionality of the given distance matrix."
        )

    if dimensions < 0:
        raise ValueError(
            "Invalid operation: cannot reduce distance matrix "
            "to negative dimensions using PCoA. Did you intend "
            'to specify the default value "0", which sets '
            "the dimensions equal to the "
            "dimensionality of the given distance matrix?"
        )

    k = dimensions + 2

    # Form a real nxl matrix G whose entries are independent, identically
    # distributed Gaussian random variables of zero mean and unit variance
    xp, centered_distance_matrix = ingest_array(centered_distance_matrix)

    rng = get_rng(seed)
    G = xp.asarray(
        rng.standard_normal(size=(n, k)), device=centered_distance_matrix.device
    )
    # `use_power_method` is constantly False, so `if` won't start.
    if use_power_method:  # pragma: no cover
        # use only the given exponent
        H = xp.matmul(centered_distance_matrix, G)

        for x in range(2, num_levels + 2):
            # enhance decay of singular values
            # note: distance_matrix is no longer transposed, saves work
            # since we're expecting symmetric, square matrices anyway
            # (Daniel McDonald's changes)
            H = xp.matmul(
                centered_distance_matrix, xp.matmul(centered_distance_matrix, H)
            )

    else:
        # compute the m x l matrices H^{(0)}, ..., H^{(i)}
        # Note that this is done implicitly in each iteration below.
        H = xp.matmul(centered_distance_matrix, G)
        # to enhance performance
        H = xp.hstack(
            (
                H,
                xp.matmul(
                    centered_distance_matrix, xp.matmul(centered_distance_matrix, H)
                ),
            )
        )

        # `num_levels` is constantly 1, so `for` loop won't start
        for x in range(3, num_levels + 2):  # pragma: no cover
            tmp = xp.matmul(
                centered_distance_matrix, xp.matmul(centered_distance_matrix, H)
            )

            H = xp.hstack(
                (
                    H,
                    xp.matmul(
                        centered_distance_matrix,
                        xp.matmul(centered_distance_matrix, tmp),
                    ),
                )
            )

    # Using the pivoted QR-decomposition, form a real m * ((i+1)l) matrix Q
    # whose columns are orthonormal, s.t. there exists a real
    # ((i+1)l) * ((i+1)l) matrix R for which H = QR
    # Q and center_distance_matrix share same bacnkend, so we can use the same xp
    Q, R = xp.linalg.qr(H)

    # Compute the n * ((i+1)l) product matrix T = A^T Q
    T = xp.matmul(centered_distance_matrix, Q)  # step 3
    # Form an SVD of T
    # T is same backend as Q, so we can use the same xp for both
    Vt, St, W = xp.linalg.svd(T, full_matrices=False)
    W = W.T

    # Compute the m * ((i+1)l) product matrix
    Ut = xp.matmul(Q, W)

    U_fsvd = Ut[:, :dimensions]

    S = St[:dimensions]

    # drop imaginary component, if we got one
    # Note:
    #   In cogent, after computing eigenvalues/vectors, the imaginary part
    #   is dropped, if any. We know for a fact that the eigenvalues are
    #   real, so that's not necessary, but eigenvectors can in principle
    #   be complex (see for example
    #   http://math.stackexchange.com/a/47807/109129 for details)
    eigenvalues = S.real
    eigenvectors = U_fsvd.real

    return eigenvalues, eigenvectors


def pcoa_biplot(ordination, y):
    """Compute the projection of descriptors into a PCoA matrix.

    Parameters
    ----------
    ordination : OrdinationResults
        The computed principal coordinates analysis of dimensions (n, c) where
        the matrix ``y`` will be projected onto.
    y : DataFrame
        Samples by features table of dimensions (n, m). These can be
        environmental features or abundance counts. This table should be
        normalized in cases of dimensionally heterogeneous physical variables.

    Returns
    -------
    OrdinationResults
        The modified input object that includes projected features onto the
        ordination space in the ``features`` attribute.

    Notes
    -----
    This implementation is as described in Chapter 9 of [1]_.

    References
    ----------
    .. [1] Legendre P. and Legendre L. 1998. Numerical Ecology. Elsevier, Amsterdam.

    """
    # acknowledge that most saved ordinations lack a name, however if they have
    # a name, it should be PCoA
    if ordination.short_method_name != "" and ordination.short_method_name != "PCoA":
        raise ValueError(
            "This biplot computation can only be performed in a PCoA matrix."
        )

    if set(y.index) != set(ordination.samples.index):
        raise ValueError(
            "The eigenvectors and the descriptors must describe the same samples."
        )

    eigvals = ordination.eigvals.values
    coordinates = ordination.samples
    N = coordinates.shape[0]

    # align the descriptors and eigenvectors in a sample-wise fashion
    y = y.reindex(coordinates.index)

    # Preserve original column names before converting to array
    coord_columns = coordinates.columns.copy()

    # S_pc from equation 9.44
    # Represents the covariance matrix between the features matrix and the
    # column-centered eigenvectors of the pcoa.
    xp, coordinates = ingest_array(coordinates)
    spc = (1 / (N - 1)) * xp.matmul(y.values.T, scale(coordinates, ddof=1))

    # U_proj from equation 9.55, is the matrix of descriptors to be projected.
    #
    # Only get the power of non-zero values, otherwise this will raise a
    # divide by zero warning. There shouldn't be negative eigenvalues(?)
    Uproj = xp.sqrt(N - 1) * xp.matmul(
        spc,
        xp.diag(
            xp.where(eigvals > 0, xp.power(xp.where(eigvals > 0, eigvals, 1), -0.5), 0)
        ),
    )

    ordination.features = pd.DataFrame(
        data=Uproj, index=y.columns.copy(), columns=coord_columns
    )
    ordination.features.fillna(0.0, inplace=True)

    return ordination
