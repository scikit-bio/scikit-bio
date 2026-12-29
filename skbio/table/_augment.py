# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from __future__ import annotations

from typing import TYPE_CHECKING

import array_api_compat as _aac
import numpy as np

from skbio.stats.composition import closure
from skbio.table._tabular import _ingest_table
from skbio.tree.bp import BPTree
from skbio.util import get_rng
from skbio.util._array import _to_numpy, ingest_array
from skbio.util._decorator import array_api_doc

if TYPE_CHECKING:  # pragma: no cover
    from collections.abc import Sequence
    from types import ModuleType
    from numpy.typing import ArrayLike, NDArray
    from skbio.tree import TreeNode
    from skbio.util._typing import SeedLike, StdArray, TableLike


def _float_dtype(xp: ModuleType, arr: StdArray, dev: object):
    """Return floating dtype preserving float32/float64 or backend default float."""
    if xp.isdtype(arr.dtype, "real floating"):
        return arr.dtype
    return xp.asarray(1.0, device=dev).dtype


def _validate_labels(labels: NDArray, n: int) -> tuple[NDArray, NDArray]:
    r"""Ensure that the provided label is appropriate for the provided matrix.

    Parameters
    ----------
    labels : array_like of shape (n_samples,) or (n_samples, n_classes)
        Class labels for the data.
    n : int
        Number of samples.

    Returns
    -------
    labels_index : ndarray of shape (n_samples,)
        The class labels in 1-D format. Contains indices from 0 to n_classes - 1. If
        the input was already 1-D, this is the same as the input. If the input was
        one-hot encoded, this is the argmax reconstruction.
    labels_one_hot : ndarray of shape (n_samples, n_classes)
        The class labels in one-hot encoded format. Each row contains exactly one 1 and
        the rest 0s, indicating the class membership for that sample.

    Raises
    ------
    ValueError
        If labels are not 1-D or 2-D.
    ValueError
        If labels' sample count is not ``n``.
    ValueError
        If index labels contain non-integer values.
    ValueError
        If index labels do not start from zero.
    ValueError
        If index labels are not consecutive integers.
    ValueError
        If one-hot encoded labels are not valid.

    """
    if _aac.is_array_api_obj(labels) and not _aac.is_numpy_array(labels):
        labels = _to_numpy(labels)
    else:
        labels = np.asarray(labels)

    if labels.ndim not in (1, 2):
        raise ValueError(
            f"Labels should be 1-D or 2-D, but got {labels.ndim} dimensions instead."
        )

    if labels.shape[0] != n:
        raise ValueError(
            f"Number of labels ({labels.shape[0]}) does not match number of samples "
            f"in the data ({n})."
        )

    # input as indexed labels
    if labels.ndim == 1:
        # if labels is not integer-type, make sure it contains only whole numbers,
        # then convert to int
        if not np.issubdtype(labels.dtype, np.integer):
            if not (np.mod(labels, 1) == 0).all():
                raise ValueError(f"Labels must only contain integer values.")
            labels = labels.astype(int)

        # check that labels are 0-indexed
        unique_labels = np.unique(labels)
        if unique_labels.min() != 0:
            raise ValueError("Labels must be zero-indexed. Minimum value must be 0.")
        n_classes = len(unique_labels)
        exp_labels = np.arange(n_classes)
        # check that label is consecutive integers starting at 0
        if not np.array_equal(unique_labels, exp_labels):
            raise ValueError(
                "Labels must be consecutive integers from 0 to n_classes - 1."
            )
        # perform one-hot encoding
        labels_one_hot = np.eye(n_classes, dtype=int)[labels]
        return labels, labels_one_hot

    # input as one-hot encoded labels
    else:
        # all rows should sum to 1
        if not np.allclose(labels.sum(axis=1), 1):
            raise ValueError("Labels are not properly one-hot encoded.")
        # generated label indices
        labels_index = labels.argmax(axis=1)
        return labels_index, labels


def _normalize_matrix(matrix: StdArray) -> StdArray:
    r"""Normalize a data matrix if needed such that each row sums to 1.

    Parameters
    ----------
    matrix : ndarray of shape (n_samples, n_features)
        Original matrix.

    Returns
    -------
    ndarray of shape (n_samples, n_features)
        Normalized matrix.

    """
    xp, mat = ingest_array(matrix)
    dev = getattr(mat, "device", None)
    f_dtype = _float_dtype(xp, mat, dev)
    row_sums = xp.sum(xp.astype(mat, f_dtype), axis=1)
    tol = 1e-8 + 1e-5
    if bool(xp.all(xp.abs(row_sums - 1.0) <= tol)):
        if xp.isdtype(mat.dtype, "real floating"):
            return matrix
        return xp.astype(mat, f_dtype)
    return closure(mat)


def _all_pairs(n: int) -> NDArray:
    r"""Get all pairs of sample indices.

    Parameters
    ----------
    n : int
        Number of samples.

    Returns
    -------
    ndarray of shape (n_pairs, 2), dtype=int
        Pairs of sample indices.

    """
    return np.column_stack(np.triu_indices(n, k=1))


def _intra_class_pairs(labels: ArrayLike) -> NDArray:
    r"""Get pairs of sample indices within each class.

    Parameters
    ----------
    labels : array_like of shape (n_samples,), dtype=int
        Class labels of samples.

    Returns
    -------
    ndarray of shape (n_pairs, 2), dtype=int
        Pairs of sample indices.

    """
    pairs = []
    for label in np.unique(labels):
        idx = np.where(labels == label)[0]
        if idx.size > 1:
            i, j = np.triu_indices(idx.size, k=1)
            pairs.append(np.column_stack((idx[i], idx[j])))
    if pairs:
        return np.vstack(pairs)
    else:
        return np.empty((0, 2), dtype=np.intp)


def _ingest_aug_table(
    table: TableLike, taxa: Sequence | NDArray | None = None
) -> tuple[ModuleType, StdArray, Sequence | NDArray | None]:
    """Ingest a table_like or non-NumPy Array API buffer without device copies."""
    if _aac.is_array_api_obj(table) and not _aac.is_numpy_array(table):
        xp = _aac.array_namespace(table)
        if table.ndim == 0:
            raise TypeError(
                f"'{table.__class__.__name__}' is not a supported table format."
            )
        matrix = xp.reshape(table, (1, -1)) if table.ndim == 1 else table
        if taxa is not None and len(taxa) != matrix.shape[1]:
            raise ValueError(
                f"Input table has {matrix.shape[1]} features whereas "
                f"{len(taxa)} feature IDs were provided."
            )
        return xp, matrix, taxa

    matrix, _, taxa = _ingest_table(table, feature_ids=taxa)
    return _aac.array_namespace(matrix), matrix, taxa


def _format_input(
    table: TableLike,
    labels: Sequence | StdArray | None,
    intra_class: bool | None = False,
    normalize: bool | None = False,
    taxa: Sequence | NDArray | None = None,
) -> tuple[
    ModuleType,
    object,
    StdArray,
    StdArray | None,
    NDArray,
    Sequence | NDArray | None,
]:
    """Format input data for augmentation while preserving array backend and device."""
    xp, matrix, taxa = _ingest_aug_table(table, taxa=taxa)
    if normalize:
        matrix = _normalize_matrix(matrix)
    dev = getattr(matrix, "device", None)
    n_samples = matrix.shape[0]
    if labels is None:
        pairs = _all_pairs(n_samples)
        labels_2d = None
    else:
        labels_1d, labels_2d_np = _validate_labels(labels, n_samples)
        pairs = _intra_class_pairs(labels_1d) if intra_class else _all_pairs(n_samples)
        if _aac.is_numpy_array(matrix):
            labels_2d = labels_2d_np
        elif np.issubdtype(labels_2d_np.dtype, np.floating):
            labels_2d = xp.asarray(
                labels_2d_np, dtype=_float_dtype(xp, matrix, dev), device=dev
            )
        else:
            labels_2d = xp.asarray(labels_2d_np, dtype=xp.int64, device=dev)
    if len(pairs) == 0:
        raise ValueError("Cannot find a pair of samples to mix.")
    return xp, dev, matrix, labels_2d, pairs, taxa


def _make_aug_labels(
    xp: ModuleType,
    dev: object,
    labels: StdArray | None,
    pairs: NDArray,
    lams: StdArray,
    intra_class: bool,
) -> StdArray | None:
    r"""Generate class labels for synthetic samples on the target array backend."""
    if labels is None:
        return None
    idx1 = xp.asarray(pairs[:, 0], device=dev)
    if intra_class:
        return labels[idx1]
    idx2 = xp.asarray(pairs[:, 1], device=dev)
    y1 = xp.astype(labels[idx1], lams.dtype)
    y2 = xp.astype(labels[idx2], lams.dtype)
    return lams * y1 + (1.0 - lams) * y2


def _format_output(
    xp: ModuleType,
    aug_matrix: StdArray,
    aug_labels: StdArray | None,
    matrix: StdArray,
    labels: StdArray | None,
    append: bool = False,
) -> tuple[StdArray, StdArray | None]:
    """Format output data of augmentation preserving backend and device."""
    if append:
        mat_head = (
            xp.astype(matrix, aug_matrix.dtype)
            if matrix.dtype != aug_matrix.dtype
            else matrix
        )
        aug_matrix = xp.concat([mat_head, aug_matrix], axis=0)
        if aug_labels is not None and labels is not None:
            lab_head = (
                xp.astype(labels, aug_labels.dtype)
                if labels.dtype != aug_labels.dtype
                else labels
            )
            aug_labels = xp.concat([lab_head, aug_labels], axis=0)
    return aug_matrix, aug_labels


@array_api_doc(
    backends=["numpy", "cupy", "torch", "jax"],
    devices=["cpu", "gpu"],
)
def mixup(
    table: TableLike,
    n: int,
    labels: NDArray | None = None,
    intra_class: bool = False,
    alpha: float = 2.0,
    append: bool = False,
    seed: SeedLike | None = None,
) -> tuple[NDArray, NDArray | None]:
    r"""Data augmentation by vanilla mixup.

    Parameters
    ----------
    table : table_like of shape (n_samples, n_features)
        Input data table to be augmented.
    n : int
        Number of synthetic samples to generate.
    labels : array_like of shape (n_samples,) or (n_samples, n_classes), optional
        Class labels for the data. Accepts either indices (1-D) or one-hot encoded
        labels (2-D).
    intra_class : bool, optional
        If True, synthetic samples will be created by mixing samples within each class.
        If False (default), any samples regardless of class can be mixed.
    alpha : float, optional
        Shape parameter of the beta distribution.
    append : bool, optional
        If True, the returned data include both the original and synthetic samples. If
        False (default), only the synthetic samples are returned.
    seed : int, Generator or RandomState, optional
        A user-provided random seed or random generator instance. See
        :func:`details <skbio.util.get_rng>`.

    See Also
    --------
    phylomix
    aitchison_mixup
    compos_cutmix

    Returns
    -------
    aug_matrix : ndarray of shape (n, n_features)
        Augmented data matrix.
    aug_labels : ndarray of shape (n, n_classes), optional
        Augmented class labels in one-hot encoded format. Available if ``labels`` are
        provided. One can call ``aug_labels.argmax(axis=1)`` to get class indices.

    Notes
    -----
    The mixup method is based on [1]_. It randomly selects two samples :math:`s_1` and
    :math:`s_2` from the data table, and generates a new sample :math:`s` by a linear
    combination of them, as follows:

    .. math::

       s = \lambda \cdot s_1 + (1 - \lambda) \cdot s_2

    where :math:`\lambda` is a mixing coefficient drawn from a beta distribution:

    .. math::

       \lambda \sim \mathrm{Beta}(\alpha, \alpha)

    The label :math:`y` is computed as the linear combination of the labels of the two
    samples (:math:`y_1` and :math:`y_2`):

    .. math::

       y = \lambda \cdot y_1 + (1 - \lambda) \cdot y_2

    This function shares the same core concept as PyTorch's
    `MixUp <https://pytorch.org/vision/
    main/generated/torchvision.transforms.v2.MixUp.html>`_ class. There are some key
    differences:

    1. This implementation returns synthetic samples and class labels from a dataset,
       while PyTorch's MixUp is applied on-the-fly during training to batches of data.

    2. This implementation randomly selects pairs of samples from the entire dataset,
       while PyTorch's implementation typically mixes consecutive samples in a batch
       (requiring prior shuffling).

    3. This implementation is tailored for biological omic data, while PyTorch's is
       primarily for image data.

    Examples
    --------
    >>> import numpy as np
    >>> from skbio.table import mixup
    >>> matrix = np.arange(40).reshape(4, 10)
    >>> labels = np.array([0, 1, 0, 1])
    >>> aug_matrix, aug_labels = mixup(matrix, n=5, labels=labels)
    >>> print(aug_matrix.shape)
    (5, 10)
    >>> print(aug_labels.shape)
    (5, 2)

    References
    ----------
    .. [1] Zhang, H., Cisse, M., Dauphin, Y. N., & Lopez-Paz, D. (2017). mixup: Beyond
       Empirical Risk Minimization. arXiv preprint arXiv:1710.09412.

    """
    rng = get_rng(seed)
    xp, dev, matrix, labels, pairs, _ = _format_input(table, labels, intra_class)

    # Draw pairs of samples to mix.
    pairs_sel = pairs[rng.integers(0, len(pairs), size=n)]

    # Draw mixing coefficients (lambda) from a beta distribution.
    f_dtype = _float_dtype(xp, matrix, dev)
    lams = xp.asarray(rng.beta(alpha, alpha, size=(n, 1)), dtype=f_dtype, device=dev)

    # Collect paired sample data on the input backend/device.
    idx1 = xp.asarray(pairs_sel[:, 0], device=dev)
    idx2 = xp.asarray(pairs_sel[:, 1], device=dev)
    x1 = xp.astype(matrix[idx1], f_dtype)
    x2 = xp.astype(matrix[idx2], f_dtype)

    # Mix paired sample data.
    aug_matrix = lams * x1 + (1.0 - lams) * x2

    # Generate synthetic class labels.
    aug_labels = _make_aug_labels(xp, dev, labels, pairs_sel, lams, intra_class)

    return _format_output(xp, aug_matrix, aug_labels, matrix, labels, append)


def _aitchison_add(x: StdArray, y: StdArray) -> StdArray:
    r"""Perform Aitchison addition on two samples or sample groups.

    Parameters
    ----------
    x : ndarray of shape (..., n_features)
        The first sample(s).
    y : ndarray of shape (..., n_features)
        The second sample(s).

    Returns
    -------
    ndarray of shape (..., n_features)
        The result of Aitchison addition.

    """
    xp, x, y = ingest_array(x, y)
    prod = x * y
    return prod / xp.sum(prod, axis=-1, keepdims=True)


def _aitchison_multiply(x: StdArray, p: float | StdArray) -> StdArray:
    r"""Perform Aitchison multiplication on a sample (group) with a scalar.

    Parameters
    ----------
    x : ndarray of shape (..., n_features)
        The sample to multiply.
    p : float or ndarray of shape (...,)
        The scalar to multiply the sample by.

    Returns
    -------
    ndarray of shape (..., n_features)
        The result of Aitchison multiplication.

    """
    xp, x = ingest_array(x)
    exp = x**p
    return exp / xp.sum(exp, axis=-1, keepdims=True)


@array_api_doc(
    backends=["numpy", "cupy", "torch", "jax"],
    devices=["cpu", "gpu"],
)
def aitchison_mixup(
    table: TableLike,
    n: int,
    labels: NDArray | None = None,
    intra_class: bool = False,
    alpha: float = 2.0,
    normalize: bool = True,
    append: bool = False,
    seed: SeedLike | None = None,
) -> tuple[NDArray, NDArray | None]:
    r"""Data augmentation by Aitchison mixup.

    This function requires the data to be compositional (values per sample sum to one).
    If not, the function will automatically normalize them prior to augmentation.

    Parameters
    ----------
    table : table_like of shape (n_samples, n_features)
        Input data table to be augmented.
    n : int
        Number of synthetic samples to generate.
    labels : array_like of shape (n_samples,) or (n_samples, n_classes), optional
        Class labels for the data. Accepts either indices (1-D) or one-hot encoded
        labels (2-D).
    intra_class : bool, optional
        If ``True``, synthetic samples will be created by mixing samples within each
        class. If ``False`` (Default), any samples regardless of class can be mixed.
    alpha : float, optional
        Shape parameter of the beta distribution.
    normalize : bool, optional
        If True (default), and the input is not already compositional, scikit-bio's
        :func:`~skbio.stats.composition.closure` function will be called, ensuring
        values for each sample add up to 1.
    append : bool, optional
        If True, the returned data include both the original and synthetic samples. If
        False (default), only the synthetic samples are returned.
    seed : int, Generator or RandomState, optional
        A user-provided random seed or random generator instance. See
        :func:`details <skbio.util.get_rng>`.

    Returns
    -------
    aug_matrix : ndarray of shape (n, n_features)
        Augmented data matrix.
    aug_labels : ndarray of shape (n, n_classes), optional
        Augmented class labels in one-hot encoded format. Available if ``labels`` are
        provided. One can call ``aug_labels.argmax(axis=1)`` to get class indices.

    See Also
    --------
    mixup
    compos_cutmix

    Notes
    -----
    The algorithm is based on [1]_, and leverages the Aitchison geometry to guide the
    augmentation of compositional data. It is essentially the vanilla mixup method in
    the Aitchison space.

    This method only works on compositional data, where a set of data points live in
    the simplex: :math:`x_i > 0`, and :math:`\sum_{i=1}^{p} x_i = 1`.

    An augmented sample :math:`s` is computed as the linear combination of two samples
    :math:`s_1` and :math:`s_2` in the Aitchison space:

    .. math::

       s = (\lambda \otimes  s_1) \oplus ((1 - \lambda) \otimes s_2)

    where :math:`\otimes` is the Aitchison scalar multiplication, defined as:

    .. math::

       \lambda \otimes s =
       \frac{1}{\sum_{i=1}^{n} s_i^{\lambda}}
       (s_1^{\lambda}, s_2^{\lambda}, ..., s_n^{\lambda})

    :math:`\oplus` is the Aitchison addition, defined as:

    .. math::

       s \oplus t =
       \frac{1}{\sum_{i=1}^{n} s_i t_i}
       (s_1 t_1, s_2 t_2, ..., s_n t_n)

    :math:`\lambda` is a mixing coefficient drawn from a beta distribution:

    .. math::

       \lambda \sim \mathrm{Beta}(\alpha, \alpha)

    The label :math:`y` is computed as the linear combination of the labels of the two
    samples (:math:`y_1` and :math:`y_2`):

    .. math::

       y = \lambda \cdot y_1 + (1 - \lambda) \cdot y_2

    By mixing the counts of two samples, Aitchison mixup preserves the compositional
    nature of the data, and the sum-to-one property.

    Examples
    --------
    >>> import numpy as np
    >>> from skbio.table import aitchison_mixup
    >>> matrix = np.arange(40).reshape(4, 10)
    >>> labels = np.array([0, 1, 0, 1])
    >>> aug_matrix, aug_labels = aitchison_mixup(matrix, n=5, labels=labels)
    >>> print(aug_matrix.shape)
    (5, 10)
    >>> print(aug_labels.shape)
    (5, 2)

    References
    ----------
    .. [1] Gordon-Rodriguez, E., Quinn, T., & Cunningham, J. P. (2022). Data
       augmentation for compositional data: Advancing predictive models of the
       microbiome. Advances in Neural Information Processing Systems, 35,
       20551-20565.

    """
    rng = get_rng(seed)
    xp, dev, matrix, labels, pairs, _ = _format_input(
        table, labels, intra_class, normalize
    )
    pairs_sel = pairs[rng.integers(0, len(pairs), size=n)]

    # Draw mixing coefficients (lambda) from a beta distribution.
    f_dtype = _float_dtype(xp, matrix, dev)
    lams = xp.asarray(rng.beta(alpha, alpha, size=(n, 1)), dtype=f_dtype, device=dev)

    # Collect paired sample data to mix.
    idx1 = xp.asarray(pairs_sel[:, 0], device=dev)
    idx2 = xp.asarray(pairs_sel[:, 1], device=dev)
    x1 = xp.astype(matrix[idx1], f_dtype)
    x2 = xp.astype(matrix[idx2], f_dtype)

    # Perform Aitchison scalar multiplication on each side of mixture.
    s1 = _aitchison_multiply(x1, lams)
    s2 = _aitchison_multiply(x2, 1.0 - lams)

    # Perform Aitchison addition to mix the two sides.
    aug_matrix = _aitchison_add(s1, s2)

    aug_labels = _make_aug_labels(xp, dev, labels, pairs_sel, lams, intra_class)
    return _format_output(xp, aug_matrix, aug_labels, matrix, labels, append)


@array_api_doc(
    backends=["numpy", "cupy", "torch", "jax"],
    devices=["cpu", "gpu"],
)
def compos_cutmix(
    table: TableLike,
    n: int,
    labels: NDArray | None = None,
    normalize: bool = True,
    append: bool = False,
    seed: SeedLike | None = None,
) -> tuple[NDArray, NDArray | None]:
    r"""Data augmentation by compositional cutmix.

    This function requires the data to be compositional (values per sample sum to one).
    If not, the function will automatically normalize them prior to augmentation.

    Parameters
    ----------
    table : table_like of shape (n_samples, n_features)
        Input data table to be augmented.
    n : int
        Number of synthetic samples to generate.
    labels : array_like of shape (n_samples,) or (n_samples, n_classes), optional
        Class labels for the data. Accepts either indices (1-D) or one-hot encoded
        labels (2-D).
    normalize : bool, optional
        If True (default), and the input is not already compositional, scikit-bio's
        :func:`~skbio.stats.composition.closure` function will be called, ensuring
        values for each sample add up to 1.
    append : bool, optional
        If True, the returned data include both the original and synthetic samples. If
        False (default), only the synthetic samples are returned.
    seed : int, Generator or RandomState, optional
        A user-provided random seed or random generator instance. See
        :func:`details <skbio.util.get_rng>`.

        .. note::
           This function does not have the ``intra_class`` parameter, as it always
           operates in intra-class mode in order to preserve the compositional
           structure within classes.

    See Also
    --------
    mixup
    aitchison_mixup

    Returns
    -------
    aug_matrix : ndarray of shape (n, n_features)
        Augmented data matrix.
    aug_labels : ndarray of shape (n, n_classes), optional
        Augmented class labels in one-hot encoded format. Available if ``labels`` are
        provided. One can call ``aug_labels.argmax(axis=1)`` to get class indices.

    Notes
    -----
    The compositional cutmix method was described in [1]_.

    This method randomly selects values from one of a pair of samples to generate
    a new sample. It has four steps:

    1. Draw a mixing coefficient :math:`\lambda` from a uniform distribution:

    .. math::

       \lambda \sim U(0, 1)

    2. Draw a binary selector :math:`I` for each feature from a Bernoulli distribution:

    .. math::

       I \sim \mathrm{Bernoulli}(\lambda)

    3. For the :math:`i`-th feature, set the augmented value :math:`x_i` as from sample
       1 if :math:`I_i = 0` or from sample 2 if :math:`I_i = 1`.

    4. Normalize the augment sample such that it is compositional (sum-to-one).

    .. math::

       s = \frac{1}{\sum_{i=1}^{n} x_i} (x_1, x_2, ..., x_n)

    This method is applied separately to samples of each class. If ``labels`` is None,
    all samples will be considered as the same class, and ``aug_labels`` will be
    returned as None.

    Examples
    --------
    >>> import numpy as np
    >>> from skbio.table import compos_cutmix
    >>> matrix = np.arange(40).reshape(4, 10)
    >>> labels = np.array([0, 1, 0, 1])
    >>> aug_matrix, aug_labels = compos_cutmix(matrix, n=5, labels=labels)
    >>> print(aug_matrix.shape)
    (5, 10)
    >>> print(aug_labels.shape)
    (5, 2)

    References
    ----------
    .. [1] Gordon-Rodriguez, E., Quinn, T., & Cunningham, J. P. (2022). Data
       augmentation for compositional data: Advancing predictive models of the
       microbiome. Advances in Neural Information Processing Systems, 35,
       20551-20565.

    """
    rng = get_rng(seed)
    xp, dev, matrix, labels, pairs, _ = _format_input(table, labels, True, normalize)
    pairs_sel = pairs[rng.integers(0, len(pairs), size=n)]

    # Draw binary gates to control the choice between samples 1 and 2 per feature.
    probs = rng.uniform(0, 1, size=(n, 1))
    gates_np = rng.binomial(1, probs, size=(n, matrix.shape[1])).astype(bool)
    gates = xp.asarray(gates_np, dtype=xp.bool, device=dev)

    # Mix sample pairs based on binary gates.
    idx1 = xp.asarray(pairs_sel[:, 0], device=dev)
    idx2 = xp.asarray(pairs_sel[:, 1], device=dev)
    aug_matrix = xp.where(gates, matrix[idx1], matrix[idx2])

    # Normalize synthetic samples (although original samples are compositional,
    # synthetic ones at this point are not, so they need to be normalized).
    aug_matrix = closure(aug_matrix)

    aug_labels = labels[idx1] if labels is not None else None
    return _format_output(xp, aug_matrix, aug_labels, matrix, labels, append)


def _indices_under_bptree(
    tree: BPTree, taxon_map: dict[str, int]
) -> tuple[list[dict[int, None]], set[str]]:
    """Collect feature indices descending from each internal node of a BPTree."""
    bp = _to_numpy(tree.data)
    names = tree.names
    seen: set[str] = set()
    res: list[dict[int, None]] = []
    stack: list[list] = []
    for i in range(int(bp.shape[0])):
        if bp[i]:
            stack.append([i, [], False])
        else:
            open_pos, lst, has_child = stack.pop()
            if has_child:
                if lst:
                    res.append(dict.fromkeys(lst))
            else:
                taxon = names[open_pos]
                if taxon in taxon_map:
                    lst = [taxon_map[taxon]]
                    seen.add(taxon)
            if stack:
                stack[-1][2] = True
                if lst:
                    stack[-1][1].extend(lst)
    return res, seen


def _indices_under_nodes(
    tree: TreeNode | BPTree, taxa: Sequence | NDArray
) -> list[dict[int, None]]:
    """Pre-compute feature indices descending from each node.

    Parameters
    ----------
    tree : TreeNode or BPTree
        Reference tree.
    taxa : sequence of str
        Taxa (tip names) corresponding to feature indices.

    Returns
    -------
    list of dict of {int: None}
        Feature indices descending from each node.

    Raises
    ------
    ValueError
        If there are duplicate taxa.
    ValueError
        If some taxa are not present as tip names in the tree.

    See Also
    --------
    skbio.tree._utils._validate_taxa_and_tree

    Notes
    -----
    Only internal nodes with at least one descending feature are included.

    This function does not ensure all tip names in the tree are unique.

    The output is a list of dicts instead of just list of lists. The reason is
    explained in the inline comments of `phylomix`.

    """
    n_taxa = len(taxa)
    taxon_map = {taxon: i for i, taxon in enumerate(taxa)}
    if len(taxon_map) < n_taxa:
        raise ValueError("All taxa must be unique.")

    if isinstance(tree, BPTree):
        res, seen = _indices_under_bptree(tree, taxon_map)
    else:
        seen = set()
        seen_add = seen.add
        res = []
        res_append = res.append
        dict_fromkeys = dict.fromkeys

        for node in tree.postorder(include_self=True):
            if node.children:
                lst = []
                for child in node.children:
                    lst.extend(child._taxa)
                    del child._taxa
                node._taxa = lst
                if lst:
                    res_append(dict_fromkeys(lst))
            else:
                if (taxon := node.name) in taxon_map:
                    node._taxa = [taxon_map[taxon]]
                    seen_add(taxon)
                else:
                    node._taxa = []
        del tree._taxa

    if missing := n_taxa - len(seen):
        raise ValueError(f"{missing} taxa are not present as tip names in the tree.")

    return res


def _sample_phylomix_mask(
    rng: np.random.Generator,
    node_indices: list[dict[int, None]],
    lams: NDArray,
    n_taxa: int,
) -> NDArray:
    """Sample boolean feature-selection mask of shape (n, n_taxa)."""
    n = len(lams)
    n_nodes = len(node_indices)
    sel_mask = np.zeros((n, n_taxa), dtype=bool)
    for k, lam in enumerate(lams):
        n_selected = int(np.ceil((1.0 - lam) * n_taxa))
        it = iter(rng.permutation(n_nodes))
        selected: dict[int, None] = {}
        while len(selected) < n_selected:
            selected.update(node_indices[next(it)])
        sel_arr = np.fromiter(selected.keys(), dtype=np.intp)
        sel_arr = rng.permutation(sel_arr)[:n_selected]
        sel_mask[k, sel_arr] = True
    return sel_mask


@array_api_doc(
    backends=["numpy", "cupy", "torch", "jax"],
    devices=["cpu", "gpu"],
)
def phylomix(
    table: TableLike,
    n: int,
    tree: TreeNode | BPTree,
    taxa: ArrayLike | None = None,
    labels: NDArray | None = None,
    intra_class: bool = False,
    alpha: float = 2.0,
    append: bool = False,
    seed: SeedLike | None = None,
) -> tuple[StdArray, StdArray | None]:
    r"""Data augmentation by PhyloMix.

    Parameters
    ----------
    table : table_like of shape (n_samples, n_features)
        Input data table to be augmented.
    n : int
        Number of synthetic samples to generate.
    tree : TreeNode or BPTree
        Tree structure modeling the relationships between features.

        .. versionchanged:: 0.7.5
            Can also accept a :class:`~skbio.tree.BPTree`.

    taxa : array_like of shape (n_features,), optional
        Taxa (tip names) in ``tree`` corresponding to individual features. Can be
        omitted if ``table`` already contains feature IDs that are taxa. Otherwise
        they need to be explicitly provided. Should be a subset of taxa in the tree.
    labels : array_like of shape (n_samples,) or (n_samples, n_classes), optional
        Class labels for the data. Accepts either indices (1-D) or one-hot encoded
        labels (2-D).
    intra_class : bool, optional
        If ``True``, synthetic samples will be created by mixing samples within each
        class. If ``False`` (Default), any samples regardless of class can be mixed.
    alpha : float, optional
        Shape parameter of the beta distribution.
    append : bool, optional
        If True, the returned data include both the original and synthetic samples. If
        False (default), only the synthetic samples are returned.
    seed : int, Generator or RandomState, optional
        A user-provided random seed or random generator instance. See
        :func:`details <skbio.util.get_rng>`.

    Returns
    -------
    aug_matrix : ndarray of shape (n, n_features)
        Augmented data matrix.
    aug_labels : ndarray of shape (n, n_classes), optional
        Augmented class labels in one-hot encoded format. Available if ``labels`` are
        provided. One can call ``aug_labels.argmax(axis=1)`` to get class indices.

    Raises
    ------
    ValueError
        If taxa are unavailable.

    See Also
    --------
    mixup

    Notes
    -----
    The Phylomix method was described in [1]_.

    This method leverages phylogenetic relationships to guide data augmentation in
    microbiome and other omic data. By mixing the abundances of evolutionarily related
    taxa (tips of a selected node), Phylomix preserves the biological structure while
    introducing new synthetic samples.

    The selection of nodes follows a random sampling approach, where a subset of taxa
    is chosen based on a Beta-distributed mixing coefficient. This ensures that the
    augmented data maintains biologically meaningful compositional relationships.

    In the original paper, the authors assumed a bifurcated phylogenetic tree, but this
    implementation works with any tree structure. If desired, the user can bifurcate
    the tree using :meth:`~skbio.tree.TreeNode.bifurcate` before augmentation.

    Phylomix is particularly valuable for microbiome-trait association studies, where
    preserving phylogenetic similarity between related taxa is crucial for accurate
    downstream predictions. This approach helps address the common challenge of limited
    sample sizes in omic data studies.

    Examples
    --------
    >>> import numpy as np
    >>> from skbio.table import phylomix
    >>> from skbio.tree import TreeNode
    >>> matrix = np.arange(20).reshape(4, 5)
    >>> labels = np.array([0, 1, 0, 1])
    >>> tree = TreeNode.read(['(((a,b),c),(d,e));'])
    >>> taxa = ['a', 'b', 'c', 'd', 'e']
    >>> aug_matrix, aug_labels = phylomix(
    ...     matrix, n=5, tree=tree, taxa=taxa, labels=labels)
    >>> print(aug_matrix.shape)
    (5, 5)
    >>> print(aug_labels.shape)
    (5, 2)

    References
    ----------
    .. [1] Jiang, Y., Liao, D., Zhu, Q., & Lu, Y. Y. (2025). PhyloMix: Enhancing
       microbiome-trait association prediction through phylogeny-mixing augmentation.
       Bioinformatics, btaf014.

    """
    rng = get_rng(seed)
    xp, dev, matrix, labels, pairs, taxa = _format_input(
        table, labels, intra_class, taxa=taxa
    )
    if taxa is None:
        raise ValueError("Taxa must be included in table or explicitly provided.")
    n_taxa = len(taxa)

    pairs_sel = pairs[rng.integers(0, len(pairs), size=n)]

    # Pre-calculate feature indices descending from each node.
    node_indices = _indices_under_nodes(tree, taxa)

    # Draw mixing coefficients (lambda) from a beta distribution.
    lams_np = rng.beta(alpha, alpha, size=n)

    # Randomly shuffle about half of the pairs so left/right asymmetry is unbiased.
    gates = rng.random(n) < 0.5
    pairs_sel[gates] = pairs_sel[gates][:, ::-1]

    # Sample selected clade feature mask (n, n_taxa), then execute mixing in one
    # batched device pass without in-place array mutation (compatible with JAX/GPU).
    sel_mask_np = _sample_phylomix_mask(rng, node_indices, lams_np, n_taxa)
    mask = xp.asarray(sel_mask_np, dtype=xp.bool, device=dev)

    idx1 = xp.asarray(pairs_sel[:, 0], device=dev)
    idx2 = xp.asarray(pairs_sel[:, 1], device=dev)
    x1 = matrix[idx1]
    x2 = matrix[idx2]
    zero = xp.zeros((), dtype=matrix.dtype, device=dev)

    total1 = xp.sum(xp.where(mask, x1, zero), axis=1, keepdims=True)
    total2 = xp.sum(xp.where(mask, x2, zero), axis=1, keepdims=True)
    both_pos = (total1 > 0) & (total2 > 0)

    r_dtype = (
        matrix.dtype
        if xp.isdtype(matrix.dtype, "real floating")
        else xp.asarray(1.0, dtype=xp.float64, device=dev).dtype
    )
    t1_f = xp.astype(total1, r_dtype)
    t2_f = xp.astype(total2, r_dtype)
    safe_t2 = xp.where(both_pos, t2_f, xp.ones_like(t2_f))
    scaled_x2 = xp.astype(xp.astype(x2, r_dtype) * (t1_f / safe_t2), matrix.dtype)
    aug_matrix = xp.where(mask & both_pos, scaled_x2, x1)

    lams_xp = xp.asarray(
        lams_np.reshape(-1, 1), dtype=_float_dtype(xp, matrix, dev), device=dev
    )
    aug_labels = _make_aug_labels(xp, dev, labels, pairs_sel, lams_xp, intra_class)
    return _format_output(xp, aug_matrix, aug_labels, matrix, labels, append)
