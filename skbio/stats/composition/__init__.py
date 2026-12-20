r"""Composition Statistics (:mod:`skbio.stats.composition`)
=======================================================

.. currentmodule:: skbio.stats.composition

This module provides functions for compositional data analysis.

Many omics datasets are inherently compositional -- meaning that they are best
interpreted as proportions or percentages rather than absolute counts.

Formally, sample :math:`x` is a composition if :math:`\sum_{i=0}^D x_{i} = c`
and :math:`x_{i} > 0`, :math:`1 \leq i \leq D` and :math:`c` is a real-valued
constant and there are :math:`D` components (features) for this composition.
In this module :math:`c=1`. Compositional data can be analyzed using
**Aitchison geometry** [1]_.

However, in this framework, standard real Euclidean operations such as addition
and multiplication no longer apply. Only operations such as perturbation and
power can be used to manipulate this data.

This module allows two styles of manipulation of compositional data.
Compositional data can be analyzed using perturbation and power operations,
which can be useful for simulation studies. The alternative strategy is to
transform compositional data into the real space. Right now, the centre log
ratio transform (clr) and the isometric log ratio transform (ilr) [2]_ can be
used to accomplish this. This transform can be useful for performing standard
statistical methods such as parametric hypothesis testing, regression and more.

The major caveat of using this framework is dealing with zeros. In Aitchison
geometry, only compositions with non-zero components can be considered.
The multiplicative replacement technique [3]_ can be used to substitute these
zeros with small pseudocounts without introducing major distortions to the
data.


Differential abundance
----------------------

Statistical tests for the differential abundance (DA) of components among groups of
compositions.

.. autosummary::
   :toctree:

   ancom
   ancombc
   ancombc2
   dirmult_ttest
   dirmult_lme
   struc_zero

.. note::
   Differential abundance tests will be moved to a separate module ``differential`` in
   the next release of scikit-bio. The current location will be kept as an alias.


Test results
------------

.. autosummary::
   :toctree:

   ANCOMBCResult


.. _composition_p_adjust:

Multiple testing correction
---------------------------

The differential abundance tests correct their *p*-values for multiple comparisons
through the ``p_adjust`` parameter. A correction has two parts, and both determine
what the adjusted *p*-values (*q*-values) mean:

- The **method** turns the *p*-values of a family into adjusted *p*-values.
- The **testing family** is the set of *p*-values that are corrected together. Error
  is controlled across that set only. Therefore the same method does not give the
  same guarantee in analyses that define the family differently, and the family is
  not implied by the name of the method (see :ref:`Testing families
  <composition_p_adjust_family>`).

Methods
^^^^^^^

A method controls either the family wise error rate (FWER), which is the probability
of one or more false rejections, or the false discovery rate (FDR), which is the
expected proportion of false rejections among all rejections. They differ in the
dependence of the test statistics under which this control is proven:

.. list-table::
   :header-rows: 1
   :widths: 26 26 8 40

   * - Method
     - ``p_adjust``
     - Controls
     - Valid for
   * - Bonferroni
     - ``"bonf"``, ``"bonferroni"``
     - FWER
     - Any dependence.
   * - Holm (Holm-Bonferroni) [4]_
     - ``"holm"``, ``"holm-bonferroni"``
     - FWER
     - Any dependence. Never less powerful than Bonferroni.
   * - Šidák [5]_
     - ``"sidak"``
     - FWER
     - Independent test statistics, and certain positively dependent ones (Šidák's
       inequality). Slightly less conservative than Bonferroni.
   * - Holm-Šidák
     - ``"holm-sidak"``
     - FWER
     - As Šidák. Step-down version.
   * - Hochberg [6]_
     - ``"hochberg"``, ``"simes-hochberg"``
     - FWER
     - Independent test statistics, and positive dependence under which Simes'
       inequality holds [7]_, e.g., multivariate totally positive of order two
       (MTP2) distributions [8]_. Sharper than Holm.
   * - Hommel [9]_ [10]_
     - ``"hommel"``
     - FWER
     - As Hochberg. Exact closed testing with Simes' test, which makes it less
       conservative than Hochberg [11]_.
   * - Benjamini-Hochberg [12]_
     - ``"bh"``, ``"benjamini-hochberg"``
     - FDR
     - Independent test statistics, and test statistics with positive regression
       dependency [13]_.
   * - Benjamini-Yekutieli [13]_
     - ``"by"``, ``"benjamini-yekutieli"``
     - FDR
     - Any dependence, at the cost of a conservative factor (a harmonic number).
   * - Two-stage Benjamini-Hochberg [14]_
     - ``"fdr_tsbh"``
     - FDR
     - Independent test statistics, supported by simulation. Adaptive: depends on
       `alpha`.
   * - Two-stage Benjamini-Krieger-Yekutieli [15]_
     - ``"fdr_tsbky"``
     - FDR
     - Independent test statistics, proven. Adaptive: depends on `alpha`.
   * - Gavrilov-Benjamini-Sarkar [16]_
     - ``"fdr_gbs"``
     - FDR
     - Independent test statistics, proven. Adaptive step-down.
   * - Support line local FDR [17]_
     - ``"lfdr"``
     - Local FDR
     - Independent test statistics, with a non-increasing density of the *p*-values
       under the alternative. An estimate of the probability that a test is null
       given its own *p*-value, not an adjusted *p*-value; assumes that all tests may
       be null.

The adaptive methods (the last three FDR methods) estimate the number of true null
hypotheses from the data, and gain power when many hypotheses are false. The local FDR
estimates the density of the *p*-values instead, and is smaller for *p*-values in
regions where they are dense. Its values are not nested in the others: compare them
with the FDR level, but do not expect them to grow with the family size. A *p*-value of
zero has a local FDR of zero.

- **Names**: Method names are case-insensitive. The names and aliases of statsmodels'
  :func:`~statsmodels.stats.multitest.multipletests` are also accepted, such as
  "fdr_bh", "ho" and "fdr_2sbh". If ``p_adjust`` is None, no correction is performed.
- **Dependence on alpha**: The two-stage methods estimate the number of true null
  hypotheses by rejecting at an FDR level, which is the ``alpha`` of the analysis
  (``dirmult_ttest`` and ``dirmult_lme`` test at a fixed level of 0.05). Their
  adjusted *p*-values are specific to that level: compare them only with it, and
  recompute them if it changes. The other methods give the same adjusted *p*-values
  for any ``alpha``.
- **Missing values**: *p*-values that are NaN are left out of the family. They do not
  count toward its size, and their adjusted values remain NaN, except where noted
  below.
- **Computation**: A family of *n* *p*-values takes O(*n* log *n*) time (O(*n*) for
  Bonferroni and Šidák) and O(*n*) memory, which is dominated by sorting. This
  includes Hommel's procedure, for which an exact shortcut [11]_ replaces the
  quadratic time of the algorithm of R's ``p.adjust`` [10]_.

.. _composition_p_adjust_family:

Testing families
^^^^^^^^^^^^^^^^

Each analysis defines which *p*-values are corrected together:

.. list-table::
   :header-rows: 1
   :widths: 22 30 48

   * - Analysis
     - *p*-values
     - Family
   * - :func:`ancom`
     - Log ratio tests between all pairs of features: a features-by-features matrix,
       which is symmetric and has a zero diagonal.
     - The tests of one feature against all features, which is a row of the matrix.
       The diagonal (a feature against itself) is part of its row. Each pairwise
       test belongs to the rows of both features, which are corrected separately.
   * - :func:`ancombc`, :func:`ancombc2`
     - One test per feature and model coefficient, including the intercept.
     - The tests of one coefficient across all features. Coefficients that are not
       estimable enter as *p*-values of one.
   * - :meth:`ANCOMBCResult.global_test`, :meth:`ANCOMBCResult.trend_test`
     - One test per feature.
     - All features. Features with an invalid test are left out of the family and
       treated as nonsignificant.
   * - :meth:`ANCOMBCResult.pairwise_test`, :meth:`ANCOMBCResult.dunnett_test`
     - The comparisons between groups of each feature.
     - The comparisons of one feature, after screening the features with a global
       test. The family size is multiplied by the ratio of all features to the
       features that pass the screening (mixed directional FDR, mdFDR). This
       requires an FWER controlling method that accepts a non-integer number of
       tests: Bonferroni, Holm, Hochberg, Šidák or Holm-Šidák.
   * - :func:`dirmult_ttest`
     - One test per feature, of a single contrast.
     - All features.
   * - :func:`dirmult_lme`
     - One test per feature and model term, excluding the intercept.
     - The terms of one feature. Features are **not** corrected for each other. Terms
       that are not estimable are left out of the family.


Arithmetic operations
---------------------

Manipulate compositional data within the Aitchison space.

.. autosummary::
   :toctree:

   centralize
   closure
   inner
   perturb
   perturb_inv
   power


Log-ratio transformation
------------------------

Convert compositional data into log-ratio space to enable subsequent comparison
and statistical analysis.

.. autosummary::
   :toctree:

   alr
   alr_inv
   clr
   clr_inv
   rclr
   rclr_inv
   ilr
   ilr_inv

.. note::
   Arithmetic operations and log-ratio transformations support array formats compliant
   with the `Python array API standard <https://data-apis.org/array-api/latest/>`_
   without transition through NumPy. For example, they can directly consume and return
   GPU-resident PyTorch tensors.


Correlation analysis
--------------------

Measure the pairwise relationships of compositional data.

.. autosummary::
   :toctree:

   vlr
   pairwise_vlr


Zero handling
-------------

Replace zero values in compositional data with positive values, which is
necessary prior to logarithmic operations.

.. autosummary::
   :toctree:

   multi_replace


Basis construction
------------------

Generate basis vectors for compositional data via hierarchical partitioning, to
allow for decomposition and transformation, such as ilr transform.

.. autosummary::
   :toctree:

   sbp_basis
   tree_basis


References
----------
.. [1] V. Pawlowsky-Glahn, J. J. Egozcue, R. Tolosana-Delgado (2015),
   Modeling and Analysis of Compositional Data, Wiley, Chichester, UK

.. [2] J. J. Egozcue.,  "Isometric Logratio Transformations for
   Compositional Data Analysis" Mathematical Geology, 35.3 (2003)

.. [3] J. A. Martin-Fernandez,  "Dealing With Zeros and Missing Values in
   Compositional Data Sets Using Nonparametric Imputation",
   Mathematical Geology, 35.3 (2003)

.. [4] Holm, S. (1979). A simple sequentially rejective multiple test procedure.
   Scandinavian Journal of Statistics, 6(2), 65-70.

.. [5] Šidák, Z. (1967). Rectangular confidence regions for the means of multivariate
   normal distributions. Journal of the American Statistical Association, 62(318),
   626-633.

.. [6] Hochberg, Y. (1988). A sharper Bonferroni procedure for multiple tests of
   significance. Biometrika, 75(4), 800-802.

.. [7] Simes, R. J. (1986). An improved Bonferroni procedure for multiple tests of
   significance. Biometrika, 73(3), 751-754.

.. [8] Sarkar, S. K. (1998). Some probability inequalities for ordered MTP2 random
   variables: a proof of the Simes conjecture. The Annals of Statistics, 26(2),
   494-504.

.. [9] Hommel, G. (1988). A stagewise rejective multiple test procedure based on a
   modified Bonferroni test. Biometrika, 75(2), 383-386.

.. [10] Wright, S. P. (1992). Adjusted P-values for simultaneous inference.
   Biometrics, 48(4), 1005-1013.

.. [11] Meijer, R. J., Krebs, T. J. P., & Goeman, J. J. (2019). Hommel's procedure in
   linear time. Biometrical Journal, 61(1), 73-82.

.. [12] Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: a
   practical and powerful approach to multiple testing. Journal of the Royal
   Statistical Society: Series B, 57(1), 289-300.

.. [13] Benjamini, Y., & Yekutieli, D. (2001). The control of the false discovery rate
   in multiple testing under dependency. The Annals of Statistics, 29(4), 1165-1188.

.. [14] Benjamini, Y., & Hochberg, Y. (2000). On the adaptive control of the false
   discovery rate in multiple testing with independent statistics. Journal of
   Educational and Behavioral Statistics, 25(1), 60-83.

.. [15] Benjamini, Y., Krieger, A. M., & Yekutieli, D. (2006). Adaptive linear
   step-up procedures that control the false discovery rate. Biometrika, 93(3),
   491-507.

.. [16] Gavrilov, Y., Benjamini, Y., & Sarkar, S. K. (2009). An adaptive step-down
   procedure with proven FDR control under independence. The Annals of Statistics,
   37(2), 619-629.

.. [17] Soloff, J. A., Xiang, D., & Fithian, W. (2024). The edge of discovery:
   Controlling the local false discovery rate at the margin. The Annals of Statistics,
   52(2), 580-601.

"""  # noqa: D205, D415

# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from ._base import (
    centralize,
    closure,
    inner,
    perturb,
    perturb_inv,
    power,
    alr,
    alr_inv,
    clr,
    clr_inv,
    rclr,
    rclr_inv,
    ilr,
    ilr_inv,
    vlr,
    pairwise_vlr,
    multi_replace,
    sbp_basis,
    tree_basis,
)
from ._ancom import ancom

from ._ancombc import ancombc, ancombc2, struc_zero, ANCOMBCResult
from ._dirmult import dirmult_ttest, dirmult_lme

__all__ = [
    "centralize",
    "closure",
    "inner",
    "perturb",
    "perturb_inv",
    "power",
    "alr",
    "alr_inv",
    "clr",
    "clr_inv",
    "rclr",
    "rclr_inv",
    "ilr",
    "ilr_inv",
    "vlr",
    "pairwise_vlr",
    "multi_replace",
    "sbp_basis",
    "tree_basis",
    "ancom",
    "ancombc",
    "struc_zero",
    "dirmult_ttest",
    "dirmult_lme",
]
