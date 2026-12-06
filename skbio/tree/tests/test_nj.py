# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import hashlib
import io
import os
import subprocess
import sys
from unittest import TestCase, main, mock, skipIf

import numpy as np
import numpy.testing as npt

from skbio import DistanceMatrix, TreeNode, get_config, set_config
from skbio.stats.distance import DistanceMatrixError
from skbio.util import get_data_path, numba_code
from skbio.util._array import _to_numpy
from skbio.util._testing import ArrayAPITestMixin, array_backends
from skbio.tree import bionj, nj
from skbio.tree._c_nj import (
    _get_num_threads,
    nj_minq_cy,
    nj_minq_cy_p,
    nj_reduce_cy,
)
from skbio.tree._nj import (
    NUMBA_AVAILABLE,
    _agglomerate,
    _bionj,
    _bionj_reduce,
    _bionj_weights,
    _nj,
    _nj_minq_xp,
    _nj_reduce,
    _resolve_nj_engine,
    _tree_from_linkmat,
)


class NjTests(TestCase):

    def setUp(self):
        data1 = [[0,  5,  9,  9,  8],
                 [5,  0, 10, 10,  9],
                 [9, 10,  0,  8,  7],
                 [9, 10,  8,  0,  3],
                 [8,  9,  7,  3,  0]]
        ids1 = list('abcde')
        self.dm1 = DistanceMatrix(data1, ids1)
        self.dm1_condensed = DistanceMatrix(self.dm1, condensed=True)
        # this newick string was confirmed against http://www.trex.uqam.ca/
        # which generated the following (isomorphic) newick string:
        # (d:2.0000,e:1.0000,(c:4.0000,(a:2.0000,b:3.0000):3.0000):2.0000);
        self.expected1_str = ("(d:2.000000, (c:4.000000, (b:3.000000,"
                              " a:2.000000):3.000000):2.000000, e:1.000000);")
        self.expected1_TreeNode = TreeNode.read(
                io.StringIO(self.expected1_str))

        # this example was pulled from the Phylip manual
        # https://phylipweb.github.io/phylip/doc/neighbor.html
        data2 = [[0.0000, 1.6866, 1.7198, 1.6606, 1.5243, 1.6043, 1.5905],
                 [1.6866, 0.0000, 1.5232, 1.4841, 1.4465, 1.4389, 1.4629],
                 [1.7198, 1.5232, 0.0000, 0.7115, 0.5958, 0.6179, 0.5583],
                 [1.6606, 1.4841, 0.7115, 0.0000, 0.4631, 0.5061, 0.4710],
                 [1.5243, 1.4465, 0.5958, 0.4631, 0.0000, 0.3484, 0.3083],
                 [1.6043, 1.4389, 0.6179, 0.5061, 0.3484, 0.0000, 0.2692],
                 [1.5905, 1.4629, 0.5583, 0.4710, 0.3083, 0.2692, 0.0000]]
        ids2 = ["Bovine", "Mouse", "Gibbon", "Orang", "Gorilla", "Chimp",
                "Human"]
        self.dm2 = DistanceMatrix(data2, ids2)
        self.expected2_str = ("(Mouse:0.76891, (Gibbon:0.35793, (Orang:0.28469"
                              ", (Gorilla:0.15393, (Chimp:0.15167, Human:0.117"
                              "53):0.03982):0.02696):0.04648):0.42027, Bovine:"
                              "0.91769);")
        self.expected2_TreeNode = TreeNode.read(
                io.StringIO(self.expected2_str))

        data3 = [[0, 5, 4, 7, 6, 8],
                 [5, 0, 7, 10, 9, 11],
                 [4, 7, 0, 7, 6, 8],
                 [7, 10, 7, 0, 5, 8],
                 [6, 9, 6, 5, 0, 8],
                 [8, 11, 8, 8, 8, 0]]
        ids3 = map(str, range(6))
        self.dm3 = DistanceMatrix(data3, ids3)
        self.expected3_str = ("((((0:1.000000,1:4.000000):1.000000,2:2.000000"
                              "):1.250000,5:4.750000):0.750000,3:2.750000,4:2."
                              "250000);")
        self.expected3_TreeNode = TreeNode.read(
                io.StringIO(self.expected3_str))

        # this dm can yield negative branch lengths for nj
        data4 = [[0,  5,  9,  9,  800],
                 [5,  0, 10, 10,  9],
                 [9, 10,  0,  8,  7],
                 [9, 10,  8,  0,  3],
                 [800,  9,  7,  3,  0]]
        ids4 = list('abcde')
        self.dm4 = DistanceMatrix(data4, ids4)

    def test_nj_dm1(self):
        actual_TreeNode = nj(self.dm1)
        self.assertAlmostEqual(actual_TreeNode.compare_cophenet(
            self.expected1_TreeNode), 0.0)

    def test_nj_dm1_condensed(self):
        actual_TreeNode = nj(self.dm1_condensed)
        self.assertAlmostEqual(actual_TreeNode.compare_cophenet(
            self.expected1_TreeNode), 0.0)

    def test_nj_dm2(self):
        actual_TreeNode = nj(self.dm2)
        self.assertAlmostEqual(actual_TreeNode.compare_cophenet(
            self.expected2_TreeNode), 0.0)

    def test_nj_dm3(self):
        actual_TreeNode = nj(self.dm3)
        self.assertAlmostEqual(actual_TreeNode.compare_cophenet(
            self.expected3_TreeNode), 0.0)

    def test_nj_real(self):
        dm = DistanceMatrix.read(get_data_path("mp100.phy"))
        obs = nj(dm, neg_as_zero=False)
        exp = TreeNode.read(get_data_path("mp100.nj.nwk"))
        self.assertEqual(obs.compare_rfd(exp), 0.0)
        self.assertAlmostEqual(obs.compare_cophenet(exp), 0.0)

    def test_nj_inplace(self):
        dm = self.dm3.copy()
        obs = nj(dm)
        exp = self.expected3_TreeNode
        self.assertAlmostEqual(obs.compare_cophenet(exp), 0.0)
        npt.assert_almost_equal(dm.data, self.dm3.data)

        obs = nj(dm, inplace=True)
        self.assertAlmostEqual(obs.compare_cophenet(exp), 0.0)
        with self.assertRaises(AssertionError):
            npt.assert_almost_equal(dm.data, self.dm3.data)

    def test_nj_floating(self):
        dm = self.dm3.copy()
        exp = nj(dm)
        dm._data = dm._data.astype("float64")
        obs = nj(dm)
        self.assertAlmostEqual(obs.compare_cophenet(exp), 0.0)
        dm._data = dm._data.astype("float32")
        obs = nj(dm)
        self.assertAlmostEqual(obs.compare_cophenet(exp), 0.0)
        dm._data = dm._data.astype("int32")
        with self.assertRaises(TypeError):
            _ = nj(dm)

    def test_nj_zero_branch_length(self):
        # no nodes have negative branch length when we disallow negative
        # branch length. self is excluded as branch length is None
        tree = nj(self.dm4)
        for n in tree.postorder(include_self=False):
            self.assertTrue(n.length >= 0)
        # only tips associated with the large distance in the input
        # have positive branch lengths when we allow negative branch
        # length
        tree = nj(self.dm4, neg_as_zero=False)
        self.assertTrue(tree.find('a').length > 0)
        self.assertTrue(tree.find('b').length < 0)
        self.assertTrue(tree.find('c').length < 0)
        self.assertTrue(tree.find('d').length < 0)
        self.assertTrue(tree.find('e').length > 0)

        # deprecated functionality
        with self.assertWarns(DeprecationWarning):
            t2 = nj(self.dm4, disallow_negative_branch_length=False)
        self.assertAlmostEqual(tree.compare_cophenet(t2), 0.0)

    def test_nj_trivial(self):
        data = [[0, 3, 2],
                [3, 0, 3],
                [2, 3, 0]]
        dm = DistanceMatrix(data, list('abc'))
        exp = TreeNode.read(["(b:2.000000, a:1.000000, c:1.000000);"])
        self.assertAlmostEqual(nj(dm).compare_cophenet(exp), 0.0)

        # deprecated functionality
        with self.assertWarns(DeprecationWarning):
            self.assertEqual(nj(dm, result_constructor=str), "(a:1.0,b:2.0,c:1.0);\n")

    def test_nj_error(self):
        data = [[0, 3],
                [3, 0]]
        dm = DistanceMatrix(data, list('ab'))
        self.assertRaises(ValueError, nj, dm)

    def test_tree_from_linkmat(self):
        taxa = ['human', 'chimp', 'monkey', 'pig', 'mouse', 'rat', 'chicken']
        lm = [
            [5, 4, 0.065041, 0.060976],   # rat, mouse
            [6, 7, 0.457317, 0.229675],   # chicken, rat-mouse
            [3, 8, 0.161924, 0.050474],   # pig, chicken-rat-mouse
            [2, 9, 0.018293, 0.162602],   # monkey, pig-...-mouse
            [10, 1, 0.006098, 0.001016],  # chimp, monkey-...-mouse
            [0, 11, 0.003049, 0.0],       # human, chimp-...-mouse
        ]
        obs = str(_tree_from_linkmat(lm, taxa, rooted=True))
        exp = ("(human:0.003049,((monkey:0.018293,(pig:0.161924,(chicken:0.457317,"
               "(rat:0.065041,mouse:0.060976):0.229675):0.050474):0.162602):0.006098,"
               "chimp:0.001016):0.0);\n")
        self.assertEqual(str(obs), exp)
        obs = str(_tree_from_linkmat(lm, taxa, rooted=False))
        exp = ("(human:0.003049,(monkey:0.018293,(pig:0.161924,(chicken:0.457317,"
               "(rat:0.065041,mouse:0.060976):0.229675):0.050474):0.162602):0.006098,"
               "chimp:0.001016);\n")
        self.assertEqual(str(obs), exp)


def _random_additive_tree(n, seed):
    r"""Generate a random unrooted binary tree with positive branch lengths.

    Start from a 3-tip star, then insert each subsequent tip on a randomly
    chosen branch, splitting that branch's length at a random point. The
    resulting tree's cophenetic distances are additive by construction.

    The random generator call sequence determines the tree, so a fixed seed
    yields a fixed tree.
    """
    rng = np.random.default_rng(seed)
    root = TreeNode()
    root.extend(TreeNode(name=str(i), length=rng.uniform(0.1, 1.0)) for i in range(3))
    for i in range(3, n):
        branches = [x for x in root.traverse() if x is not root]
        u = branches[int(rng.integers(len(branches)))]
        p = u.parent
        L = u.length
        cut = rng.uniform(0.05, 0.95) * L
        m = TreeNode(length=cut)
        p.remove(u)
        p.append(m)
        m.append(u)
        u.length = L - cut
        m.append(TreeNode(name=str(i), length=rng.uniform(0.1, 1.0)))
    return root


def _near_tie_matrix(delta):
    r"""5x5 matrix whose two best Q values differ by ``2 * delta``.

    Distances: d(0,1)=1, d(0,2)=1+delta, d(1,2)=7, d(3,4)=4, and all remaining
    cross distances are 5. With five taxa, Q(0,1) = -27-delta and
    Q(0,2) = -27+delta, while the next-best pair (3,4) has Q = -26, so the
    selection is decided by the sign of delta alone. The matrix is not a
    metric (e.g., d(1,2) > d(1,0) + d(0,2)); it is a synthetic probe for the
    sensitivity of pair selection to sub-ulp perturbations.
    """
    return np.array([
        [0.0, 1.0, 1.0 + delta, 5.0, 5.0],
        [1.0, 0.0, 7.0, 5.0, 5.0],
        [1.0 + delta, 7.0, 0.0, 5.0, 5.0],
        [5.0, 5.0, 5.0, 0.0, 4.0],
        [5.0, 5.0, 5.0, 4.0, 0.0],
    ])


class NjLinkageTests(TestCase):
    r"""Pin the exact linkage matrices produced by the current NJ implementation.

    These tests preserve the reference output of the unmodified implementation
    for deterministic examples, at full floating-point precision, including the
    join order (cluster indices) and the branch lengths. They are regression
    guards for optimization work: any change to pair selection, the update
    arithmetic, or the join order that alters a single value of the linkage
    matrix fails here and must be reviewed deliberately, rather than passing
    silently behind a tree-level comparison.

    Note the linkage matrix stores cluster indices as floating-point values in
    the distance matrix's dtype (see ``_nj``).
    """

    def setUp(self):
        # 4-taxon additive example: (a:1, b:2, (c:4, d:5):3)
        self.f4 = [[0, 3, 8, 9],
                   [3, 0, 9, 10],
                   [8, 9, 0, 9],
                   [9, 10, 9, 0]]
        self.dm1 = [[0,  5,  9,  9,  8],
                    [5,  0, 10, 10,  9],
                    [9, 10,  0,  8,  7],
                    [9, 10,  8,  0,  3],
                    [8,  9,  7,  3,  0]]
        self.dm2 = [[0.0000, 1.6866, 1.7198, 1.6606, 1.5243, 1.6043, 1.5905],
                    [1.6866, 0.0000, 1.5232, 1.4841, 1.4465, 1.4389, 1.4629],
                    [1.7198, 1.5232, 0.0000, 0.7115, 0.5958, 0.6179, 0.5583],
                    [1.6606, 1.4841, 0.7115, 0.0000, 0.4631, 0.5061, 0.4710],
                    [1.5243, 1.4465, 0.5958, 0.4631, 0.0000, 0.3484, 0.3083],
                    [1.6043, 1.4389, 0.6179, 0.5061, 0.3484, 0.0000, 0.2692],
                    [1.5905, 1.4629, 0.5583, 0.4710, 0.3083, 0.2692, 0.0000]]
        self.dm3 = [[0, 5, 4, 7, 6, 8],
                    [5, 0, 7, 10, 9, 11],
                    [4, 7, 0, 7, 6, 8],
                    [7, 10, 7, 0, 5, 8],
                    [6, 9, 6, 5, 0, 8],
                    [8, 11, 8, 8, 8, 0]]
        self.dm4 = [[0,  5,  9,  9,  800],
                    [5,  0, 10, 10,  9],
                    [9, 10,  0,  8,  7],
                    [9, 10,  8,  0,  3],
                    [800,  9,  7,  3,  0]]

    def test_linkage_trivial(self):
        # 3 taxa: a single star; the final row attaches the trifurcation root
        obs = _nj(np.array([[0, 3, 2], [3, 0, 3], [2, 3, 0]], dtype=float))
        npt.assert_array_equal(obs, [
            [1.0, 2.0, 2.0, 1.0],
            [0.0, 3.0, 1.0, 0.0]])

    def test_linkage_additive4(self):
        # additive input: branch lengths are recovered exactly (1, 2, 5, 4, 3)
        obs = _nj(np.array(self.f4, dtype=float))
        npt.assert_array_equal(obs, [
            [0.0, 1.0, 1.0, 2.0],
            [3.0, 2.0, 5.0, 4.0],
            [4.0, 5.0, 3.0, 0.0]])

    def test_linkage_dm1(self):
        obs = _nj(np.array(self.dm1, dtype=float))
        npt.assert_array_equal(obs, [
            [0.0, 1.0, 2.0, 3.0],
            [5.0, 2.0, 3.0, 4.0],
            [4.0, 3.0, 1.0, 2.0],
            [6.0, 7.0, 2.0, 0.0]])

    def test_linkage_dm2(self):
        obs = _nj(np.array(self.dm2, dtype=float))
        exp = np.array([
            [0.0, 1.0, 0.91769, 0.76891],
            [7.0, 2.0, 0.42026875, 0.35793125],
            [6.0, 5.0, 0.117525, 0.151675],
            [9.0, 4.0, 0.03981875, 0.15393125],
            [10.0, 3.0, 0.02695625, 0.28469375],
            [8.0, 11.0, 0.04648125, 0.0]])
        npt.assert_array_equal(obs[:, :2], exp[:, :2])
        npt.assert_allclose(obs[:, 2:], exp[:, 2:], rtol=1e-13, atol=1e-13)

    def test_linkage_dm3(self):
        obs = _nj(np.array(self.dm3, dtype=float))
        npt.assert_array_equal(obs, [
            [0.0, 1.0, 1.0, 4.0],
            [6.0, 2.0, 1.0, 2.0],
            [7.0, 5.0, 1.25, 4.75],
            [3.0, 4.0, 2.75, 2.25],
            [8.0, 9.0, 0.75, 0.0]])

    def test_linkage_dm4_negative_branches(self):
        # the huge distance drives negative raw branch lengths; the linkage
        # matrix keeps them (clipping to zero happens at tree construction)
        obs = _nj(np.array(self.dm4, dtype=float))
        npt.assert_array_equal(obs, [
            [0.0, 1.0, 134.0, -129.0],
            [5.0, 2.0, 102.0, -95.0],
            [4.0, 3.0, 100.0, -97.0],
            [6.0, 7.0, 101.0, 0.0]])


class NjTieTests(TestCase):
    r"""Tie-breaking and degenerate-input behavior of the current implementation.

    Pair selection scans the upper triangle in row-major order and keeps the
    first strict minimum, so exact ties resolve to the lexicographically first
    (i, j). Near ties probe the floating-point noise floor: whether a sub-ulp
    perturbation of one distance flips the selection depends on the exact
    rounding of the Q comparison as performed by the Cython kernel, so the
    observed outcomes are pinned as-is. Any optimization that changes the
    arithmetic of the Q comparison (e.g., scaling the row sums) must reproduce
    these pins or justify the difference explicitly.
    """

    def test_exact_tie_all_equal(self):
        # every pair ties; each merge recreates the same situation
        dm = np.full((5, 5), 2.0)
        np.fill_diagonal(dm, 0.0)
        self.assertEqual(nj_minq_cy(dm, dm.sum(axis=0)), (0, 1))
        npt.assert_array_equal(_nj(dm), [
            [0.0, 1.0, 1.0, 1.0],
            [5.0, 4.0, 0.0, 1.0],
            [3.0, 2.0, 1.0, 1.0],
            [6.0, 7.0, 0.0, 0.0]])

    def test_exact_tie_two_blocks(self):
        # two identical blocks: (0,1) and (2,3) both have Q = -32; the block
        # structure makes Q independent of the within-block distance (1 vs 2),
        # so the tie is mathematical, not accidental
        dm = np.array([[0, 1, 8, 8],
                       [1, 0, 8, 8],
                       [8, 8, 0, 2],
                       [8, 8, 2, 0]], dtype=float)
        self.assertEqual(nj_minq_cy(dm, dm.sum(axis=0)), (0, 1))
        npt.assert_array_equal(_nj(dm), [
            [0.0, 1.0, 0.5, 0.5],
            [3.0, 2.0, 1.0, 1.0],
            [4.0, 5.0, 6.5, 0.0]])

    def test_near_tie_clear(self):
        # a perturbation much larger than rounding noise decides the winner:
        # positive delta favors (0,1), negative delta favors (0,2)
        obs_pos = _nj(_near_tie_matrix(1e-9))
        exp_pos = np.array([
            [0.0, 1.0, -0.4999999998333333, 1.4999999998333333],
            [5.0, 2.0, 1.50000000025, 2.00000000025],
            [4.0, 3.0, 2.0, 2.0],
            [6.0, 7.0, 0.99999999975, 0.0]])
        npt.assert_array_equal(obs_pos[:, :2], exp_pos[:, :2])
        npt.assert_allclose(obs_pos[:, 2:], exp_pos[:, 2:], rtol=1e-13, atol=1e-13)

        obs_neg = _nj(_near_tie_matrix(-1e-9))
        exp_neg = np.array([
            [0.0, 2.0, -0.5000000005, 1.4999999995],
            [5.0, 1.0, 1.5000000005, 2.0],
            [3.0, 4.0, 2.0, 2.0],
            [6.0, 7.0, 1.0, 0.0]])
        npt.assert_array_equal(obs_neg[:, :2], exp_neg[:, :2])
        npt.assert_allclose(obs_neg[:, 2:], exp_neg[:, 2:], rtol=1e-13, atol=1e-13)

    def test_near_tie_ulp(self):
        # at the float64 noise floor: one ulp of d(0,2) is absorbed by the
        # rounding of the Q comparison, and the exact tie resolves to (0,1);
        # two ulps survive and flip the selection to (0,2)
        tie = np.array([
            [0.0, 1.0, -0.5, 1.5],
            [5.0, 2.0, 1.5, 2.0],
            [4.0, 3.0, 2.0, 2.0],
            [6.0, 7.0, 1.0, 0.0]])
        for delta in (0.0, 2**-52, -(2**-52)):
            dm = _near_tie_matrix(delta)
            self.assertEqual(nj_minq_cy(dm, dm.sum(axis=0)), (0, 1))
            obs = _nj(dm)
            npt.assert_array_equal(obs[:, :2], tie[:, :2])
            npt.assert_allclose(obs[:, 2:], tie[:, 2:], rtol=1e-13, atol=1e-13)
        dm = _near_tie_matrix(-(2**-51))
        self.assertEqual(nj_minq_cy(dm, dm.sum(axis=0)), (0, 2))
        obs = _nj(dm)
        exp = np.array([
            [0.0, 2.0, -0.5, 1.5],
            [5.0, 1.0, 1.5, 2.0],
            [3.0, 4.0, 2.0, 2.0],
            [6.0, 7.0, 1.0, 0.0]])
        npt.assert_array_equal(obs[:, :2], exp[:, :2])
        npt.assert_allclose(obs[:, 2:], exp[:, 2:], rtol=1e-13, atol=1e-13)

    def test_near_tie_float32(self):
        # same probe in float32, where one ulp of 1.0 is ~1.2e-7: the
        # single-ulp perturbations are absorbed (tie -> (0,1)), the ~1e-6
        # ones survive and can flip the selection to (0,2)
        for delta, expected in ((2**-23, (0, 1)), (-(2**-23), (0, 1)),
                                (1e-6, (0, 1)), (-1e-6, (0, 2))):
            dm = _near_tie_matrix(delta).astype(np.float32)
            self.assertEqual(nj_minq_cy(dm, dm.sum(axis=0)), expected)
        npt.assert_array_equal(_nj(_near_tie_matrix(2**-23).astype(np.float32)), [
            [0.0, 1.0, -0.5, 1.5],
            [5.0, 2.0, 1.5, 2.0],
            [4.0, 3.0, 2.0, 2.0],
            [6.0, 7.0, 1.0, 0.0]])

    def test_exact_tie_float32(self):
        # the block tie in float32: halves are exact in binary floating point,
        # so the result matches the float64 behavior
        dm = np.array([[0, 1, 8, 8],
                       [1, 0, 8, 8],
                       [8, 8, 0, 2],
                       [8, 8, 2, 0]], dtype=np.float32)
        self.assertEqual(nj_minq_cy(dm, dm.sum(axis=0)), (0, 1))
        npt.assert_array_equal(_nj(dm), [
            [0.0, 1.0, 0.5, 0.5],
            [3.0, 2.0, 1.0, 1.0],
            [4.0, 5.0, 6.5, 0.0]])

    def test_zero_distances(self):
        # all-zero matrix: every pair ties at zero; all branch lengths vanish
        npt.assert_array_equal(_nj(np.zeros((4, 4))), [
            [0.0, 1.0, 0.0, 0.0],
            [3.0, 2.0, 0.0, 0.0],
            [4.0, 5.0, 0.0, 0.0]])

    def test_duplicate_rows(self):
        # three identical taxa join first at zero length, then the group joins
        # the distinct taxon
        dm = [[0, 0, 0, 1],
              [0, 0, 0, 1],
              [0, 0, 0, 1],
              [1, 1, 1, 0]]
        npt.assert_array_equal(_nj(np.array(dm, dtype=float)), [
            [0.0, 1.0, 0.0, 0.0],
            [3.0, 2.0, 1.0, 0.0],
            [4.0, 5.0, 0.0, 0.0]])


class NjCorpusTests(TestCase):
    r"""Behavioral corpus: additive and noisy data, dtypes, and input formats.

    Topology and branch lengths are compared independently of arbitrary Newick
    child order and root placement, via Robinson-Foulds distance on
    bipartitions and elementwise comparison of cophenetic (patristic) distance
    matrices aligned by taxon ids.
    """

    def test_additive_recovery_10(self):
        tree = _random_additive_tree(10, 42)
        names = [str(i) for i in range(10)]
        dm = tree.cophenet(endpoints=names)
        obs = nj(dm)
        self.assertEqual(obs.compare_rfd(tree, rooted=False), 0.0)
        # NJ is exact on additive distances: reconstruction error is roundoff
        npt.assert_allclose(obs.cophenet(endpoints=names).data, dm.data, atol=1e-9)

    def test_additive_recovery_12(self):
        tree = _random_additive_tree(12, 7)
        names = [str(i) for i in range(12)]
        dm = tree.cophenet(endpoints=names)
        obs = nj(dm)
        self.assertEqual(obs.compare_rfd(tree, rooted=False), 0.0)
        npt.assert_allclose(obs.cophenet(endpoints=names).data, dm.data, atol=1e-9)

    def test_noisy_recovery_12(self):
        # additive distances plus Gaussian noise: the input is no longer
        # additive, so branch lengths are fit, not recovered; at this noise
        # level the true topology is still found
        tree = _random_additive_tree(12, 7)
        names = [str(i) for i in range(12)]
        dm = tree.cophenet(endpoints=names)
        rng = np.random.default_rng(2026)
        noise = rng.normal(0, 0.02, (12, 12))
        noisy = dm.data + (noise + noise.T) / 2
        np.fill_diagonal(noisy, 0)
        dm = DistanceMatrix(noisy, names)
        obs = nj(dm)
        self.assertEqual(obs.compare_rfd(tree, rooted=False), 0.0)
        # the tree fits the noisy matrix within a small multiple of the noise
        npt.assert_array_less(
            np.abs(obs.cophenet(endpoints=names).data - dm.data).max(), 0.1)

    def test_strided_input_array(self):
        # a strided (non-contiguous) input array is copied by the
        # DistanceMatrix constructor, so nj behaves as with a contiguous one
        base = np.zeros((12, 12))
        base[::3, ::3][:4, :4] = [[0, 3, 8, 9],
                                  [3, 0, 9, 10],
                                  [8, 9, 0, 9],
                                  [9, 10, 9, 0]]
        view = base[::3, ::3][:4, :4]
        self.assertFalse(view.flags["C_CONTIGUOUS"])
        taxa = list("abcd")
        exp = nj(DistanceMatrix(np.ascontiguousarray(view), taxa))
        obs = nj(DistanceMatrix(view, taxa))
        self.assertEqual(obs.compare_rfd(exp, rooted=False), 0.0)

    def test_kernel_accepts_strided_view(self):
        # the Cython Q-minimum kernels require row-contiguous views
        # (``[:, ::view.contiguous]``): top-left submatrix slices ``dm[:n, :n]``
        # and row-strided views are accepted without copying, while
        # column-strided views are rejected
        rng = np.random.default_rng(99)
        x = rng.random((7, 4))
        dm = np.sqrt(((x[:, None] - x[None]) ** 2).sum(-1))
        np.fill_diagonal(dm, 0)
        sums = dm.sum(axis=0)
        vals = np.empty(7)
        jidx = np.empty(7, dtype=np.intp)
        self.assertEqual(nj_minq_cy(dm, sums), (2, 4))
        self.assertEqual(nj_minq_cy_p(dm, sums, vals, jidx), (2, 4))

        # top-left submatrix slice (production call pattern: non-C-contiguous
        # overall, but each row is contiguous)
        padded = np.zeros((16, 16))
        padded[:7, :7] = dm
        sub = padded[:7, :7]
        self.assertFalse(sub.flags["C_CONTIGUOUS"])
        self.assertEqual(nj_minq_cy(sub, sums), (2, 4))
        self.assertEqual(nj_minq_cy_p(sub, sums, vals, jidx), (2, 4))

        # row-strided view (contiguous rows, strided along axis 0)
        tall = np.zeros((14, 16))
        tall[::2, :7] = dm
        row_strided = tall[::2, :7]
        self.assertFalse(row_strided.flags["C_CONTIGUOUS"])
        self.assertEqual(nj_minq_cy(row_strided, sums), (2, 4))
        self.assertEqual(nj_minq_cy_p(row_strided, sums, vals, jidx), (2, 4))

        # column-strided view is rejected by ``::view.contiguous``
        wide = np.zeros((7, 16))
        wide[:, ::2][:, :7] = dm
        col_strided = wide[:, ::2][:, :7]
        with self.assertRaises(ValueError):
            nj_minq_cy(col_strided, sums)
        with self.assertRaises(ValueError):
            nj_minq_cy_p(col_strided, sums, vals, jidx)

    def test_condensed_inplace_leaves_caller_data_intact(self):
        # a condensed matrix is expanded into a new redundant-form matrix
        # before the algorithm runs, so inplace=True mutates only the
        # expansion, never the caller's condensed buffer
        data = [[0, 5, 9, 9, 8],
                [5, 0, 10, 10, 9],
                [9, 10, 0, 8, 7],
                [9, 10, 8, 0, 3],
                [8, 9, 7, 3, 0]]
        dm = DistanceMatrix(data, list("abcde"), condensed=True)
        before = dm.data.copy()
        nj(dm, inplace=True)
        npt.assert_array_equal(dm.data, before)

    def test_fortran_and_strided_inplace(self):
        # DistanceMatrix normalizes NumPy inputs to C-contiguous on construction;
        # verify Fortran-order and strided inputs work with inplace=True/False
        # both through the public constructor and if dm._data itself is
        # Fortran-contiguous or double-strided.
        base = np.array(
            [[0, 5, 4, 7, 6, 8],
             [5, 0, 7, 10, 9, 11],
             [4, 7, 0, 7, 6, 8],
             [7, 10, 7, 0, 5, 9],
             [6, 9, 6, 5, 0, 8],
             [8, 11, 8, 9, 8, 0]],
            dtype=np.float64,
        )
        ids = list("abcdef")
        for fn in (nj, bionj):
            ref = fn(DistanceMatrix(base, ids))

            # Public constructor with Fortran-order array (normalized to C-order).
            dm_f = DistanceMatrix(np.asfortranarray(base), ids)
            before = dm_f.data.copy()
            self.assertEqual(fn(dm_f, inplace=False).compare_rfd(ref), 0.0)
            npt.assert_array_equal(dm_f.data, before)
            obs_f = fn(dm_f, inplace=True)
            self.assertEqual(obs_f.compare_rfd(ref), 0.0)
            npt.assert_allclose(
                obs_f.cophenet(endpoints=ids).data,
                ref.cophenet(endpoints=ids).data,
                rtol=1e-12,
                atol=1e-12,
            )
            self.assertFalse(np.array_equal(dm_f.data, before))

            # Direct Fortran-contiguous buffer: zero-copy .T mutates in place.
            dm_f2 = DistanceMatrix(base, ids)
            f_arr = np.asfortranarray(base)
            dm_f2._data = f_arr
            before_f = f_arr.copy()
            obs_f2 = fn(dm_f2, inplace=True)
            self.assertEqual(obs_f2.compare_rfd(ref), 0.0)
            npt.assert_allclose(
                obs_f2.cophenet(endpoints=ids).data,
                ref.cophenet(endpoints=ids).data,
                rtol=1e-12,
                atol=1e-12,
            )
            self.assertFalse(np.array_equal(f_arr, before_f))

            # Direct double-strided view: copies cleanly without mutating caller.
            big = np.zeros((12, 12), dtype=np.float64)
            big[::2, ::2] = base
            s_view = big[::2, ::2]
            dm_s = DistanceMatrix(base, ids)
            dm_s._data = s_view
            before_s = s_view.copy()
            obs_s = fn(dm_s, inplace=True)
            self.assertEqual(obs_s.compare_rfd(ref), 0.0)
            npt.assert_allclose(
                obs_s.cophenet(endpoints=ids).data,
                ref.cophenet(endpoints=ids).data,
                rtol=1e-12,
                atol=1e-12,
            )
            npt.assert_array_equal(s_view, before_s)

    def test_nan_rejected_at_construction(self):
        # the DistanceMatrix constructor rejects NaN through its symmetry
        # check, so NaN can never reach the algorithm
        data = np.array([[0, 5, 9, 9, 8],
                         [5, 0, 10, 10, 9],
                         [9, 10, 0, 8, 7],
                         [9, 10, 8, 0, 3],
                         [8, 9, 7, 3, 0]], dtype=float)
        data[0, 1] = data[1, 0] = np.nan
        with self.assertRaises(DistanceMatrixError):
            DistanceMatrix(data, list("abcde"))

    def test_minimum_size(self):
        for n in (1, 2):
            with self.assertRaises(ValueError):
                nj(DistanceMatrix(np.zeros((n, n)), [str(i) for i in range(n)]))


class NjParallelTests(TestCase):
    r"""Parallel Q-minimum kernel: selection identical to the serial kernel.

    ``nj_minq_cy_p`` scans mirrored row pairs in an OpenMP parallel loop and
    reduces the per-row slots with a serial loop that replays the serial
    kernel's exact floating-point comparisons. Its selected pair is therefore
    identical to ``nj_minq_cy``'s for every input, dtype and thread count.
    These tests verify that equivalence, the end-to-end dispatch within
    ``_nj``, and reproducibility across thread counts.
    """

    ULP = 2.0**-52

    def _run_both(self, dm):
        """Return (serial pick, parallel pick) for a distance matrix."""
        sums = dm.sum(axis=0)
        vals = np.empty(dm.shape[0], dtype=dm.dtype)
        jidx = np.empty(dm.shape[0], dtype=np.intp)
        return (
            nj_minq_cy(dm, sums),
            nj_minq_cy_p(dm, sums, vals, jidx),
        )

    def _random_dm(self, n, seed, dtype=np.float64):
        rng = np.random.default_rng(seed)
        dm = rng.uniform(0.05, 1.0, (n, n))
        dm = (dm + dm.T) / 2
        np.fill_diagonal(dm, 0.0)
        return dm.astype(dtype)

    def test_kernel_matches_serial_fixtures(self):
        # exact ties, ulp-level near ties, degenerate zero distances, and
        # minima located in mirrored rows (the row paired with group 0) or
        # in the self-paired middle row
        fixtures = []
        for dtype in (np.float64, np.float32):
            ulp = self.ULP if dtype == np.float64 else 2.0**-23
            fixtures.extend([
                (np.where(np.eye(8, dtype=bool), 0.0, 2.0).astype(dtype),
                 "all-equal 8x8"),
                (np.where(np.eye(9, dtype=bool), 0.0, 2.0).astype(dtype),
                 "all-equal 9x9"),
                (np.zeros((6, 6), dtype=dtype), "all-zero 6x6"),
                (np.array([[0, 1, 8, 8], [1, 0, 8, 8],
                           [8, 8, 0, 2], [8, 8, 2, 0]], dtype=dtype),
                 "block tie"),
                (np.array([[0, 0, 0, 1], [0, 0, 0, 1],
                           [0, 0, 0, 1], [1, 1, 1, 0]], dtype=dtype),
                 "duplicate rows"),
            ])
            for k in (0, 1, -1, 2, -2, 4):
                fixtures.append((_near_tie_matrix(k * ulp).astype(dtype),
                                 f"near-tie {k:+d} ulp"))
            for n in (5, 6, 7, 8, 9, 12, 13, 40):
                dm = self._random_dm(n, 42, dtype)
                dm[n - 2, n - 1] = dm[n - 1, n - 2] = np.asarray(
                    1e-6, dtype=dtype
                )
                fixtures.append((dm, f"min at (n-2, n-1), n={n}"))
        for dm, name in fixtures:
            p_serial, p_parallel = self._run_both(dm)
            self.assertEqual(p_serial, p_parallel, msg=name)

    def test_kernel_matches_serial_random(self):
        # odd and even dimensions, both dtypes, and the production input
        # pattern: a top-left slice of a larger matrix
        for dtype in (np.float64, np.float32):
            for n in (4, 5, 7, 8, 11, 16, 33, 64, 127, 256):
                for seed in range(6):
                    p_serial, p_parallel = self._run_both(
                        self._random_dm(n, seed + 500, dtype)
                    )
                    self.assertEqual(p_serial, p_parallel)
        big = self._random_dm(300, 77)
        sums = big.sum(axis=0)
        vals = np.empty(300)
        jidx = np.empty(300, dtype=np.intp)
        for k in (5, 100, 299):
            self.assertEqual(
                nj_minq_cy(big[:k, :k], sums[:k]),
                nj_minq_cy_p(big[:k, :k], sums[:k], vals[:k], jidx[:k]),
            )

    def test_end_to_end_dispatch(self):
        # the default dispatch (parallel when available) and a forced-serial
        # run must produce identical linkage matrices, including at sizes
        # far above the dispatch threshold
        import skbio.tree._nj as nj_module

        n = 1000
        data = self._random_dm(n, 19)
        lm_default = _nj(data.copy())
        with mock.patch.object(nj_module, "_get_num_threads", return_value=1):
            lm_serial = _nj(data.copy())
        npt.assert_array_equal(lm_default, lm_serial)

    def test_deterministic_across_thread_counts(self):
        # the linkage matrix of a fixed input must not depend on the number
        # of OpenMP threads (nor on the process); run nj in subprocesses with
        # different OMP_NUM_THREADS values and compare hashes
        script = (
            "import hashlib\n"
            "import numpy as np\n"
            "from skbio.tree._nj import _nj\n"
            "rng = np.random.default_rng(2026)\n"
            "data = rng.uniform(0.05, 1.0, (1000, 1000))\n"
            "data = (data + data.T) / 2\n"
            "np.fill_diagonal(data, 0.0)\n"
            "lm = _nj(data)\n"
            "print(hashlib.sha256(np.ascontiguousarray(lm).tobytes())"
            ".hexdigest())\n"
        )
        expected = hashlib.sha256(
            np.ascontiguousarray(
                _nj(self._random_dm(1000, 2026))
            ).tobytes()
        ).hexdigest()
        for threads in ("1", "2", "4", "8"):
            env = {**os.environ, "OMP_NUM_THREADS": threads}
            proc = subprocess.run(
                [sys.executable, "-c", script],
                capture_output=True,
                text=True,
                env=env,
                check=True,
            )
            self.assertEqual(proc.stdout.strip(), expected)

    def test_cython_reduce_kernels_match_numpy(self):
        # Verify unified nj_reduce_cy against NumPy reference reductions across
        # NJ and BioNJ modes, float64/float32, both j < n - 1 (swap) and
        # j == n - 1 (no swap), and serial vs. parallel bit-exactness.
        for dtype, rtol in ((np.float64, 1e-13), (np.float32, 1e-5)):
            base = self._random_dm(300, 101, dtype)
            n = 280
            for i, j in ((3, 17), (5, n - 1)):
                # NJ mode (is_nj=True)
                dm_np = base.copy()
                sums_np = dm_np[:n, :n].sum(axis=0)
                d_ij_ = float(dm_np[i, j]) / 2.0
                _nj_reduce(dm_np[:n, :n], sums_np, i, j, n, d_ij_)

                dm_s = base.copy()
                sums_s = dm_s[:n, :n].sum(axis=0)
                nj_reduce_cy(dm_s[:n, :n], sums_s, i, j, 0.5, 0.5, d_ij_, True, False)

                dm_p = base.copy()
                sums_p = dm_p[:n, :n].sum(axis=0)
                nj_reduce_cy(dm_p[:n, :n], sums_p, i, j, 0.5, 0.5, d_ij_, True, True)

                npt.assert_array_equal(dm_p[:n - 1, :n - 1], dm_s[:n - 1, :n - 1])
                npt.assert_array_equal(sums_p[:n - 1], sums_s[:n - 1])
                npt.assert_allclose(
                    dm_s[:n - 1, :n - 1], dm_np[:n - 1, :n - 1], rtol=rtol, atol=rtol
                )
                npt.assert_allclose(
                    sums_s[:n - 1], sums_np[:n - 1], rtol=rtol, atol=rtol
                )

                # BioNJ weighted mode (is_nj=False)
                dm_np, var_np = base.copy(), base.copy()
                sums_np = dm_np[:n, :n].sum(axis=0)
                vsums_np = var_np[:n, :n].sum(axis=0)
                delta = (float(sums_np[i]) - float(sums_np[j])) / (2 * (n - 2))
                L_i, L_j = d_ij_ + delta, d_ij_ - delta
                lam, mu, c_d, c_v = _bionj_weights(
                    var_np[:n, :n], vsums_np, i, j, n, L_i, L_j
                )
                _bionj_reduce(
                    dm_np[:n, :n], sums_np, var_np[:n, :n], vsums_np, i, j, n, L_i, L_j
                )

                for ref_m, ref_s, c_val in (
                    (dm_np, sums_np, c_d),
                    (var_np, vsums_np, c_v),
                ):
                    m_s = base.copy()
                    s_s = m_s[:n, :n].sum(axis=0)
                    nj_reduce_cy(m_s[:n, :n], s_s, i, j, lam, mu, c_val, False, False)

                    m_p = base.copy()
                    s_p = m_p[:n, :n].sum(axis=0)
                    nj_reduce_cy(m_p[:n, :n], s_p, i, j, lam, mu, c_val, False, True)

                    npt.assert_array_equal(m_p[:n - 1, :n - 1], m_s[:n - 1, :n - 1])
                    npt.assert_array_equal(s_p[:n - 1], s_s[:n - 1])
                    npt.assert_allclose(
                        m_s[:n - 1, :n - 1], ref_m[:n - 1, :n - 1],
                        rtol=rtol, atol=rtol,
                    )
                    npt.assert_allclose(
                        s_s[:n - 1], ref_s[:n - 1], rtol=rtol, atol=rtol
                    )


class NjParallelParamTests(TestCase):
    r"""The hidden ``parallel`` parameter of nj: control without changing results.

    Mirrors the semantics of bme's hidden parameter: an integer is the
    cluster-count threshold at which the parallel minimum-Q kernel starts
    being used (4 means always, as the agglomeration loop starts at four
    clusters), ``True`` means always, and any falsy value disables
    parallelization. The thread count is not managed by the parameter; it
    follows the documented OpenMP environment variables. The selected pair --
    and therefore the result -- never depends on the setting, on any build.
    """

    def _dm(self, n=600, seed=31):
        rng = np.random.default_rng(seed)
        data = rng.uniform(0.05, 1.0, (n, n))
        data = (data + data.T) / 2
        np.fill_diagonal(data, 0.0)
        return data

    def test_results_unchanged(self):
        # every meaningful setting produces the identical linkage matrix
        data = self._dm()
        exp = _nj(data.copy())
        for parallel in (False, True, 0, 1, 4, 128, 10**6):
            npt.assert_array_equal(_nj(data.copy(), parallel=parallel), exp)

    def test_default_matches_explicit(self):
        data = self._dm()
        npt.assert_array_equal(_nj(data.copy()), _nj(data.copy(), parallel=256))

    def test_dispatch_respects_parameter(self):
        # patch the parallel kernel to raise, proving which path runs; on
        # builds without usable OpenMP, both settings run serially
        import skbio.tree._nj as nj_module

        def _boom(*args, **kwargs):
            raise AssertionError("the parallel kernel was used")

        data = self._dm()
        with mock.patch.object(nj_module, "nj_minq_cy_p", _boom):
            # falsy: never the parallel kernel, on any build
            _nj(data.copy(), parallel=False)
            if _get_num_threads() > 1:
                with self.assertRaises(AssertionError):
                    _nj(data.copy(), parallel=True)
                with self.assertRaises(AssertionError):
                    _nj(data.copy())  # default threshold 256 <= 600
            else:
                _nj(data.copy(), parallel=True)  # silently serial

    def test_invalid_value(self):
        # a non-numeric threshold raises TypeError where parallelism is
        # available; builds without OpenMP never evaluate the threshold
        if _get_num_threads() <= 1:
            self.skipTest("requires OpenMP with more than one thread")
        with self.assertRaises(TypeError):
            _nj(self._dm(200), parallel="many")

    def test_thread_settings_untouched(self):
        # per-call settings must not alter process-wide OpenMP state
        before = _get_num_threads()
        data = self._dm(300)
        for parallel in (False, True, 128):
            _nj(data.copy(), parallel=parallel)
        self.assertEqual(_get_num_threads(), before)

    def test_public_api(self):
        # the parameter passes through nj (and its deprecation shim) and the
        # resulting trees are identical regardless of the setting
        data = self._dm(400, seed=55)
        dm = DistanceMatrix(data, [str(i) for i in range(400)])
        exp = str(nj(dm))
        self.assertEqual(str(nj(dm, parallel=False)), exp)
        self.assertEqual(str(nj(dm, parallel=True)), exp)
        # unknown keyword arguments still raise, as before **kwargs existed
        with self.assertRaises(TypeError):
            nj(dm, inplce=True)

    def test_concurrent_calls(self):
        # independent concurrent calls are safe: each thread computes the
        # same tree as a serial run
        from threading import Thread

        exp = _nj(self._dm(400, seed=9))
        results = []

        def run():
            results.append(_nj(self._dm(400, seed=9).copy()))

        threads = [Thread(target=run) for _ in range(2)]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()
        for obs in results:
            npt.assert_array_equal(obs, exp)


def _bionj_reference(data):
    r"""Naive BioNJ reference, independent of the in-place implementation.

    Active clusters are tracked by label with plain dictionaries; the
    distance sums, the variance sums and the Q criterion are recomputed from
    scratch at every step, and the Q scan is a plain double loop rather than
    the Cython kernel. To make results comparable, cluster slots follow the
    same order as the in-place implementation (the merged cluster stays in
    slot i, the last active cluster moves into slot j, lexicographically
    first on ties), and the linkage matrix uses the same conventions.
    """
    N = data.shape[0]
    D = {(a, b): float(data[a, b]) for a in range(N) for b in range(N)}
    V = {(a, b): float(data[a, b]) for a in range(N) for b in range(N)}
    order = list(range(N))  # cluster label per slot
    lm = np.empty((N - 1, 4), dtype=float)
    m = N
    while m > 3:
        sums = {x: sum(D[(x, y)] for y in order) for x in order}
        vsums = {x: sum(V[(x, y)] for y in order) for x in order}
        best = None
        for pos_a in range(m):
            for pos_b in range(pos_a + 1, m):
                a, b = order[pos_a], order[pos_b]
                q = (m - 2) * D[(a, b)] - sums[a] - sums[b]
                if best is None or q < best[0]:
                    best = (q, a, b)
        i, j = best[1], best[2]
        i_pos, j_pos = order.index(i), order.index(j)
        d_ij = D[(i, j)]
        delta = (sums[i] - sums[j]) / (2 * (m - 2))
        L_i = d_ij / 2 + delta
        L_j = d_ij / 2 - delta
        v_ij = V[(i, j)]
        if v_ij != 0:
            lam = 0.5 + (vsums[j] - vsums[i]) / (2 * (m - 2) * v_ij)
            lam = min(1.0, max(0.0, lam))
        else:
            lam = 0.5
        c = lam * L_i + (1 - lam) * L_j
        u = 2 * N - m  # label of the merged cluster
        for k in order:
            if k in (i, j):
                continue
            D[(u, k)] = D[(k, u)] = (
                lam * D[(i, k)] + (1 - lam) * D[(j, k)] - c
            )
            V[(u, k)] = V[(k, u)] = (
                lam * V[(i, k)] + (1 - lam) * V[(j, k)]
                - lam * (1 - lam) * v_ij
            )
        D[(u, u)] = V[(u, u)] = 0.0
        lm[N - m] = i, j, L_i, L_j
        order[i_pos] = u
        order[j_pos] = order[-1]
        order.pop()
        m -= 1
    a, b, c = order
    L_0 = (D[(a, b)] + D[(a, c)] - D[(b, c)]) / 2
    lm[N - 3] = b, c, D[(a, b)] - L_0, D[(a, c)] - L_0
    lm[N - 2] = a, 2 * N - 3, L_0, 0.0
    return lm


class BionjTests(TestCase):
    r"""BioNJ: variance-weighted neighbor joining (Gascuel 1997).

    Validation happens at two independent levels: (1) a naive reference
    implementation (above) that recomputes the sums, variance sums and the Q
    scan from scratch at every step, with dict-based bookkeeping and no
    in-place tricks, must reproduce the in-place linkage matrix; (2) on
    additive distances BioNJ and NJ must return identical trees, because any
    weighting reduces additive distances identically. Mathematical equivalence
    is the standard, not bit identity.
    """

    def setUp(self):
        self.dm1 = [[0, 5, 9, 9, 8],
                    [5, 0, 10, 10, 9],
                    [9, 10, 0, 8, 7],
                    [9, 10, 8, 0, 3],
                    [8, 9, 7, 3, 0]]
        self.dm3 = [[0, 5, 4, 7, 6, 8],
                    [5, 0, 7, 10, 9, 11],
                    [4, 7, 0, 7, 6, 8],
                    [7, 10, 7, 0, 5, 8],
                    [6, 9, 6, 5, 0, 8],
                    [8, 11, 8, 8, 8, 0]]
        self.dm4 = [[0, 5, 9, 9, 800],
                    [5, 0, 10, 10, 9],
                    [9, 10, 0, 8, 7],
                    [9, 10, 8, 0, 3],
                    [800, 9, 7, 3, 0]]
        # hand-designed clip case: at the first join (0, 1), the variance
        # sums differ far more than the pair variance, so the raw weighting
        # factor exceeds 1 and must be clipped
        self.clip = [[0, 1, 1, 1],
                     [1, 0, 100, 100],
                     [1, 100, 0, 1],
                     [1, 100, 1, 0]]

    def _noisy(self, n, seed, sigma=0.12):
        """Random non-additive matrix (seed 0 differs between nj and bionj)."""
        base = np.random.default_rng(seed).uniform(0.1, 1.0, (n, n))
        base = (base + base.T) / 2
        np.fill_diagonal(base, 0.0)
        noise = np.random.default_rng(seed + 10000).normal(0.0, sigma, (n, n))
        out = base + (noise + noise.T) / 2
        np.fill_diagonal(out, 0.0)
        return out

    def test_matches_reference(self):
        # the in-place implementation must agree with the naive reference on
        # every fixture class: additive, non-additive, ties, duplicates, the
        # lambda clip, the zero-variance fallback, and both odd and even sizes
        fixtures = [
            np.array(self.dm1, float),
            np.array(self.dm3, float),
            np.array(self.clip, float),
            np.where(np.eye(5, dtype=bool), 0.0, 2.0),
            np.array([[0, 0, 0, 1], [0, 0, 0, 1],
                      [0, 0, 0, 1], [1, 1, 1, 0]], float),
            np.array([[0, 3, 2], [3, 0, 3], [2, 3, 0]], float),
            self._noisy(12, 0),
            self._noisy(12, 3),
            self._noisy(13, 7),
            self._noisy(25, 100),
            _random_additive_tree(10, 42).cophenet(
                endpoints=[str(i) for i in range(10)]
            ).data,
        ]
        for data in fixtures:
            n = data.shape[0]
            obs = _bionj(np.array(data, float).copy())
            exp = _bionj_reference(np.array(data, float))
            # All joins down to n = 5 must agree exactly. The final Q join
            # runs at n = 4, where complementary pairs tie in Q as an
            # algebraic identity (for any symmetric hollow 4x4 matrix,
            # s_a + s_b - s_c - s_d = 2d(a,b) - 2d(c,d)), so which pair wins
            # is decided by the rounding of the sums and may legitimately
            # differ between the two implementations. The topology is the
            # same either way; the lengths are too when the pick agrees, but
            # on non-additive data the two complementary joins are genuinely
            # different reductions, so lengths are compared only then.
            k = max(n - 4, 0)
            npt.assert_array_equal(obs[:k, :2], exp[:k, :2])
            npt.assert_allclose(obs[:k], exp[:k], rtol=1e-9, atol=1e-9)
            names = [str(i) for i in range(n)]
            t1 = _tree_from_linkmat(obs, names, rooted=False)
            t2 = _tree_from_linkmat(exp, names, rooted=False)
            self.assertEqual(t1.compare_rfd(t2, rooted=False), 0.0)
            if np.array_equal(obs[k:, :2], exp[k:, :2]):
                npt.assert_allclose(
                    t1.cophenet(endpoints=names).data,
                    t2.cophenet(endpoints=names).data,
                    rtol=1e-9, atol=1e-9,
                )

    def test_additive_matches_nj(self):
        # On additive distances the weighting is irrelevant: BioNJ and NJ
        # return the same tree, and it reproduces the input distances. The
        # hand fixtures are compared exactly; the generated ones at tree
        # level, because their join order can flip on 1-ulp Q ties (the
        # (10, 42) tree has two cherries whose Q values differ by one ulp,
        # while the two methods' active matrices agree within 2e-16).
        hand = [np.array(self.dm1, float),
                np.array([[0, 3, 8, 9], [3, 0, 9, 10],
                          [8, 9, 0, 9], [9, 10, 9, 0]], float)]
        for data in hand:
            obs = _bionj(data.copy())
            npt.assert_allclose(obs, _nj(data.copy()), rtol=1e-9, atol=1e-9)
        for n, seed in ((10, 42), (12, 7)):
            names = [str(i) for i in range(n)]
            data = _random_additive_tree(n, seed).cophenet(endpoints=names).data
            t1 = bionj(DistanceMatrix(data, names))
            t2 = nj(DistanceMatrix(data, names))
            self.assertEqual(t1.compare_rfd(t2, rooted=False), 0.0)
            npt.assert_allclose(t1.cophenet(endpoints=names).data, data, atol=1e-9)
            npt.assert_allclose(t2.cophenet(endpoints=names).data, data, atol=1e-9)

    def test_noisy_differs_from_nj(self):
        # the required fixture class on which the variance weighting actually
        # changes the joins; both results are correct for their method
        data = self._noisy(12, 0)
        self.assertFalse(
            np.array_equal(_bionj(data.copy())[:, :2], _nj(data.copy())[:, :2])
        )

    def test_linkage_dm3(self):
        # hand-verified trace: dm3's offsets make the first two reductions
        # weighting-invariant, so the first three joins match NJ exactly,
        # including their lengths; the final star over (3, 4) then differs
        # because the third reduction is lambda-weighted. (NJ's own linkage
        # for this matrix is pinned in NjLinkageTests.)
        obs = _bionj(np.array(self.dm3, float))
        exp = np.array([
            [0.0, 1.0, 1.0, 4.0],
            [6.0, 2.0, 1.0, 2.0],
            [7.0, 5.0, 1.25, 4.75],
            [3.0, 4.0, 2.84185606060606, 2.15814393939394],
            [8.0, 9.0, 0.75, 0.0]])
        npt.assert_array_equal(obs[:, :2], exp[:, :2])
        npt.assert_allclose(obs[:, 2:], exp[:, 2:], rtol=1e-13, atol=1e-13)

    def test_zero_variance_fallback(self):
        # duplicate taxa give a zero pair variance: the weighting falls back
        # to the plain NJ average, reproducing NJ's linkage exactly
        data = [[0, 0, 0, 1], [0, 0, 0, 1], [0, 0, 0, 1], [1, 1, 1, 0]]
        obs = _bionj(np.array(data, float))
        npt.assert_array_equal(obs, [
            [0.0, 1.0, 0.0, 0.0],
            [3.0, 2.0, 1.0, 0.0],
            [4.0, 5.0, 0.0, 0.0]])
        npt.assert_array_equal(obs, _nj(np.array(data, float)))

    def test_negative_pair_variance_matches_fastme(self):
        # severe triangle-inequality violation produces a negative intermediate
        # variance v_ij < 0 at the second join (n = 5); guarding only v_ij == 0
        # matches Gascuel's original BIONJ, FastME 2.1.6.3, and DecentTree
        data = [[0, 64, 125, 125, 64, 8],
                [64, 0, 27, 27, 27, 1],
                [125, 27, 0, 125, 125, 27],
                [125, 27, 125, 0, 125, 27],
                [64, 27, 125, 125, 0, 1],
                [8, 1, 27, 27, 1, 0]]
        names = list("abcdef")
        dm = DistanceMatrix(data, names)
        obs = bionj(dm, neg_as_zero=False)
        exp = TreeNode.read(io.StringIO(
            "(((b:-31.39467558,d:58.39467558):3.83007812,c:58.66992187):"
            "24.82747396,(e:26.5,a:37.5):10.44791667,f:-37.60416667);"
        ))
        self.assertEqual(obs.compare_rfd(exp, rooted=False), 0.0)
        npt.assert_allclose(
            obs.cophenet(endpoints=names).data,
            exp.cophenet(endpoints=names).data,
            atol=1e-6,
        )
        npt.assert_allclose(
            _bionj(np.array(data, float)),
            _bionj_reference(np.array(data, float)),
            rtol=1e-9, atol=1e-9,
        )

    def test_exact_ties(self):
        # with all distances equal, every pair ties and the variance sums are
        # equal, so the weighting is 1/2 and the result matches NJ
        data = np.full((5, 5), 2.0)
        np.fill_diagonal(data, 0.0)
        npt.assert_array_equal(_bionj(data.copy()), _nj(data.copy()))

    def test_negative_branch_lengths(self):
        # dm4 drives negative raw branch lengths; neg_as_zero clips them at
        # tree construction, exactly as in nj
        data = np.array(self.dm4, float)
        obs = _bionj(data.copy())
        exp = np.array([
            [0.0, 1.0, 134.0, -129.0],
            [5.0, 2.0, 135.0, 4.0],
            [4.0, 3.0, 1.0, 2.0],
            [6.0, 7.0, 2.0, 0.0]])
        npt.assert_array_equal(obs[:, :2], exp[:, :2])
        npt.assert_allclose(obs[:, 2:], exp[:, 2:], rtol=1e-12, atol=1e-12)
        dm = DistanceMatrix(self.dm4, list("abcde"))
        tree = bionj(dm, neg_as_zero=False)
        self.assertTrue(tree.find("b").length < 0)
        tree = bionj(dm)
        for node in tree.postorder(include_self=False):
            self.assertGreaterEqual(node.length, 0)

    def test_float32(self):
        # exact integer additive fixture reproduces full linkage to float32
        data = np.array(self.dm1, np.float64)
        exp = _bionj(data.copy())
        obs = _bionj(data.astype(np.float32).copy())
        self.assertEqual(obs.dtype, np.float32)
        npt.assert_array_equal(obs[:, :2], exp[:, :2])
        npt.assert_allclose(obs, exp, rtol=1e-5, atol=1e-5)

        # larger non-additive fixture preserves dtype, matches joins down to
        # n = 5 (n = 4 has the complementary-pair tie), and matches topology
        noisy = self._noisy(25, 100)
        exp_n = _bionj(noisy.copy())
        obs_n = _bionj(noisy.astype(np.float32).copy())
        self.assertEqual(obs_n.dtype, np.float32)
        k = noisy.shape[0] - 4
        npt.assert_array_equal(obs_n[:k, :2], exp_n[:k, :2])
        npt.assert_allclose(obs_n[:k], exp_n[:k], rtol=1e-4, atol=1e-4)
        names = [str(i) for i in range(noisy.shape[0])]
        t1 = _tree_from_linkmat(obs_n, names, rooted=False)
        t2 = _tree_from_linkmat(exp_n, names, rooted=False)
        self.assertEqual(t1.compare_rfd(t2, rooted=False), 0.0)

    def test_inplace(self):
        dm = DistanceMatrix(self.dm3, [str(i) for i in range(6)])
        before = dm.data.copy()
        t1 = str(bionj(dm))
        npt.assert_array_equal(dm.data, before)
        t2 = str(bionj(dm, inplace=True))
        self.assertEqual(t1, t2)
        with self.assertRaises(AssertionError):
            npt.assert_array_equal(dm.data, before)

    def test_condensed(self):
        full = DistanceMatrix(self.dm1, list("abcde"))
        condensed = DistanceMatrix(self.dm1, list("abcde"), condensed=True)
        self.assertEqual(str(bionj(full)), str(bionj(condensed)))

    def test_parallel_parameter(self):
        # results never depend on the parallelization setting
        data = self._noisy(600, 5, sigma=0.2)
        exp = _bionj(data.copy())
        for parallel in (False, True, 128):
            npt.assert_array_equal(_bionj(data.copy(), parallel=parallel), exp)

    def test_trivial(self):
        data = [[0, 3, 2], [3, 0, 3], [2, 3, 0]]
        exp = TreeNode.read(["(b:2.000000, a:1.000000, c:1.000000);"])
        obs = bionj(DistanceMatrix(data, list("abc")))
        self.assertAlmostEqual(obs.compare_cophenet(exp), 0.0)

    def test_error(self):
        with self.assertRaises(ValueError):
            bionj(DistanceMatrix([[0, 1], [1, 0]], list("ab")))


class NjNumbaEngineTests(TestCase):
    r"""Optional Numba CPU backend and ``engine`` dispatch for NJ and BioNJ."""

    def setUp(self):
        self._orig_engine = get_config("compute_engine")
        set_config("compute_engine", "cython")
        self.dm1 = DistanceMatrix(
            [[0, 5, 9, 9, 8],
             [5, 0, 10, 10, 9],
             [9, 10, 0, 8, 7],
             [9, 10, 8, 0, 3],
             [8, 9, 7, 3, 0]],
            list("abcde"),
        )

    def tearDown(self):
        set_config("compute_engine", self._orig_engine)

    def _random_dm(self, n, seed, dtype=np.float64):
        rng = np.random.default_rng(seed)
        dm = rng.uniform(0.05, 1.0, (n, n))
        dm = (dm + dm.T) / 2
        np.fill_diagonal(dm, 0.0)
        return dm.astype(dtype)

    @numba_code
    def test_numba_kernels_match_cython_fixtures(self):
        from skbio.tree._nj import _nj_minq_nb, _nj_minq_nb_p

        for dtype in (np.float64, np.float32):
            ulp = 2.0**-52 if dtype == np.float64 else 2.0**-23
            fixtures = [
                np.where(np.eye(8, dtype=bool), 0.0, 2.0).astype(dtype),
                np.where(np.eye(9, dtype=bool), 0.0, 2.0).astype(dtype),
                np.zeros((6, 6), dtype=dtype),
                np.array([[0, 1, 8, 8], [1, 0, 8, 8],
                          [8, 8, 0, 2], [8, 8, 2, 0]], dtype=dtype),
                np.array([[0, 0, 0, 1], [0, 0, 0, 1],
                          [0, 0, 0, 1], [1, 1, 1, 0]], dtype=dtype),
            ]
            for k in (0, 1, -1, 2, -2, 4):
                fixtures.append(_near_tie_matrix(k * ulp).astype(dtype))
            for n in (5, 6, 7, 8, 9, 33, 128):
                dm = self._random_dm(n, 42 + n, dtype)
                fixtures.append(dm)
                dm2 = dm.copy()
                dm2[n - 2, n - 1] = dm2[n - 1, n - 2] = np.asarray(
                    1e-6, dtype=dtype
                )
                fixtures.append(dm2)

            for dm in fixtures:
                sums = dm.sum(axis=0)
                vals = np.empty(dm.shape[0], dtype=dtype)
                jidx = np.empty(dm.shape[0], dtype=np.intp)
                exp = nj_minq_cy(dm, sums)
                self.assertEqual(_nj_minq_nb(dm, sums), exp)
                self.assertEqual(_nj_minq_nb_p(dm, sums, vals, jidx), exp)

            # production top-left slice view
            big = self._random_dm(200, 77, dtype)
            sums = big.sum(axis=0)
            vals = np.empty(200, dtype=dtype)
            jidx = np.empty(200, dtype=np.intp)
            for k in (5, 73, 199):
                exp = nj_minq_cy(big[:k, :k], sums[:k])
                self.assertEqual(_nj_minq_nb(big[:k, :k], sums[:k]), exp)
                self.assertEqual(
                    _nj_minq_nb_p(big[:k, :k], sums[:k], vals[:k], jidx[:k]),
                    exp,
                )

    def _assert_trees_close(self, obs, exp, ids, rtol=1e-10, atol=1e-12):
        self.assertEqual(obs.compare_rfd(exp, rooted=False), 0.0)
        npt.assert_allclose(
            obs.cophenet(endpoints=ids).data,
            exp.cophenet(endpoints=ids).data,
            rtol=rtol,
            atol=atol,
        )

    @numba_code
    def test_nj_and_bionj_numba_match_cython(self):
        # Within-engine determinism (serial vs. parallel Numba) is bit-exact;
        # cross-compiler comparisons (Numba LLVM vs. Cython C compiler) allow
        # small floating-point tolerances (e.g., FMA contraction differences).
        # For BioNJ on non-additive matrices, the n = 4 complementary-pair Q
        # tie is algebraically exact, so a 1-ULP difference can flip which
        # cherry joins first (preserving topology while changing the final
        # asymmetric reduction weight); verify exact joins through n = 5 and
        # identical unrooted topology.
        for dtype, rtol, atol in (
            (np.float64, 1e-10, 1e-12),
            (np.float32, 1e-4, 1e-5),
        ):
            for n, seed in ((12, 3), (300, 19)):
                data = self._random_dm(n, seed, dtype)
                taxa = [f"t{k}" for k in range(n)]
                for fn in (_nj, _bionj):
                    exp = fn(data.copy(), engine="cython")
                    obs_ser = fn(data.copy(), parallel=False, engine="numba")
                    for parallel in (True, 256):
                        obs_par = fn(
                            data.copy(), parallel=parallel, engine="numba"
                        )
                        npt.assert_array_equal(obs_par, obs_ser)

                    k = n - 4
                    npt.assert_array_equal(obs_ser[:k, :2], exp[:k, :2])
                    npt.assert_allclose(
                        obs_ser[:k, 2:], exp[:k, 2:], rtol=rtol, atol=atol
                    )
                    t_exp = _tree_from_linkmat(exp, taxa, rooted=False)
                    t_obs = _tree_from_linkmat(obs_ser, taxa, rooted=False)
                    if fn is _nj:
                        self._assert_trees_close(
                            t_obs, t_exp, taxa, rtol=rtol, atol=atol
                        )
                    else:
                        self.assertEqual(
                            t_obs.compare_rfd(t_exp, rooted=False), 0.0
                        )

        # Public API check on additive integer fixture and a 20-taxon matrix
        for fn in (nj, bionj):
            self._assert_trees_close(
                fn(self.dm1, engine="numba"),
                fn(self.dm1, engine="cython"),
                self.dm1.ids,
            )
            data = self._random_dm(20, 41, np.float64)
            ids = [f"t{k}" for k in range(20)]
            dm = DistanceMatrix(data, ids)
            t_nb = fn(dm, engine="numba")
            t_cy = fn(dm, engine="cython")
            if fn is nj:
                self._assert_trees_close(t_nb, t_cy, ids)
            else:
                self.assertEqual(t_nb.compare_rfd(t_cy, rooted=False), 0.0)

    @numba_code
    def test_numba_parallel_dispatch(self):
        import skbio.tree._nj as nj_module
        from numba import get_num_threads as nb_threads

        def _boom(*args, **kwargs):
            raise AssertionError("parallel numba kernel was called")

        data = self._random_dm(300, 11)
        with mock.patch.object(nj_module, "_nj_minq_nb_p", _boom):
            _nj(data.copy(), parallel=False, engine="numba")
            if nb_threads() > 1:
                with self.assertRaises(AssertionError):
                    _nj(data.copy(), parallel=True, engine="numba")
                with self.assertRaises(AssertionError):
                    _nj(data.copy(), engine="numba")
            else:
                _nj(data.copy(), parallel=True, engine="numba")

    @numba_code
    def test_numba_reduce_kernels_match_cython(self):
        from skbio.tree._nj import _nj_reduce_nb, _nj_reduce_nb_p

        for dtype, rtol in ((np.float64, 1e-13), (np.float32, 1e-5)):
            base = self._random_dm(300, 107, dtype)
            n = 280
            for i, j in ((4, 29), (2, n - 1)):
                d_ij_ = float(base[i, j]) / 2.0
                sums0 = base[:n, :n].sum(axis=0)
                delta = (float(sums0[i]) - float(sums0[j])) / (2 * (n - 2))
                lam, mu, c_d, _ = _bionj_weights(
                    base[:n, :n], sums0, i, j, n, d_ij_ + delta, d_ij_ - delta
                )
                for is_nj, args in (
                    (True, (0.5, 0.5, d_ij_)),
                    (False, (lam, mu, c_d)),
                ):
                    dm_cy = base.copy()
                    sums_cy = dm_cy[:n, :n].sum(axis=0)
                    nj_reduce_cy(
                        dm_cy[:n, :n], sums_cy, i, j, *args, is_nj, False
                    )

                    dm_s = base.copy()
                    sums_s = dm_s[:n, :n].sum(axis=0)
                    _nj_reduce_nb(dm_s[:n, :n], sums_s, i, j, *args, is_nj)

                    dm_p = base.copy()
                    sums_p = dm_p[:n, :n].sum(axis=0)
                    _nj_reduce_nb_p(dm_p[:n, :n], sums_p, i, j, *args, is_nj)

                    # Serial and parallel Numba are bit-exact; cross-compiler
                    # comparison against Cython allows FMA rounding tolerance.
                    npt.assert_array_equal(
                        dm_p[:n - 1, :n - 1], dm_s[:n - 1, :n - 1]
                    )
                    npt.assert_array_equal(sums_p[:n - 1], sums_s[:n - 1])
                    npt.assert_allclose(
                        dm_s[:n - 1, :n - 1],
                        dm_cy[:n - 1, :n - 1],
                        rtol=rtol,
                        atol=rtol,
                    )
                    npt.assert_allclose(
                        sums_s[:n - 1], sums_cy[:n - 1], rtol=rtol, atol=rtol
                    )

    def test_engine_fast_policy(self):
        import skbio.tree._nj as nj_module

        # Multithreaded OpenMP Cython wins even when Numba is available.
        with mock.patch.object(nj_module, "_get_num_threads", return_value=4), \
             mock.patch.object(nj_module, "NUMBA_AVAILABLE", True):
            self.assertEqual(_resolve_nj_engine("fast"), "cython")

        # Single-thread Cython (e.g., no OpenMP) falls back to Numba if installed.
        if NUMBA_AVAILABLE:
            self.assertEqual(
                _resolve_nj_engine("fast", gpu_resident=True), "numba"
            )
            with mock.patch.object(nj_module, "NUMBA_AVAILABLE", False):
                self.assertEqual(
                    _resolve_nj_engine("fast", gpu_resident=True), "cython"
                )
            with mock.patch.object(nj_module, "_get_num_threads", return_value=1):
                self.assertEqual(_resolve_nj_engine("fast"), "numba")

        # Without Numba installed, fast always resolves to Cython.
        with mock.patch.object(nj_module, "_get_num_threads", return_value=1), \
             mock.patch.object(nj_module, "NUMBA_AVAILABLE", False):
            self.assertEqual(_resolve_nj_engine("fast"), "cython")

    def test_engine_fast_end_to_end(self):
        for fn in (nj, bionj):
            self._assert_trees_close(
                fn(self.dm1, engine="fast"),
                fn(self.dm1, engine="cython"),
                self.dm1.ids,
            )

    def test_engine_global_config(self):
        set_config("compute_engine", "fast")
        for fn in (nj, bionj):
            self._assert_trees_close(
                fn(self.dm1), fn(self.dm1, engine="cython"), self.dm1.ids
            )
        if NUMBA_AVAILABLE:
            set_config("compute_engine", "numba")
            for fn in (nj, bionj):
                self._assert_trees_close(
                    fn(self.dm1), fn(self.dm1, engine="cython"), self.dm1.ids
                )

    def test_engine_bad_value_raises(self):
        dm = self.dm1.copy()
        before = dm.data.copy()
        for fn in (nj, bionj):
            with self.assertRaisesRegex(ValueError, "engine='julia' is not supported"):
                fn(dm, inplace=True, engine="julia")
        # Invalid engine must fail before mutating caller data even with inplace=True.
        npt.assert_array_equal(dm.data, before)

    def test_engine_numba_missing_raises(self):
        import builtins
        import skbio.tree._nj as nj_module

        real_import = builtins.__import__

        def fake_import(name, *args, **kwargs):
            if name == "numba":
                raise ImportError("no numba")
            return real_import(name, *args, **kwargs)

        with mock.patch("builtins.__import__", side_effect=fake_import), \
             mock.patch.object(nj_module, "NUMBA_AVAILABLE", False):
            with self.assertRaisesRegex(ImportError, "optional numba dependency"):
                nj(self.dm1, engine="numba")
            with self.assertRaisesRegex(ImportError, "optional numba dependency"):
                bionj(self.dm1, engine="numba")
            # engine='fast' degrades gracefully to cython when numba is absent
            self.assertEqual(
                str(nj(self.dm1, engine="fast")),
                str(nj(self.dm1, engine="cython")),
            )

    @skipIf(NUMBA_AVAILABLE, "covers the branch taken when numba is absent")
    def test_engine_numba_absent_real_env(self):
        with self.assertRaises(ImportError):
            nj(self.dm1, engine="numba")
        self.assertEqual(
            str(nj(self.dm1, engine="fast")),
            str(nj(self.dm1, engine="cython")),
        )


class NjArrayAPITests(TestCase, ArrayAPITestMixin):
    r"""Array API portability tests for ``nj`` and ``bionj``."""

    def setUp(self):
        self.dm1_data = np.array(
            [[0, 5, 9, 9, 8],
             [5, 0, 10, 10, 9],
             [9, 10, 0, 8, 7],
             [9, 10, 8, 0, 3],
             [8, 9, 7, 3, 0]],
            dtype=np.float64,
        )
        self.dm1_ids = list("abcde")

        # Non-additive fixture where BioNJ differs from NJ.
        self.dm3_data = np.array(
            [[0, 5, 4, 7, 6, 8],
             [5, 0, 7, 10, 9, 11],
             [4, 7, 0, 7, 6, 8],
             [7, 10, 7, 0, 5, 9],
             [6, 9, 6, 5, 0, 8],
             [8, 11, 8, 9, 8, 0]],
            dtype=np.float64,
        )
        self.dm3_ids = [str(i) for i in range(6)]

        # Negative branch length fixture.
        self.dm4_data = np.array(
            [[0, 5, 9, 9, 800],
             [5, 0, 10, 10, 9],
             [9, 10, 0, 8, 7],
             [9, 10, 8, 0, 3],
             [800, 9, 7, 3, 0]],
            dtype=np.float64,
        )

        # Deterministic noisy 20-taxon fixture (no exact Q ties).
        rng = np.random.default_rng(7)
        noisy = rng.uniform(0.05, 1.0, (20, 20))
        noisy = (noisy + noisy.T) / 2.0
        np.fill_diagonal(noisy, 0.0)
        self.noisy_data = noisy
        self.noisy_ids = [f"t{i}" for i in range(20)]

        # Trivial 3-taxon fixture.
        self.dm_tri_data = np.array(
            [[0, 3, 2], [3, 0, 3], [2, 3, 0]], dtype=np.float64
        )
        self.dm_tri_ids = list("abc")

        # Duplicate-taxa fixture exercising v_ij == 0 fallback in BioNJ.
        self.dm_dup_data = np.array(
            [[0, 0, 0, 1],
             [0, 0, 0, 1],
             [0, 0, 0, 1],
             [1, 1, 1, 0]],
            dtype=np.float64,
        )

        # Negative intermediate pair variance (v_ij < 0) in BioNJ.
        self.dm_vneg_data = np.array(
            [[0, 64, 125, 125, 64, 8],
             [64, 0, 27, 27, 27, 1],
             [125, 27, 0, 125, 125, 27],
             [125, 27, 125, 0, 125, 27],
             [64, 27, 125, 125, 0, 1],
             [8, 1, 27, 27, 1, 0]],
            dtype=np.float64,
        )

    def _assert_trees_match(self, obs, exp, ids, atol=1e-9):
        self.assertEqual(obs.compare_rfd(exp, rooted=False), 0.0)
        npt.assert_allclose(
            obs.cophenet(endpoints=ids).data,
            exp.cophenet(endpoints=ids).data,
            rtol=1e-7,
            atol=atol,
        )

    @array_backends("numpy", "torch", "cupy")
    def test_nj_backends(self, xp, device):
        ties = np.where(np.eye(6, dtype=bool), 0.0, 2.0)
        cases = [
            (self.dm1_data, self.dm1_ids),
            (self.noisy_data, self.noisy_ids),
            (self.dm_tri_data, self.dm_tri_ids),
            (ties, [str(i) for i in range(6)]),
        ]
        for data, ids in cases:
            ref = nj(DistanceMatrix(data, ids))
            dm = DistanceMatrix(self.make_array(xp, device, data), ids)
            obs = nj(dm)
            self._assert_trees_match(obs, ref, ids)

    @array_backends("numpy", "torch", "cupy")
    def test_bionj_backends(self, xp, device):
        exact_cases = [
            (self.dm1_data, self.dm1_ids),
            (self.dm3_data, self.dm3_ids),
            (self.dm_tri_data, self.dm_tri_ids),
            (self.dm_dup_data, list("abcd")),
            (self.dm_vneg_data, list("abcdef")),
        ]
        for data, ids in exact_cases:
            ref = bionj(DistanceMatrix(data, ids))
            dm = DistanceMatrix(self.make_array(xp, device, data), ids)
            obs = bionj(dm)
            self._assert_trees_match(obs, ref, ids)

        # On larger non-additive matrices, the final Q join at n = 4 has an
        # algebraic tie between complementary pairs; 1-ULP sum-order differences
        # across CPU/GPU backends can flip that pick, preserving the unrooted
        # topology while slightly changing the final BioNJ reduction weights.
        # Verify exact join agreement through n = 5 and identical topology.
        ref_lm = _bionj(self.noisy_data.copy())
        obs_lm = _agglomerate(
            self.make_array(xp, device, self.noisy_data.copy()), bionj=True
        )
        k = self.noisy_data.shape[0] - 4
        npt.assert_array_equal(obs_lm[:k, :2], ref_lm[:k, :2])
        npt.assert_allclose(obs_lm[:k], ref_lm[:k], rtol=1e-7, atol=1e-9)
        ref_t = bionj(DistanceMatrix(self.noisy_data, self.noisy_ids))
        obs_t = bionj(
            DistanceMatrix(self.make_array(xp, device, self.noisy_data), self.noisy_ids)
        )
        self.assertEqual(obs_t.compare_rfd(ref_t, rooted=False), 0.0)

    @array_backends("numpy", "torch", "cupy")
    def test_float32_backends(self, xp, device):
        for fn in (nj, bionj):
            ref = fn(DistanceMatrix(self.dm1_data.astype(np.float32), self.dm1_ids))
            dm = DistanceMatrix(
                self.make_array(xp, device, self.dm1_data, dtype=xp.float32),
                self.dm1_ids,
            )
            self._assert_trees_match(fn(dm), ref, self.dm1_ids, atol=1e-4)

        # Noisy 20-taxon float32: NJ matches full cophenet; BioNJ matches
        # topology and joins down to n = 5 (same n = 4 tie behavior).
        ref_nj = nj(DistanceMatrix(self.noisy_data.astype(np.float32), self.noisy_ids))
        dm_n = DistanceMatrix(
            self.make_array(xp, device, self.noisy_data, dtype=xp.float32),
            self.noisy_ids,
        )
        self._assert_trees_match(nj(dm_n), ref_nj, self.noisy_ids, atol=1e-4)
        ref_bio = bionj(
            DistanceMatrix(self.noisy_data.astype(np.float32), self.noisy_ids)
        )
        self.assertEqual(bionj(dm_n).compare_rfd(ref_bio, rooted=False), 0.0)

    @array_backends("numpy", "torch", "cupy")
    def test_condensed_backends(self, xp, device):
        cvec = DistanceMatrix(self.dm3_data, self.dm3_ids).condensed_form()
        for fn in (nj, bionj):
            ref = fn(DistanceMatrix(self.dm3_data, self.dm3_ids))
            for inplace in (False, True):
                arr = self.make_array(xp, device, cvec)
                before = _to_numpy(arr).copy()
                dm = DistanceMatrix(arr, self.dm3_ids, condensed=True)
                obs = fn(dm, inplace=inplace)
                self._assert_trees_match(obs, ref, self.dm3_ids)
                # Condensed input buffer must never be mutated even when inplace=True.
                npt.assert_array_equal(_to_numpy(dm.data), before)

    @array_backends("numpy", "torch", "cupy")
    def test_inplace_backends(self, xp, device):
        for fn in (nj, bionj):
            ref = fn(DistanceMatrix(self.dm3_data, self.dm3_ids))

            # inplace=False preserves caller's buffer untouched.
            arr = self.make_array(xp, device, self.dm3_data.copy())
            before = _to_numpy(arr).copy()
            dm = DistanceMatrix(arr, self.dm3_ids)
            obs_copy = fn(dm, inplace=False)
            self._assert_trees_match(obs_copy, ref, self.dm3_ids)
            npt.assert_array_equal(_to_numpy(dm.data), before)

            # inplace=True mutates the caller's 2-D buffer in place.
            obs_ip = fn(dm, inplace=True)
            self._assert_trees_match(obs_ip, ref, self.dm3_ids)
            self.assertFalse(np.array_equal(_to_numpy(dm.data), before))

    @array_backends("numpy", "torch", "cupy")
    def test_neg_as_zero_and_parallel_backends(self, xp, device):
        ids = list("abcde")
        for fn in (nj, bionj):
            dm = DistanceMatrix(self.make_array(xp, device, self.dm4_data), ids)
            t_raw = fn(dm, neg_as_zero=False)
            self.assertLess(t_raw.find("b").length, 0.0)
            t_clip = fn(dm, neg_as_zero=True, parallel=False)
            for node in t_clip.postorder(include_self=False):
                self.assertGreaterEqual(node.length, 0.0)
            with self.assertRaises(TypeError):
                fn(dm, unknown_option=True)

    @array_backends("torch", "cupy")
    def test_device_retention_and_cpu_torch_fast_path(self, xp, device):
        # GPU-resident matrices must stay on-device (no host copy).
        # CPU-resident PyTorch tensors use a zero-copy NumPy view so they run
        # on the compiled Cython/Numba CPU kernels instead of _nj_minq_xp.
        import skbio.tree._nj as nj_mod

        if device == "cpu":
            # Row-contiguous CPU PyTorch bypasses _nj_minq_xp completely.
            def _fail_xp(*args, **kwargs):
                raise AssertionError("_nj_minq_xp should not run on CPU PyTorch")

            arr = self.make_array(xp, device, self.dm3_data.copy())
            dm = DistanceMatrix(arr, self.dm3_ids)
            ref = nj(DistanceMatrix(self.dm3_data, self.dm3_ids))
            with mock.patch.object(nj_mod, "_nj_minq_xp", side_effect=_fail_xp):
                self._assert_trees_match(nj(dm), ref, self.dm3_ids)
                bionj_ref = bionj(DistanceMatrix(self.dm3_data, self.dm3_ids))
                self._assert_trees_match(bionj(dm), bionj_ref, self.dm3_ids)
                # inplace=True mutates the caller's PyTorch tensor via zero-copy view.
                before = _to_numpy(arr).copy()
                self._assert_trees_match(nj(dm, inplace=True), ref, self.dm3_ids)
                self.assertFalse(np.array_equal(_to_numpy(arr), before))

            # Autograd leaf tensor works with inplace=False (detached copy).
            t_grad = xp.tensor(
                self.dm3_data.copy(), dtype=xp.float64, requires_grad=True
            )
            self._assert_trees_match(
                nj(DistanceMatrix(t_grad, self.dm3_ids), inplace=False),
                ref,
                self.dm3_ids,
            )

            # Column-contiguous (transposed) CPU PyTorch takes zero-copy .T fast path.
            t_col = xp.tensor(self.dm3_data.copy(), dtype=xp.float64).T
            before_col = _to_numpy(t_col).copy()
            with mock.patch.object(nj_mod, "_nj_minq_xp", side_effect=_fail_xp):
                self._assert_trees_match(
                    nj(DistanceMatrix(t_col, self.dm3_ids), inplace=True),
                    ref,
                    self.dm3_ids,
                )
            self.assertFalse(np.array_equal(_to_numpy(t_col), before_col))

            # Double-strided CPU PyTorch with inplace=True stays on xp path.
            n = self.dm3_data.shape[0]
            t_big = xp.zeros((2 * n, 2 * n), dtype=xp.float64)
            t_big[::2, ::2] = xp.tensor(self.dm3_data, dtype=xp.float64)
            self._assert_trees_match(
                nj(DistanceMatrix(t_big[::2, ::2], self.dm3_ids), inplace=True),
                ref,
                self.dm3_ids,
            )
            return

        seen = []
        real_nj_red = nj_mod._nj_reduce
        real_wt_red = nj_mod._reduce_weighted

        def spy_nj(dm_, sums_, i, j, n, d_ij_, xp=np):
            seen.append((dm_, sums_))
            return real_nj_red(dm_, sums_, i, j, n, d_ij_, xp=xp)

        def spy_wt(mat_, sums_, i, j, n_1, lam, mu, c, xp=np):
            seen.append((mat_, sums_))
            return real_wt_red(mat_, sums_, i, j, n_1, lam, mu, c, xp=xp)

        dm = DistanceMatrix(self.make_array(xp, device, self.dm3_data), self.dm3_ids)
        with mock.patch.object(nj_mod, "_nj_reduce", side_effect=spy_nj):
            nj(dm)
        self.assertGreater(len(seen), 0)
        for mat_, sums_ in seen:
            self.assert_type_preserved(mat_, xp, device)
            self.assert_type_preserved(sums_, xp, device)

        seen.clear()
        with mock.patch.object(nj_mod, "_reduce_weighted", side_effect=spy_wt):
            bionj(dm)
        self.assertGreater(len(seen), 0)
        for mat_, sums_ in seen:
            self.assert_type_preserved(mat_, xp, device)
            self.assert_type_preserved(sums_, xp, device)

    def test_nj_minq_xp_numpy_direct(self):
        # Exercise _nj_minq_xp directly on NumPy so the Array API Q-minimum
        # kernel is covered under ordinary NumPy-only CI.
        for dtype in (np.float64, np.float32):
            for data in (self.dm1_data, self.dm3_data, self.noisy_data):
                arr = data.astype(dtype)
                n = arr.shape[0]
                sums = arr.sum(axis=0)
                idx = np.arange(n)
                mask_ge = idx[:, None] >= idx[None, :]
                qbuf = np.empty((n * n,), dtype=dtype)
                self.assertEqual(
                    _nj_minq_xp(np, arr, sums, mask_ge, qbuf),
                    nj_minq_cy(arr, sums),
                )

    def test_unsupported_backend_raises(self):
        import skbio.tree._nj as nj_mod

        dm = DistanceMatrix(self.dm1_data, self.dm1_ids)
        for fake_backend in ("jax", "dask"):
            with mock.patch.object(
                nj_mod, "_get_backend_name", return_value=fake_backend
            ):
                pattern = (
                    f"Array backend '{fake_backend}' is not supported.*"
                    r"np\.asarray"
                )
                for fn in (nj, bionj):
                    with self.assertRaisesRegex(TypeError, pattern):
                        fn(dm)

        # If dask is installed, also verify with a real Dask-backed DistanceMatrix.
        try:
            import dask.array as da
        except ImportError:
            da = None
        if da is not None:
            dm_da = DistanceMatrix(da.from_array(self.dm1_data), self.dm1_ids)
            for fn in (nj, bionj):
                with self.assertRaisesRegex(
                    TypeError, r"Array backend 'dask' is not supported.*np\.asarray"
                ):
                    fn(dm_da)

    def test_array_api_doc_tables(self):
        for fn in (nj, bionj):
            doc = fn.__doc__
            self.assertIn("Python array API standard", doc)
            self.assertIn("NumPy", doc)
            self.assertIn("PyTorch", doc)
            self.assertIn("CuPy", doc)
            self.assertNotIn("JAX", doc)
            self.assertNotIn("Dask", doc)

    @numba_code
    @array_backends("numpy", "torch", "cupy")
    def test_numba_engine_backends(self, xp, device):
        ties = np.where(np.eye(8, dtype=bool), 0.0, 2.0)
        for engine in ("numba", "fast"):
            for data, ids in (
                (self.dm1_data, self.dm1_ids),
                (self.dm3_data, self.dm3_ids),
                (self.dm_tri_data, self.dm_tri_ids),
                (self.dm_dup_data, list("abcd")),
                (self.dm_vneg_data, list("abcdef")),
                (ties, [str(i) for i in range(8)]),
            ):
                for fn in (nj, bionj):
                    ref = fn(DistanceMatrix(data, ids))
                    dm = DistanceMatrix(self.make_array(xp, device, data), ids)
                    self._assert_trees_match(fn(dm, engine=engine), ref, ids)

            # Noisy 20-taxon matrix: NJ matches full cophenet; BioNJ matches topology.
            dm_n = DistanceMatrix(
                self.make_array(xp, device, self.noisy_data), self.noisy_ids
            )
            ref_nj = nj(DistanceMatrix(self.noisy_data, self.noisy_ids))
            self._assert_trees_match(nj(dm_n, engine=engine), ref_nj, self.noisy_ids)
            ref_bio = bionj(DistanceMatrix(self.noisy_data, self.noisy_ids))
            self.assertEqual(
                bionj(dm_n, engine=engine).compare_rfd(ref_bio, rooted=False), 0.0
            )

    @numba_code
    @array_backends("numpy", "torch", "cupy")
    def test_numba_engine_float32_backends(self, xp, device):
        for fn in (nj, bionj):
            ref = fn(DistanceMatrix(self.dm1_data.astype(np.float32), self.dm1_ids))
            dm = DistanceMatrix(
                self.make_array(xp, device, self.dm1_data, dtype=xp.float32),
                self.dm1_ids,
            )
            self._assert_trees_match(
                fn(dm, engine="numba"), ref, self.dm1_ids, atol=1e-4
            )

        dm_n = DistanceMatrix(
            self.make_array(xp, device, self.noisy_data, dtype=xp.float32),
            self.noisy_ids,
        )
        ref_nj = nj(DistanceMatrix(self.noisy_data.astype(np.float32), self.noisy_ids))
        self._assert_trees_match(
            nj(dm_n, engine="numba"), ref_nj, self.noisy_ids, atol=1e-4
        )
        ref_bio = bionj(
            DistanceMatrix(self.noisy_data.astype(np.float32), self.noisy_ids)
        )
        self.assertEqual(
            bionj(dm_n, engine="numba").compare_rfd(ref_bio, rooted=False), 0.0
        )

    @numba_code
    @array_backends("numpy", "torch", "cupy")
    def test_numba_engine_condensed_and_inplace_backends(self, xp, device):
        cvec = DistanceMatrix(self.dm3_data, self.dm3_ids).condensed_form()
        for fn in (nj, bionj):
            ref = fn(DistanceMatrix(self.dm3_data, self.dm3_ids))

            # Condensed input never mutated even with inplace=True.
            arr_c = self.make_array(xp, device, cvec)
            before_c = _to_numpy(arr_c).copy()
            dm_c = DistanceMatrix(arr_c, self.dm3_ids, condensed=True)
            self._assert_trees_match(
                fn(dm_c, inplace=True, engine="numba"), ref, self.dm3_ids
            )
            npt.assert_array_equal(_to_numpy(dm_c.data), before_c)

            # 2-D inplace=False preserves caller; inplace=True mutates caller.
            arr = self.make_array(xp, device, self.dm3_data.copy())
            before = _to_numpy(arr).copy()
            dm = DistanceMatrix(arr, self.dm3_ids)
            self._assert_trees_match(
                fn(dm, inplace=False, engine="numba"), ref, self.dm3_ids
            )
            npt.assert_array_equal(_to_numpy(dm.data), before)
            self._assert_trees_match(
                fn(dm, inplace=True, engine="numba"), ref, self.dm3_ids
            )
            self.assertFalse(np.array_equal(_to_numpy(dm.data), before))

    @numba_code
    @array_backends("torch", "cupy")
    def test_gpu_kernel_is_used_on_device_input(self, xp, device):
        import skbio.stats.distance._gpu as gpu_mod
        import skbio.tree._nj as nj_mod
        from skbio.util._array import _get_backend_name

        if device == "cpu":
            self.skipTest("needs a device-resident CuPy or PyTorch matrix")
        arr = self.make_array(xp, device, self.dm3_data)
        if gpu_mod._numba_gpu_module_for(arr) is None:
            self.skipTest("Numba GPU module is not available on this host")

        nj_mod._nj_gpu_kernels.clear()
        dm = DistanceMatrix(arr, self.dm3_ids)
        nj(dm, engine="numba")
        self.assertTrue(nj_mod._nj_gpu_kernels, "dispatch never reached GPU kernel")
        self.assertNotIn(_get_backend_name(xp), gpu_mod._unavailable)

        # engine='fast' also uses the fused GPU kernel on GPU-resident inputs.
        nj_mod._nj_gpu_kernels.clear()
        bionj(dm, engine="fast")
        self.assertTrue(nj_mod._nj_gpu_kernels, "fast engine did not use GPU kernel")

    @numba_code
    @array_backends("torch", "cupy")
    def test_gpu_device_mismatch_and_failure_fallback(self, xp, device):
        import skbio.stats.distance._gpu as gpu_mod
        import skbio.tree._nj as nj_mod
        from skbio.util._array import _get_backend_name

        if device == "cpu":
            self.skipTest("needs a device-resident CuPy or PyTorch matrix")
        arr = self.make_array(xp, device, self.dm3_data)
        dm = DistanceMatrix(arr, self.dm3_ids)
        ref = nj(DistanceMatrix(self.dm3_data, self.dm3_ids))

        # Non-default GPU device falls back cleanly to _agglomerate without
        # launching the Numba GPU kernel or poisoning _unavailable.
        with (
            mock.patch.object(nj_mod, "_gpu_device_matches", return_value=False),
            mock.patch.object(
                nj_mod, "_agglomerate_gpu", side_effect=AssertionError("should skip")
            ),
        ):
            obs = nj(dm, engine="numba")
            self._assert_trees_match(obs, ref, self.dm3_ids)

        # Conservative device check: inability to query active GPU returns False.
        fake_gpu = mock.Mock()
        fake_gpu.get_current_device.side_effect = RuntimeError("no context")
        self.assertFalse(nj_mod._gpu_device_matches(fake_gpu, arr))

        # Pre-mutation setup/compile error warns once and falls back cleanly.
        if gpu_mod._numba_gpu_module_for(arr) is None:
            self.skipTest("Numba GPU module is not available on this host")
        saved = set(gpu_mod._unavailable)
        try:
            gpu_mod._unavailable.discard(_get_backend_name(xp))
            nj_mod._nj_gpu_kernels.clear()
            with (
                mock.patch.object(
                    nj_mod,
                    "_build_nj_gpu_kernels",
                    side_effect=RuntimeError("compile boom"),
                ),
                self.assertWarnsRegex(
                    UserWarning, "The Numba GPU kernel could not be used"
                ),
            ):
                obs = nj(dm, engine="numba")
                self._assert_trees_match(obs, ref, self.dm3_ids)
            self.assertIn(_get_backend_name(xp), gpu_mod._unavailable)
        finally:
            gpu_mod._unavailable.clear()
            gpu_mod._unavailable.update(saved)

        # Post-mutation GPU error must propagate directly instead of falling
        # back to _agglomerate on an already-corrupted matrix.
        real_get_kernel = nj_mod._get_kernel

        def _failing_after_step0(*args, **kwargs):
            k_scan, real_k_join = real_get_kernel(*args, **kwargs)
            calls = [0]

            class _FailingJoin:
                def __getitem__(self, cfg):
                    bound = real_k_join[cfg]

                    def _call(*kargs):
                        if calls[0] == 0:
                            calls[0] += 1
                            return bound(*kargs)
                        raise RuntimeError("mid-run CUDA error")

                    return _call

            return k_scan, _FailingJoin()

        saved = set(gpu_mod._unavailable)
        try:
            gpu_mod._unavailable.discard(_get_backend_name(xp))
            with (
                mock.patch.object(
                    nj_mod, "_get_kernel", side_effect=_failing_after_step0
                ),
                mock.patch.object(
                    nj_mod,
                    "_agglomerate",
                    side_effect=AssertionError("must not fall back after mutation"),
                ),
                self.assertRaisesRegex(RuntimeError, "mid-run CUDA error"),
            ):
                nj(dm, engine="numba")
            self.assertNotIn(_get_backend_name(xp), gpu_mod._unavailable)
        finally:
            gpu_mod._unavailable.clear()
            gpu_mod._unavailable.update(saved)

    @numba_code
    @array_backends("torch", "cupy")
    def test_gpu_differential_against_cpu(self, xp, device):
        import skbio.stats.distance._gpu as gpu_mod
        import skbio.tree._nj as nj_mod

        if device == "cpu":
            self.skipTest("needs a device-resident CuPy or PyTorch matrix")
        probe = self.make_array(xp, device, self.dm3_data)
        gpu = gpu_mod._numba_gpu_module_for(probe)
        if gpu is None:
            self.skipTest("Numba GPU module is not available on this host")

        cases = [
            (5, 11), (8, 22), (13, 33), (25, 44), (48, 55),
            (7, 66), (16, 77), (32, 88),
        ]
        for dtype, xp_dt, rtol, atol in (
            (np.float64, xp.float64, 1e-7, 1e-9),
            (np.float32, xp.float32, 1e-4, 1e-4),
        ):
            for n, seed in cases:
                rng = np.random.default_rng(seed)
                raw = rng.uniform(0.05, 1.0, (n, n))
                raw = ((raw + raw.T) * 0.5).astype(dtype)
                np.fill_diagonal(raw, 0.0)
                ids = [f"t{k}" for k in range(n)]

                # NJ: full topology and cophenetic agreement.
                ref_nj = nj(DistanceMatrix(raw, ids), engine="cython")
                dm_g = DistanceMatrix(
                    self.make_array(xp, device, raw, dtype=xp_dt), ids
                )
                obs_nj = nj(dm_g, engine="numba")
                self._assert_trees_match(obs_nj, ref_nj, ids, atol=atol)

                # BioNJ: exact joins and lengths through n = 5, identical topology.
                ref_lm = _bionj(raw.copy(), engine="cython")
                obs_lm = nj_mod._agglomerate_gpu(
                    gpu, self.make_array(xp, device, raw, dtype=xp_dt),
                    bionj=True, xp=xp,
                )
                k = n - 4
                npt.assert_array_equal(obs_lm[:k, :2], ref_lm[:k, :2])
                npt.assert_allclose(
                    obs_lm[:k, 2:], ref_lm[:k, 2:], rtol=rtol, atol=atol
                )
                ref_bio = _tree_from_linkmat(ref_lm, ids, rooted=False)
                obs_bio = _tree_from_linkmat(obs_lm, ids, rooted=False)
                self.assertEqual(obs_bio.compare_rfd(ref_bio, rooted=False), 0.0)

    @numba_code
    @array_backends("torch", "cupy")
    def test_gpu_nondefault_stream(self, xp, device):
        import skbio.stats.distance._gpu as gpu_mod
        from skbio.util._array import _get_backend_name

        if device == "cpu":
            self.skipTest("needs a device-resident CuPy or PyTorch matrix")
        probe = self.make_array(xp, device, self.dm3_data)
        if gpu_mod._numba_gpu_module_for(probe) is None:
            self.skipTest("Numba GPU module is not available on this host")

        backend = _get_backend_name(xp)
        ref_nj = nj(DistanceMatrix(self.noisy_data, self.noisy_ids), engine="cython")
        ref_bio = bionj(
            DistanceMatrix(self.noisy_data, self.noisy_ids), engine="cython"
        )

        if backend == "torch":
            stream = xp.cuda.Stream()
            ctx = xp.cuda.stream(stream)
        else:
            stream = xp.cuda.Stream(non_blocking=True)
            ctx = stream

        with ctx:
            # Populate matrix asynchronously on the non-default stream.
            arr = self.make_array(xp, device, self.noisy_data)
            arr = (arr + arr.T) * 0.5
            dm = DistanceMatrix(arr, self.noisy_ids)
            obs_nj = nj(dm, engine="numba")
            obs_bio = bionj(dm, engine="numba")

        self._assert_trees_match(obs_nj, ref_nj, self.noisy_ids)
        self.assertEqual(obs_bio.compare_rfd(ref_bio, rooted=False), 0.0)


if __name__ == "__main__":
    main()
