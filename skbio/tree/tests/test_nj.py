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
from unittest import TestCase, main, mock

import numpy as np
import numpy.testing as npt

from skbio import DistanceMatrix, TreeNode
from skbio.stats.distance import DistanceMatrixError
from skbio.util import get_data_path
from skbio.tree._c_nj import OPENMP, _get_num_threads, nj_minq_cy, nj_minq_cy_p
from skbio.tree._nj import nj, _nj, _tree_from_linkmat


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
        npt.assert_array_equal(obs, [
            [0.0, 1.0, 0.9176900000000002, 0.7689099999999999],
            [7.0, 2.0, 0.42026875000000014, 0.35793125],
            [6.0, 5.0, 0.11752500000000005, 0.15167499999999995],
            [9.0, 4.0, 0.039818749999999986, 0.15393125000000005],
            [10.0, 3.0, 0.02695624999999993, 0.28469375],
            [8.0, 11.0, 0.04648124999999992, 0.0]])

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
        npt.assert_array_equal(_nj(_near_tie_matrix(1e-9)), [
            [0.0, 1.0, -0.4999999998333333, 1.4999999998333333],
            [5.0, 2.0, 1.50000000025, 2.00000000025],
            [4.0, 3.0, 2.0, 2.0],
            [6.0, 7.0, 0.99999999975, 0.0]])
        npt.assert_array_equal(_nj(_near_tie_matrix(-1e-9)), [
            [0.0, 2.0, -0.5000000005, 1.4999999995],
            [5.0, 1.0, 1.5000000005, 2.0],
            [3.0, 4.0, 2.0, 2.0],
            [6.0, 7.0, 1.0, 0.0]])

    def test_near_tie_ulp(self):
        # at the float64 noise floor: one ulp of d(0,2) is absorbed by the
        # rounding of the Q comparison, and the exact tie resolves to (0,1);
        # two ulps survive and flip the selection to (0,2)
        tie = [
            [0.0, 1.0, -0.5, 1.5],
            [5.0, 2.0, 1.5, 2.0],
            [4.0, 3.0, 2.0, 2.0],
            [6.0, 7.0, 1.0, 0.0]]
        for delta in (0.0, 2**-52, -(2**-52)):
            dm = _near_tie_matrix(delta)
            self.assertEqual(nj_minq_cy(dm, dm.sum(axis=0)), (0, 1))
            npt.assert_array_equal(_nj(dm), tie)
        dm = _near_tie_matrix(-(2**-51))
        self.assertEqual(nj_minq_cy(dm, dm.sum(axis=0)), (0, 2))
        npt.assert_array_equal(_nj(dm), [
            [0.0, 2.0, -0.5000000000000002, 1.4999999999999998],
            [5.0, 1.0, 1.5, 2.0],
            [3.0, 4.0, 2.0, 2.0],
            [6.0, 7.0, 1.0, 0.0]])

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
        # the Cython Q-minimum kernel takes general (strided) memoryviews; a
        # padded, non-contiguous view must yield the same selection as the
        # equivalent contiguous matrix. This pins the memoryview contract of
        # the kernel signature against accidental contiguity requirements
        rng = np.random.default_rng(99)
        x = rng.random((7, 4))
        dm = np.sqrt(((x[:, None] - x[None]) ** 2).sum(-1))
        np.fill_diagonal(dm, 0)
        sums = dm.sum(axis=0)
        self.assertEqual(nj_minq_cy(dm, sums), (2, 4))
        wide = np.zeros((7, 16))
        wide[:, ::2][:, :7] = dm
        view = wide[:, ::2][:, :7]
        self.assertFalse(view.flags["C_CONTIGUOUS"])
        self.assertEqual(nj_minq_cy(view, sums), (2, 4))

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
        with mock.patch.object(nj_module, "OPENMP", False):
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
        npt.assert_array_equal(_nj(data.copy()), _nj(data.copy(), parallel=128))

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
            if nj_module.OPENMP and _get_num_threads() > 1:
                with self.assertRaises(AssertionError):
                    _nj(data.copy(), parallel=True)
                with self.assertRaises(AssertionError):
                    _nj(data.copy())  # default threshold 128 <= 600
            else:
                _nj(data.copy(), parallel=True)  # silently serial

    def test_invalid_value(self):
        # a non-numeric threshold raises TypeError where parallelism is
        # available; builds without OpenMP never evaluate the threshold
        if not (OPENMP and _get_num_threads() > 1):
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


if __name__ == "__main__":
    main()
