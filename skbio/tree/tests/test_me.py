# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from unittest import TestCase, main
from heapq import heapify

import numpy as np
import numpy.testing as npt
from scipy.spatial.distance import squareform

from skbio import DistanceMatrix, TreeNode
from skbio.util import get_data_path
from skbio.tree import spr
from skbio.tree._me import (
    gme,
    bme,
    nni,
    _prepare_dm,
    _parse_parallel,
    _parse_tol,
    _cond_n,
    _to_treenode,
    _from_treenode,
    _root_from_treenode,
    _insert_taxon_treenode,
    _avgdist_matrix_naive,
    _avgdist_taxon_naive,
    _swap_branches_treenode,
)
from skbio.tree._c_me import (
    _preorder,
    _postorder,
    _calc_tacts,
    _calc_sizes,
    _calc_deeps,
    _calc_pairs,
    _insert_taxon,
    _swap_branches,
    _avgdist_matrix,
    _avgdist_matrix_p,
    _bal_avgdist_matrix,
    _bal_avgdist_matrix_p,
    _avgdist_taxon,
    _avgdist_taxon_p,
    _bal_avgdist_taxon,
    _bal_avgdist_taxon_p,
    _avgdist_d2_insert,
    _bal_avgdist_insert,
    _ols_lengths,
    _ols_lengths_d2,
    _bal_lengths,
    _ols_min_branch_d2,
    _ols_min_branch_d2_p,
    _bal_min_branch,
    _bal_min_branch_p,
    _avgdist_swap,
    _bal_avgdist_swap,
    _ols_all_swaps,
    _ols_corner_swaps,
    _bal_all_swaps,
    _spr_apply,
    _reindex_preorder,
    _bal_spr_search,
    _ols_spr_search,
    _get_num_threads,
    _bal_insert_plan,
    _clade_chunk,
    _bal_avgdist_chunk,
    _bal_update_spine,
    _bal_avgdist_nest,
    _bal_avgdist_flat,
)


def _check_tree(tree, n=None):
    """Check the integrity of an array-based tree structure.

    A tree is represented by a 2D integer array of four columns:

        0. Left child index, or 0 if a tip.
        1. Right child index, or taxon index if a tip.
        2. Parent index, or 0 if root.
        3. Sibling index, or 0 if root.

    """
    if n is None:
        n = tree.shape[0]
    for i in range(n):
        left, right = tree[i, 0], tree[i, 1]
        if left == 0:
            assert i == 0 or right != 0
        else:
            assert tree[left, 2] == tree[right, 2] == i
            assert tree[left, 3] == right
            assert tree[right, 3] == left


class MeTests(TestCase):

    def setUp(self):
        # Example 1
        # This newick string was confirmed against http://www.trex.uqam.ca/ which
        # generated the following (isomorphic) newick string:
        # (d:2.0000,e:1.0000,(c:4.0000,(a:2.0000,b:3.0000):3.0000):2.0000);
        #           /-b
        # -a-------|
        #          |          /-c
        #           \--------|
        #                    |          /-e
        #                     \--------|
        #                               \-d
        self.dm1 = np.array([
            [0,  5,  9,  9,  8],
            [5,  0, 10, 10,  9],
            [9, 10,  0,  8,  7],
            [9, 10,  8,  0,  3],
            [8,  9,  7,  3,  0],
        ], dtype=float)
        self.taxa1 = list("abcde")
        self.nwk1 = "(b:3.0,(c:4.0,(e:1.0,d:2.0):2.0):3.0)a:2.0;"
        self.tree1 = np.array([
            [1, 2, 0, 0],  # 0: a (root)
            [0, 1, 0, 2],  # 1: b
            [3, 4, 0, 1],  # 2: (c,(e,d))
            [0, 2, 2, 4],  # 3: c
            [5, 6, 2, 3],  # 4: (e,d)
            [0, 4, 4, 6],  # 5: e
            [0, 3, 4, 5],  # 6: d
        ])
        self.lens1 = np.array([2, 3, 3, 4, 2, 1, 2], dtype=float)

        # preorder and postorder and indices for reverse mapping
        self.preodr1 = np.array([0, 1, 2, 3, 4, 5, 6])
        self.preidx1 = np.array([0, 1, 2, 3, 4, 5, 6])
        self.posodr1 = np.array([1, 3, 5, 6, 4, 2, 0])
        self.posidx1 = np.array([6, 0, 5, 1, 4, 2, 3])

        # per-node information
        # number of descending tips (i.e., taxa) (incl. self)
        self.tacts1 = np.array([4, 1, 3, 1, 2, 1, 1])

        # number of descending nodes (incl. self)
        self.sizes1 = np.array([7, 1, 5, 1, 3, 1, 1])

        # number of branches to root (i.e., depth)
        self.deeps1 = np.array([0, 1, 1, 2, 2, 3, 3])

        # number of ancestor-descendant pairs
        self.pairs1 = np.array([12, 0, 6, 0, 2, 0, 0])

        # An unfinished tree for example 1 (missing e)
        #           /-b
        # -a-------|
        #          |          /-c
        #           \--------|
        #                     \-d
        self.nwk1m1 = "(b:3.0,(c:4.0,d:4.0):3.0)a:2.0;"
        self.tree1m1 = np.array([
            [1, 2, 0, 0],  # 0: a (root)
            [0, 1, 0, 2],  # 1: b
            [3, 4, 0, 1],  # 2: (c,d)
            [0, 2, 2, 4],  # 3: c
            [0, 3, 2, 3],  # 4: d
            [0, 0, 0, 0],  # 5: empty
            [0, 0, 0, 0],  # 6: empty
        ])
        self.preodr1m1 = np.array([0, 1, 2, 3, 4, 0, 0])
        self.preidx1m1 = np.array([0, 1, 2, 3, 4, 0, 0])
        self.posodr1m1 = np.array([1, 3, 4, 2, 0, 0, 0])
        self.posidx1m1 = np.array([4, 0, 3, 1, 2, 0, 0])
        self.tacts1m1 = np.array([3, 1, 2, 1, 1, 0, 0])
        self.sizes1m1 = np.array([5, 1, 3, 1, 1, 0, 0])
        self.deeps1m1 = np.array([0, 1, 1, 2, 2, 0, 0])
        self.pairs1m1 = np.array([6, 0, 2, 0, 0, 0, 0])

        # An alternative tree for example 1 (less ladder-like)
        #                     /-b
        #           /--------|
        #          |          \-d
        # -a-------|
        #          |          /-e
        #           \--------|
        #                     \-c
        self.nwk1v2 = "((b,d),(e,c))a;"
        self.tree1v2 = np.array([
            [1, 2, 0, 0],  # 0: a (root)
            [3, 4, 0, 2],  # 1: (b,d)
            [5, 6, 0, 1],  # 2: (e,c)
            [0, 1, 1, 4],  # 3: b
            [0, 3, 1, 3],  # 4: d
            [0, 4, 2, 6],  # 5: e
            [0, 2, 2, 5],  # 6: c
        ])
        self.preodr1v2 = np.array([0, 1, 3, 4, 2, 5, 6])
        self.preidx1v2 = np.array([0, 1, 4, 2, 3, 5, 6])
        self.posodr1v2 = np.array([3, 4, 1, 5, 6, 2, 0])
        self.posidx1v2 = np.array([6, 2, 5, 0, 1, 3, 4])
        self.tacts1v2 = np.array([4, 2, 2, 1, 1, 1, 1])
        self.sizes1v2 = np.array([7, 3, 3, 1, 1, 1, 1])
        self.deeps1v2 = np.array([0, 1, 1, 2, 2, 2, 2])
        self.pairs1v2 = np.array([10, 2, 2, 0, 0, 0, 0])

        # Example 2
        # This example was adopted from the Phylip manual:
        # https://phylipweb.github.io/phylip/doc/neighbor.html
        #           /-Mouse
        # -Bovine--|
        #          |          /-Gibbon
        #           \--------|
        #                    |          /-Orang
        #                     \--------|
        #                              |          /-Gorilla
        #                               \--------|
        #                                        |          /-Human
        #                                         \--------|
        #                                                   \-Chimp
        self.dm2 = np.array([
            [0.0000, 1.6866, 1.7198, 1.6606, 1.5243, 1.6043, 1.5905],
            [1.6866, 0.0000, 1.5232, 1.4841, 1.4465, 1.4389, 1.4629],
            [1.7198, 1.5232, 0.0000, 0.7115, 0.5958, 0.6179, 0.5583],
            [1.6606, 1.4841, 0.7115, 0.0000, 0.4631, 0.5061, 0.4710],
            [1.5243, 1.4465, 0.5958, 0.4631, 0.0000, 0.3484, 0.3083],
            [1.6043, 1.4389, 0.6179, 0.5061, 0.3484, 0.0000, 0.2692],
            [1.5905, 1.4629, 0.5583, 0.4710, 0.3083, 0.2692, 0.0000]
        ])
        self.taxa2 = [
            "Bovine", "Mouse", "Gibbon", "Orang", "Gorilla", "Chimp", "Human"
        ]
        self.nwk2 = (
            "(Mouse:0.76891,(Gibbon:0.372875,(Orang:0.2705917,(Gorilla:0.1525417,"
            "(Human:0.1240375,Chimp:0.1451625):0.0412083):0.03939583):0.0326305)"
            ":0.42026875)Bovine:0.91769;"
        )
        self.tree2 = np.array([
            [ 1,  2,  0,  0],
            [ 0,  1,  0,  2],
            [ 3,  4,  0,  1],
            [ 0,  2,  2,  4],
            [ 5,  6,  2,  3],
            [ 0,  3,  4,  6],
            [ 7,  8,  4,  5],
            [ 0,  4,  6,  8],
            [ 9, 10,  6,  7],
            [ 0,  6,  8, 10],
            [ 0,  5,  8,  9],
        ])
        self.lens2 = np.array([
            0.91769, 0.76891, 0.42026875, 0.372875, 0.0326305, 0.2705917, 0.03939583,
            0.1525417, 0.0412083, 0.1240375, 0.1451625,
        ])
        self.preodr2 = np.array([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10])
        self.preidx2 = np.array([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10])
        self.posodr2 = np.array([1, 3, 5, 7, 9, 10, 8, 6, 4, 2, 0])
        self.posidx2 = np.array([10, 0, 9, 1, 8, 2, 7, 3, 6, 4, 5])
        self.tacts2 = np.array([6, 1, 5, 1, 4, 1, 3, 1, 2, 1, 1])
        self.sizes2 = np.array([11, 1, 9, 1, 7, 1, 5, 1, 3, 1, 1])
        self.deeps2 = np.array([0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5])
        self.pairs2 = np.array([30, 0, 20, 0, 12, 0, 6, 0, 2, 0, 0])

        # Example 3
        # This example uses the same distance matrix as example 2, but with simplified
        # taxon names and different (less ladder-like) tree topology.
        #                               /-d
        #                     /--------|
        #           /--------|          \-c
        #          |         |
        # -a-------|          \-e
        #          |
        #          |          /-b
        #           \--------|
        #                     \-f
        self.dm3 = self.dm2.copy()
        self.taxa3 = list("abcdefg")
        self.nwk3 = "(((d,c),e),(b,f))a;"
        self.tree3 = np.array([
            [1, 2, 0, 0],  # 0, root (a)
            [3, 4, 0, 2],  # 1, ((d,c),e)
            [5, 6, 0, 1],  # 2, (b,f)
            [7, 8, 1, 4],  # 3, (d,c)
            [0, 4, 1, 3],  # 4, e
            [0, 1, 2, 6],  # 5, b
            [0, 5, 2, 5],  # 6, f
            [0, 3, 3, 8],  # 7, d
            [0, 2, 3, 7],  # 8, c
            [0, 0, 0, 0],  # reserved for g's link
            [0, 0, 0, 0],  # reserved for g
        ])
        self.preodr3 = np.array([0, 1, 3, 7, 8, 4, 2, 5, 6, 0, 0])
        self.preidx3 = np.array([0, 1, 6, 2, 5, 7, 8, 3, 4, 0, 0])
        self.posodr3 = np.array([7, 8, 3, 4, 1, 5, 6, 2, 0, 0, 0])
        self.posidx3 = np.array([8, 4, 7, 2, 3, 5, 6, 0, 1, 0, 0])
        self.tacts3 = np.array([5, 3, 2, 2, 1, 1, 1, 1, 1, 0, 0])
        self.sizes3 = np.array([9, 5, 3, 3, 1, 1, 1, 1, 1, 0, 0])
        self.deeps3 = np.array([0, 1, 1, 2, 2, 2, 2, 3, 3, 0, 0])
        self.pairs3 = np.array([16, 6, 2, 2, 0, 0, 0, 0, 0, 0, 0])

        # Example 4
        # This example is based on example 3, with the last taxon g inserted as the
        # sibling of e.
        #                               /-d
        #                     /--------|
        #                    |          \-c
        #           /--------|
        #          |         |          /-e
        #          |          \--------|
        # -a-------|                    \-g
        #          |
        #          |          /-b
        #           \--------|
        #                     \-f
        self.dm4 = self.dm3.copy()
        self.taxa4 = self.taxa3.copy()
        self.nwk4 = "(((d,c),(e,g)),(b,f))a;"
        self.tree4 = np.array([
            [ 1,  2,  0,  0],  # 0, root (a)
            [ 3,  9,  0,  2],  # 1, ((d,c),(e,g))
            [ 5,  6,  0,  1],  # 2, (b,f)
            [ 7,  8,  1,  9],  # 3, (d,c)
            [ 0,  4,  9, 10],  # 4, e
            [ 0,  1,  2,  6],  # 5, b
            [ 0,  5,  2,  5],  # 6, f
            [ 0,  3,  3,  8],  # 7, d
            [ 0,  2,  3,  7],  # 8, c
            [ 4, 10,  1,  3],  # 9, (e,g)
            [ 0,  6,  9,  4],  # 10, g
        ])
        self.preodr4 = np.array([0, 1, 3, 7, 8, 9, 4, 10, 2, 5, 6])
        self.preidx4 = np.array([0, 1, 8, 2, 6, 9, 10, 3, 4, 5, 7])
        self.posodr4 = np.array([7, 8, 3, 4, 10, 9, 1, 5, 6, 2, 0])
        self.posidx4 = np.array([10, 6, 9, 2, 3, 7, 8, 0, 1, 5, 4])
        self.tacts4 = np.array([6, 4, 2, 2, 1, 1, 1, 1, 1, 2, 1])
        self.sizes4 = np.array([11, 7, 3, 3, 1, 1, 1, 1, 1, 3, 1])
        self.deeps4 = np.array([0, 1, 1, 2, 3, 2, 2, 3, 3, 2, 3])
        self.pairs4 = np.array([22, 10, 2, 2, 0, 0, 0, 0, 0, 2, 0])

        # Example 5
        # This dm can yield negative branch lengths.
        self.dm5 = np.array([
            [0,  5,  9,  9,  800],
            [5,  0, 10, 10,  9],
            [9, 10,  0,  8,  7],
            [9, 10,  8,  0,  3],
            [800,  9,  7,  3,  0],
        ], dtype=float)
        self.taxa5 = list("abcde")
        self.nwk5 = "(b:-129,(c:-95,(d:-130,e:133):101):102,a:134);"

        # Example 6
        # This is a relatively large example, used to demonstrate the parallelizaton
        # planning process in BME.
        self.nwk6 = "(((3,(5,6)4)2,(((10,11)9,(13,14)12)8,(16,17)15)7)1,18)0;"
        #                               /-3
        #                     /2-------|
        #                    |         |          /-5
        #                    |          \4-------|
        #                    |                    \-6
        #                    |
        #           /1-------|                              /-10
        #          |         |                    /9-------|
        #          |         |                   |          \-11
        #          |         |          /8-------|
        #          |         |         |         |          /-13
        #          |         |         |          \12------|
        # -0-------|          \7-------|                    \-14
        #          |                   |
        #          |                   |          /-16
        #          |                    \15------|
        #          |                              \-17
        #          |
        #           \-18

    def test_gme(self):
        """The entire tree building workflow."""
        obs = gme(DistanceMatrix(self.dm1, self.taxa1))
        exp = TreeNode.read([self.nwk1])
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)

        obs = gme(DistanceMatrix(self.dm2, self.taxa2))
        exp = TreeNode.read([self.nwk2])
        self.assertEqual(obs.compare_rfd(exp), 0)

        # float32
        obs = gme(DistanceMatrix(self.dm2.astype("float32"), self.taxa2))
        exp = TreeNode.read([self.nwk2])
        self.assertEqual(obs.compare_rfd(exp), 0)

        # non-contiguous data
        obs = gme(DistanceMatrix(np.asfortranarray(self.dm2), self.taxa2))
        exp = TreeNode.read([self.nwk2])
        self.assertEqual(obs.compare_rfd(exp), 0)

        # parallelization (C- and F-contiguous)
        obs = gme(DistanceMatrix(self.dm2, self.taxa2), parallel=True)
        self.assertEqual(obs.compare_rfd(exp), 0)
        obs = gme(
            DistanceMatrix(np.asfortranarray(self.dm2), self.taxa2), parallel=True
        )
        self.assertEqual(obs.compare_rfd(exp), 0)

        # clip to zero
        dm = DistanceMatrix(self.dm5, self.taxa5)
        obs = gme(dm, neg_as_zero=False)
        exp = TreeNode.read([self.nwk5])
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)
        for taxon in ("b", "c", "d"):
            self.assertTrue(obs.find(taxon).length < 0)
        obs = gme(dm, neg_as_zero=True)
        for taxon in ("b", "c", "d"):
            self.assertEqual(obs.find(taxon).length, 0)

    def test_gme_condensed(self):
        """The entire tree building workflow."""
        obs = gme(DistanceMatrix(self.dm1, self.taxa1, condensed=True))
        exp = TreeNode.read([self.nwk1])
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)

        obs = gme(DistanceMatrix(self.dm2, self.taxa2, condensed=True))
        exp = TreeNode.read([self.nwk2])
        self.assertEqual(obs.compare_rfd(exp), 0)

        # clip to zero
        dm = DistanceMatrix(self.dm5, self.taxa5, condensed=True)
        obs = gme(dm, neg_as_zero=False)
        exp = TreeNode.read([self.nwk5])
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)
        for taxon in ("b", "c", "d"):
            self.assertTrue(obs.find(taxon).length < 0)
        obs = gme(dm, neg_as_zero=True)
        for taxon in ("b", "c", "d"):
            self.assertEqual(obs.find(taxon).length, 0)

    def test_gme_real(self):
        """Test on a real dataset with 100 taxa."""
        dm = DistanceMatrix.read(get_data_path("mp100.phy"))
        obs = gme(dm, neg_as_zero=False, parallel=False)
        exp = TreeNode.read(get_data_path("mp100.gme.nwk"))
        self.assertEqual(obs.compare_rfd(exp), 0.0)
        self.assertAlmostEqual(obs.compare_cophenet(exp), 0.0)

        # parallel mode matches serial mode bit-for-bit (float64 and float32)
        obs_p = gme(dm, neg_as_zero=False, parallel=10)
        self.assertEqual(str(obs_p), str(obs))
        dm32 = DistanceMatrix(dm.data.astype("float32"), dm.ids)
        obs32_s = gme(dm32, neg_as_zero=False, parallel=False)
        obs32_p = gme(dm32, neg_as_zero=False, parallel=10)
        self.assertEqual(str(obs32_p), str(obs32_s))

    def test_bme(self):
        """The entire tree building workflow."""
        # simple integer example
        obs = bme(DistanceMatrix(self.dm1, self.taxa1))
        exp = TreeNode.read([self.nwk1])
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)

        # simple float example
        obs = bme(DistanceMatrix(self.dm2, self.taxa2))
        exp = TreeNode.read([self.nwk2])
        self.assertEqual(obs.compare_rfd(exp), 0)

        # float32
        obs = bme(DistanceMatrix(self.dm2.astype("float32"), self.taxa2))
        exp = TreeNode.read([self.nwk2])
        self.assertEqual(obs.compare_rfd(exp), 0)

        # non-contiguous data
        obs = bme(DistanceMatrix(np.asfortranarray(self.dm2), self.taxa2))
        exp = TreeNode.read([self.nwk2])
        self.assertEqual(obs.compare_rfd(exp), 0)

        # parallelization
        obs = bme(DistanceMatrix(self.dm2, self.taxa2), parallel=True)
        exp = TreeNode.read([self.nwk2])
        self.assertEqual(obs.compare_rfd(exp), 0)

        # clip to zero
        dm = DistanceMatrix(self.dm5, self.taxa5)
        obs = bme(dm, neg_as_zero=False)
        for taxon in ("b", "c", "d"):
            self.assertTrue(obs.find(taxon).length < 0)
        obs = bme(dm, neg_as_zero=True)
        for taxon in ("b", "c", "d"):
            self.assertEqual(obs.find(taxon).length, 0)

    def test_bme_condensed(self):
        """The entire tree building workflow."""
        obs = bme(DistanceMatrix(self.dm1, self.taxa1, condensed=True))
        exp = TreeNode.read([self.nwk1])
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)

        obs = bme(DistanceMatrix(self.dm2, self.taxa2, condensed=True))
        exp = TreeNode.read([self.nwk2])
        self.assertEqual(obs.compare_rfd(exp), 0)

        # clip to zero
        dm = DistanceMatrix(self.dm5, self.taxa5, condensed=True)
        obs = bme(dm, neg_as_zero=False)
        for taxon in ("b", "c", "d"):
            self.assertTrue(obs.find(taxon).length < 0)
        obs = bme(dm, neg_as_zero=True)
        for taxon in ("b", "c", "d"):
            self.assertEqual(obs.find(taxon).length, 0)

    def test_bme_real(self):
        """Test on a real dataset with 100 taxa."""
        dm = DistanceMatrix.read(get_data_path("mp100.phy"))
        obs = bme(dm, neg_as_zero=False)
        exp = TreeNode.read(get_data_path("mp100.bme.nwk"))
        self.assertEqual(obs.compare_rfd(exp), 0.0)
        self.assertAlmostEqual(obs.compare_cophenet(exp), 0.0)

        # disable parallelization (no effect, since tree is small)
        obs = bme(dm, neg_as_zero=False, parallel=False)
        self.assertAlmostEqual(obs.compare_cophenet(exp), 0.0)

        # always enable parallelization
        obs = bme(dm, neg_as_zero=False, parallel=True)
        self.assertAlmostEqual(obs.compare_cophenet(exp), 0.0)

        # specify a threshold for parallelization
        # (50 will not enter phase 3)
        obs = bme(dm, neg_as_zero=False, parallel=50)
        self.assertAlmostEqual(obs.compare_cophenet(exp), 0.0)
        # (15 will enter phase 3)
        obs = bme(dm, neg_as_zero=False, parallel=15)
        self.assertAlmostEqual(obs.compare_cophenet(exp), 0.0)

        # float32 + phase 3 parallel matches serial bit-for-bit
        dm32 = DistanceMatrix(dm.data.astype("float32"), dm.ids)
        obs32_s = bme(dm32, neg_as_zero=False, parallel=False)
        obs32_p = bme(dm32, neg_as_zero=False, parallel=15)
        self.assertEqual(str(obs32_s), str(obs32_p))

    def test_nni(self):
        """The entire tree rearrangement workflow."""
        # Test if NNI can convert an incorrect tree into the groud truth tree.

        # Example 1: In this simple example, FastNNI and BNNI should produce the same
        # topology and branch lengths.
        tree = TreeNode.read([self.nwk1v2])
        tree.append(TreeNode(tree.name, tree.length))
        tree.name, tree.length = None, None

        dm = DistanceMatrix(self.dm1, self.taxa1)

        exp = TreeNode.read([self.nwk1])
        exp.append(TreeNode(exp.name, exp.length))
        exp.name, exp.length = None, None

        obs = nni(tree, dm, balanced=False)
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)

        obs = nni(tree, dm, balanced=True)
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)

        dm = DistanceMatrix(self.dm1.astype("float32"), self.taxa1)
        for balanced in True, False:
            obs = nni(tree, dm, balanced=balanced)
            self.assertEqual(obs.compare_rfd(exp), 0)
            self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)

        # Example 4: The same, except for branch lengths.
        tree = TreeNode.read([self.nwk4])
        tree.append(TreeNode(tree.name, tree.length))
        tree.name, tree.length = None, None

        dm = DistanceMatrix(self.dm4, self.taxa4)

        exp = TreeNode.read([self.nwk2])
        exp.append(TreeNode(exp.name, exp.length))
        exp.name, exp.length = None, None
        taxonmap = dict(zip(self.taxa2, self.taxa4))
        for tip in exp.tips():
            tip.name = taxonmap[tip.name]

        obs = nni(tree, dm, balanced=False)
        self.assertEqual(obs.compare_rfd(exp), 0)

        obs = nni(tree, dm, balanced=True)
        self.assertEqual(obs.compare_rfd(exp), 0)

        # clip to zero
        dm = DistanceMatrix(self.dm5, self.taxa5)
        tree = TreeNode.read(["(((a,b),d),(c,e));"])
        obs = nni(tree, dm, balanced=False, neg_as_zero=False)
        exp = TreeNode.read([self.nwk5])
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)
        for taxon in ("b", "c", "d"):
            self.assertTrue(obs.find(taxon).length < 0)
        obs = nni(tree, dm, balanced=False, neg_as_zero=True)
        for taxon in ("b", "c", "d"):
            self.assertEqual(obs.find(taxon).length, 0)

        # 3-taxon trees (unrooted and rooted, across taxon orderings)
        base_d = {"a": 1.0, "b": 2.0, "c": 3.0}
        for ids in (["a", "b", "c"], ["b", "a", "c"], ["c", "a", "b"]):
            mat = [[0 if i == j else base_d[i] + base_d[j] for j in ids] for i in ids]
            dm3 = DistanceMatrix(mat, ids)
            for nwk in ("(a,b,c);", "(a,(b,c));", "(b,(a,c));"):
                tree3 = TreeNode.read([nwk])
                for balanced in True, False:
                    obs = nni(tree3, dm3, balanced=balanced)
                    for t, exp_len in base_d.items():
                        self.assertAlmostEqual(obs.find(t).length, exp_len)

        # rooted 5-taxon tree where taxa[0] is attached directly to the binary root
        dm = DistanceMatrix(self.dm1, self.taxa1)
        tree_rooted = TreeNode.read(["(a,((b,e),(c,d)));"])
        exp = TreeNode.read([self.nwk1])
        exp.append(TreeNode(exp.name, exp.length))
        exp.name, exp.length = None, None
        for balanced in True, False:
            obs = nni(tree_rooted, dm, balanced=balanced)
            self.assertEqual(obs.compare_rfd(exp), 0)
            self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)

    def test_nni_condensed(self):
        """The entire tree rearrangement workflow."""
        # Test if NNI can convert an incorrect tree into the groud truth tree.

        # Example 1: In this simple example, FastNNI and BNNI should produce the same
        # topology and branch lengths.
        tree = TreeNode.read([self.nwk1v2])
        tree.append(TreeNode(tree.name, tree.length))
        tree.name, tree.length = None, None

        dm = DistanceMatrix(self.dm1, self.taxa1, condensed=True)

        exp = TreeNode.read([self.nwk1])
        exp.append(TreeNode(exp.name, exp.length))
        exp.name, exp.length = None, None

        obs = nni(tree, dm, balanced=False)
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)

        obs = nni(tree, dm, balanced=True)
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)

        # Example 4: The same, except for branch lengths.
        tree = TreeNode.read([self.nwk4])
        tree.append(TreeNode(tree.name, tree.length))
        tree.name, tree.length = None, None

        dm = DistanceMatrix(self.dm4, self.taxa4, condensed=True)

        exp = TreeNode.read([self.nwk2])
        exp.append(TreeNode(exp.name, exp.length))
        exp.name, exp.length = None, None
        taxonmap = dict(zip(self.taxa2, self.taxa4))
        for tip in exp.tips():
            tip.name = taxonmap[tip.name]

        obs = nni(tree, dm, balanced=False)
        self.assertEqual(obs.compare_rfd(exp), 0)

        obs = nni(tree, dm, balanced=True)
        self.assertEqual(obs.compare_rfd(exp), 0)

        # clip to zero
        dm = DistanceMatrix(self.dm5, self.taxa5, condensed=True)
        tree = TreeNode.read(["(((a,b),d),(c,e));"])
        obs = nni(tree, dm, balanced=False, neg_as_zero=False)
        exp = TreeNode.read([self.nwk5])
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)
        for taxon in ("b", "c", "d"):
            self.assertTrue(obs.find(taxon).length < 0)
        obs = nni(tree, dm, balanced=False, neg_as_zero=True)
        for taxon in ("b", "c", "d"):
            self.assertEqual(obs.find(taxon).length, 0)

    def test_nni_real(self):
        """Test on a real dataset with 100 taxa."""
        dm = DistanceMatrix.read(get_data_path("mp100.phy"))
        dm32 = DistanceMatrix(dm.data.astype("float32"), dm.ids)

        # FastNNI
        tree = TreeNode.read(get_data_path("mp100.gme.nwk"))
        obs = nni(tree, dm, balanced=False, neg_as_zero=False)
        exp = TreeNode.read(get_data_path("mp100.gme.nni.nwk"))
        self.assertNotEqual(obs.compare_rfd(tree), 0.0)
        self.assertEqual(obs.compare_rfd(exp), 0.0)
        self.assertAlmostEqual(obs.compare_cophenet(exp), 0.0)

        # FastNNI parallel (float64 and float32) matches serial bit-for-bit
        obs_p = nni(tree, dm, balanced=False, neg_as_zero=False, parallel=10)
        self.assertEqual(str(obs_p), str(obs))
        obs32_s = nni(tree, dm32, balanced=False, neg_as_zero=False, parallel=False)
        obs32_p = nni(tree, dm32, balanced=False, neg_as_zero=False, parallel=10)
        self.assertEqual(str(obs32_p), str(obs32_s))

        # BNNI
        tree = TreeNode.read(get_data_path("mp100.bme.nwk"))
        obs = nni(tree, dm, balanced=True, neg_as_zero=False)
        exp = TreeNode.read(get_data_path("mp100.bme.nni.nwk"))
        self.assertNotEqual(obs.compare_rfd(tree), 0.0)
        self.assertEqual(obs.compare_rfd(exp), 0.0)
        self.assertAlmostEqual(obs.compare_cophenet(exp), 0.0)

        # BNNI parallel (float64 and float32) matches serial bit-for-bit
        obs_p = nni(tree, dm, balanced=True, neg_as_zero=False, parallel=10)
        self.assertEqual(str(obs_p), str(obs))
        obs32_s = nni(tree, dm32, balanced=True, neg_as_zero=False, parallel=False)
        obs32_p = nni(tree, dm32, balanced=True, neg_as_zero=False, parallel=10)
        self.assertEqual(str(obs32_p), str(obs32_s))

    def test_spr(self):
        """Test public spr() across small examples, dtypes, and edge cases."""
        # Example 1: recover ground-truth tree (balanced & OLS, float64 & float32,
        # condensed & Fortran-contiguous inputs).
        tree = TreeNode.read([self.nwk1v2])
        tree.append(TreeNode(tree.name, tree.length))
        tree.name, tree.length = None, None
        orig_nwk = str(tree)

        exp = TreeNode.read([self.nwk1])
        exp.append(TreeNode(exp.name, exp.length))
        exp.name, exp.length = None, None

        for dm in (
            DistanceMatrix(self.dm1, self.taxa1),
            DistanceMatrix(self.dm1.astype("float32"), self.taxa1),
            DistanceMatrix(self.dm1, self.taxa1, condensed=True),
            DistanceMatrix(np.asfortranarray(self.dm1), self.taxa1),
        ):
            for balanced in (True, False):
                obs = spr(tree, dm, balanced=balanced)
                self.assertEqual(obs.compare_rfd(exp), 0)
                self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)

        # Input tree must not be mutated.
        self.assertEqual(str(tree), orig_nwk)

        # Example 4: recover ground-truth topology.
        tree = TreeNode.read([self.nwk4])
        tree.append(TreeNode(tree.name, tree.length))
        tree.name, tree.length = None, None
        dm = DistanceMatrix(self.dm4, self.taxa4)

        exp = TreeNode.read([self.nwk2])
        exp.append(TreeNode(exp.name, exp.length))
        exp.name, exp.length = None, None
        taxonmap = dict(zip(self.taxa2, self.taxa4))
        for tip in exp.tips():
            tip.name = taxonmap[tip.name]

        for balanced in (True, False):
            obs = spr(tree, dm, balanced=balanced)
            self.assertEqual(obs.compare_rfd(exp), 0)

        # neg_as_zero clipping
        dm = DistanceMatrix(self.dm5, self.taxa5)
        tree = TreeNode.read(["(((a,b),d),(c,e));"])
        obs = spr(tree, dm, balanced=False, neg_as_zero=False)
        exp = TreeNode.read([self.nwk5])
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)
        for taxon in ("b", "c", "d"):
            self.assertLess(obs.find(taxon).length, 0)
        obs = spr(tree, dm, balanced=False, neg_as_zero=True)
        for taxon in ("b", "c", "d"):
            self.assertEqual(obs.find(taxon).length, 0)

        # 3-taxon trees (unrooted and rooted, serial and forced parallel)
        base_d = {"a": 1.0, "b": 2.0, "c": 3.0}
        for ids in (["a", "b", "c"], ["b", "a", "c"]):
            mat = [[0 if i == j else base_d[i] + base_d[j] for j in ids] for i in ids]
            dm3 = DistanceMatrix(mat, ids)
            for nwk in ("(a,b,c);", "(a,(b,c));", "(b,(a,c));"):
                tree3 = TreeNode.read([nwk])
                for balanced in (True, False):
                    for par in (False, True):
                        obs = spr(tree3, dm3, balanced=balanced, parallel=par)
                        for t, exp_len in base_d.items():
                            self.assertAlmostEqual(obs.find(t).length, exp_len)

        # Rooted 5-taxon tree with taxa[0] directly attached to binary root
        dm = DistanceMatrix(self.dm1, self.taxa1)
        tree_rooted = TreeNode.read(["(a,((b,e),(c,d)));"])
        exp = TreeNode.read([self.nwk1])
        exp.append(TreeNode(exp.name, exp.length))
        exp.name, exp.length = None, None
        for balanced in (True, False):
            obs = spr(tree_rooted, dm, balanced=balanced)
            self.assertEqual(obs.compare_rfd(exp), 0)
            self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)

    def test_spr_real(self):
        """Test spr() on real 100-taxon dataset (balanced & OLS, serial & parallel)."""
        dm = DistanceMatrix.read(get_data_path("mp100.phy"))
        dm32 = DistanceMatrix(dm.data.astype("float32"), dm.ids)

        def _tree_len(tn):
            return sum(node.length for node in tn.traverse(include_self=False))

        # Balanced SPR (BSPR)
        tree_bme = TreeNode.read(get_data_path("mp100.bme.nwk"))
        tree_bnni = TreeNode.read(get_data_path("mp100.bme.nni.nwk"))
        obs = spr(tree_bme, dm, balanced=True, neg_as_zero=False, parallel=False)
        self.assertNotEqual(obs.compare_rfd(tree_bme), 0.0)
        self.assertLess(_tree_len(obs), _tree_len(tree_bnni))
        self.assertAlmostEqual(_tree_len(obs), 7.76936885, places=6)

        obs_p = spr(tree_bme, dm, balanced=True, neg_as_zero=False, parallel=10)
        self.assertEqual(str(obs_p), str(obs))
        obs32_s = spr(tree_bme, dm32, balanced=True, neg_as_zero=False, parallel=False)
        obs32_p = spr(tree_bme, dm32, balanced=True, neg_as_zero=False, parallel=10)
        self.assertEqual(str(obs32_p), str(obs32_s))

        # OLS SPR
        tree_gme = TreeNode.read(get_data_path("mp100.gme.nwk"))
        tree_fnni = TreeNode.read(get_data_path("mp100.gme.nni.nwk"))
        obs = spr(tree_gme, dm, balanced=False, neg_as_zero=False, parallel=False)
        self.assertNotEqual(obs.compare_rfd(tree_gme), 0.0)
        self.assertLess(_tree_len(obs), _tree_len(tree_fnni))

        obs_p = spr(tree_gme, dm, balanced=False, neg_as_zero=False, parallel=10)
        self.assertEqual(str(obs_p), str(obs))
        obs32_s = spr(tree_gme, dm32, balanced=False, neg_as_zero=False, parallel=False)
        obs32_p = spr(tree_gme, dm32, balanced=False, neg_as_zero=False, parallel=10)
        self.assertEqual(str(obs32_p), str(obs32_s))

    def test_tol(self):
        """Test convergence tolerance `tol` for nni() and spr()."""
        self.assertEqual(_parse_tol(0), 0.0)
        self.assertEqual(_parse_tol(1e-7), 1e-7)
        self.assertAlmostEqual(_parse_tol(np.float32(1e-5)), 1e-5, places=10)
        for bad in (-1e-7, -1, np.nan):
            with self.assertRaises(ValueError):
                _parse_tol(bad)
        for bad in (True, False, np.bool_(True)):
            with self.assertRaises(TypeError):
                _parse_tol(bad)

        dm = DistanceMatrix(self.dm4, self.taxa4)
        tree = TreeNode.read([self.nwk4])
        tree.append(TreeNode(tree.name, tree.length))
        tree.name, tree.length = None, None

        for fn in (nni, spr):
            for balanced in (True, False):
                # Large tol prevents any swap while still assigning branch lengths.
                obs_stop = fn(tree, dm, balanced=balanced, tol=1e6)
                self.assertEqual(obs_stop.compare_rfd(tree), 0.0)
                self.assertIsNotNone(obs_stop.children[0].length)

                # tol=0 still recovers the optimal tree cleanly.
                obs_zero = fn(tree, dm, balanced=balanced, tol=0)
                self.assertNotEqual(obs_zero.compare_rfd(tree), 0.0)

                with self.assertRaises(ValueError):
                    fn(tree, dm, balanced=balanced, tol=-1.0)
                with self.assertRaises(TypeError):
                    fn(tree, dm, balanced=balanced, tol=True)

        # Float32 scalar promotion boundary: exact 1.0 improvement must pass
        # tol = nextafter(1.0, 0.0) and stop at tol = 1.0 across all 4 modes.
        d_exact = np.array(
            [[0, 4, 2, 4], [4, 0, 4, 2], [2, 4, 0, 4], [4, 2, 4, 0]],
            dtype=np.float32,
        )
        dm_ex = DistanceMatrix(d_exact, list("abcd"))
        t_ex = TreeNode.read(["(a,b,(c,d));"])
        tol_below = float(np.nextafter(1.0, 0.0))
        for fn in (nni, spr):
            for balanced in (True, False):
                obs_move = fn(t_ex, dm_ex, balanced=balanced, tol=tol_below)
                self.assertNotEqual(obs_move.compare_rfd(t_ex), 0.0)
                obs_hold = fn(t_ex, dm_ex, balanced=balanced, tol=1.0)
                self.assertEqual(obs_hold.compare_rfd(t_ex), 0.0)

        # Strict `> tol` on float32 quartet with exact theoretical reduction 0.25.
        d_q = np.array(
            [
                [0, 4.3, 3.9, 5.8],
                [4.3, 0, 4.4, 3.6],
                [3.9, 4.4, 0, 4.2],
                [5.8, 3.6, 4.2, 0],
            ],
            dtype=np.float32,
        )
        dm_q = DistanceMatrix(d_q, list("abcd"))
        obs_q = spr(t_ex, dm_q, balanced=True, tol=0.25)
        self.assertEqual(obs_q.compare_rfd(t_ex), 0.0)

        # Float32 genuine 1.788e-7 improvement (> default tol=1e-7) must not be
        # falsely rolled back due to per-branch float32 rounding.
        ks = {
            ("a", "b"): -34, ("a", "c"): -53, ("a", "d"): -53,
            ("b", "c"): 32, ("b", "d"): 20, ("c", "d"): 7,
        }
        ids4 = list("abcd")
        d_cop = np.zeros((4, 4), dtype=np.float32)
        for i, u in enumerate(ids4):
            for j, v in enumerate(ids4):
                if i < j:
                    d_cop[i, j] = d_cop[j, i] = np.float32(1.0 + ks[(u, v)] * 2.0**-23)
        dm_cop = DistanceMatrix(d_cop, ids4)
        obs_cop = spr(t_ex, dm_cop, balanced=True)
        self.assertNotEqual(obs_cop.compare_rfd(t_ex), 0.0)

        # 5-taxon float32 star tree: BNNI and FastNNI must terminate without cycling.
        x = np.array([2.6, 1.2, 1.0, 1.2, 8.1], dtype=np.float32)
        d_star = x[:, None] + x[None, :]
        np.fill_diagonal(d_star, 0)
        dm_star = DistanceMatrix(d_star, list("abcde"))
        t_star = TreeNode.read(["(a,b,(c,(d,e)));"])
        for fn in (nni, spr):
            for balanced in (True, False):
                obs_star = fn(t_star, dm_star, balanced=balanced, parallel=False)
                self.assertEqual(obs_star.count(tips=True), 5)

        # Caterpillar (comb) tree & SPR idempotence.
        rng = np.random.default_rng(7)
        m = 20
        mat = rng.uniform(0.1, 1.0, size=(m, m))
        mat = 0.5 * (mat + mat.T)
        np.fill_diagonal(mat, 0.0)
        ids_c = [f"t{i}" for i in range(m)]
        s = f"(t{m - 2},t{m - 1})"
        for i in range(m - 3, 0, -1):
            s = f"(t{i},{s})"
        comb = TreeNode.read([f"(t0,{s});"])
        dm_c = DistanceMatrix(mat, ids_c)
        for balanced in (True, False):
            t1 = spr(comb, dm_c, balanced=balanced)
            t2 = spr(t1, dm_c, balanced=balanced)
            self.assertEqual(t1.compare_rfd(t2), 0.0)

    def test_to_treenode(self):
        """Convert an array-based tree structure into a TreeNode object."""
        # entire tree
        obs = _to_treenode(self.tree1, self.taxa1)
        exp = TreeNode.read([self.nwk1])
        self.assertEqual(obs.compare_rfd(exp), 0)

        # with branch lengths
        obs = _to_treenode(self.tree1, self.taxa1, self.lens1)
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)

        # unroot
        obs = _to_treenode(self.tree1, self.taxa1, self.lens1, unroot=True)
        exp = TreeNode.read(["(b:3.0,(c:4.0,(e:1.0,d:2.0):2.0):3.0,a:2.0);"])
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)

        # incomplete tree
        obs = _to_treenode(self.tree1m1, self.taxa1)
        exp = TreeNode.read([self.nwk1m1])
        self.assertEqual(obs.compare_rfd(exp), 0)

        # another example
        obs = _to_treenode(self.tree2, self.taxa2, self.lens2)
        exp = TreeNode.read([self.nwk2])
        self.assertEqual(obs.compare_rfd(exp), 0)
        self.assertAlmostEqual(obs.compare_cophenet(exp, ignore_self=True), 0)

    def test_from_treenode(self):
        """Convert a TreeNode object into an array-based tree structure."""
        # a complete tree
        obj = TreeNode.read([self.nwk1])
        taxmap = {x: i for i, x in enumerate(self.taxa1)}
        n = len(taxmap) * 2 - 3
        obs = np.empty((n, 4), dtype=int)
        num = _from_treenode(obj, taxmap, obs)
        self.assertEqual(num, n)

        # check if tree topology is correct
        _check_tree(obs)

        # check if nodes are in preorder
        stack = np.empty(n, dtype=int)
        _preorder(order := np.empty(n, dtype=int), obs, stack)
        npt.assert_array_equal(order, np.arange(n))

        # check if tree topology matches expectation
        npt.assert_array_equal(obs, self.tree1)

        # an incomplete tree
        obj = TreeNode.read([self.nwk1m1])
        num = _from_treenode(obj, taxmap, obs)
        self.assertEqual(num, n - 2)
        _check_tree(obs, n - 2)
        obs[-2:] = 0  # fill unused cells before comparison
        npt.assert_array_equal(obs, self.tree1m1)

        # start from index 2
        _from_treenode(obj, taxmap, obs, pos=2)
        exp = np.array([[3, 4, 0, 0],
                        [0, 1, 2, 4],
                        [5, 6, 2, 3],
                        [0, 2, 4, 6],
                        [0, 3, 4, 5]])
        npt.assert_array_equal(obs[2:], exp)

        # non-binary tree
        obj = TreeNode.read(["((b,c,d),e)a;"])
        with self.assertRaises(ValueError) as cm:
            _from_treenode(obj, taxmap, obs)
        self.assertEqual(str(cm.exception), "Tree is not strictly bifurcating.")

        # another example
        obj = TreeNode.read([self.nwk3])
        taxmap = {x: i for i, x in enumerate(self.taxa3)}
        n = len(taxmap) * 2 - 3
        obs = np.empty((n, 4), dtype=int)
        _from_treenode(obj, taxmap, obs)
        _check_tree(obs, n - 2)
        # note: self.tree3 is not in preorder so we can't directly compare

    def test_root_from_treenode(self):
        """Convert TreeNode into tree array rooted at 1st taxon."""
        # Example 1: first move the root taxon ("a") to the child place, making the
        # tree trifurcating. This is the typical output of tree-building methods.
        obj = TreeNode.read([self.nwk1])
        obj.append(TreeNode(obj.name))
        obj.name = None

        # Now convert to array to see if it matches the reference.
        obs = _root_from_treenode(obj, self.taxa1)
        _check_tree(obs)
        npt.assert_array_equal(obs, self.tree1)

        # Test a different order of taxa. This time, taxon "c" will become the root.
        taxa = list("cadeb")
        obs = _root_from_treenode(obj, taxa)
        exp = np.array([
            [1, 4, 0, 0],  # c
            [2, 3, 0, 4],  # (e,d)
            [0, 3, 1, 3],  # e
            [0, 2, 1, 2],  # d
            [5, 6, 0, 1],  # (b,a)
            [0, 4, 4, 6],  # b
            [0, 1, 4, 5],  # a
        ])
        _check_tree(obs)
        npt.assert_array_equal(obs, exp)

        # Root the tree at an internal branch and test to recover the same result.
        obj = obj.find("e").parent
        obj = obj.root_at(above=True)
        self.assertEqual(len(obj.children), 2)
        obs = _root_from_treenode(obj, self.taxa1)
        _check_tree(obs)
        npt.assert_array_equal(obs, self.tree1)

        # Example 4: Test all possible roots (taxa).
        obj = TreeNode.read([self.nwk4])
        obj.append(TreeNode(obj.name))
        obj.name = None
        taxa = self.taxa4
        m = len(taxa)
        n = m * 2 - 3

        for i in range(m):
            # move target taxon to the first place
            taxon_ = taxa[i]
            taxa_ = [taxon_] + taxa[:i] + taxa[i + 1:]

            # use the algorithm to generate the array
            obs = _root_from_treenode(obj, taxa_)
            _check_tree(obs)

            # root the TreeNode object instead (slower) and generate the array
            obj_ = obj.root_at(taxon_)
            obj_.prune()

            taxmap = {x: i for i, x in enumerate(taxa_)}
            _from_treenode(obj_, taxmap, exp := np.empty((n, 4), dtype=int))
            npt.assert_array_equal(obs, exp)

        # non-binary trees
        taxa = list("abcde")
        nwks = [
            "((a,b,c),(d,e));",  # internal node has 3 children
            "((a),b,(c,(d,e)));",  # internal node has 1 child
            "(((b,c),((d,e),a)));",  # root has 1 child
            "((a,b),c,d,e);",  # root has 4 children
        ]
        for nwk in nwks:
            obj = TreeNode.read([nwk])
            self.assertRaises(ValueError, _root_from_treenode, obj, taxa)

    def test_preorder(self):
        """Perform preorder traversal."""
        n = self.tree1.shape[0]
        stack = np.full(n, 0)

        # entire tree
        _preorder(obs := np.full(n, 0), self.tree1, stack)
        npt.assert_array_equal(obs, self.preodr1)

        # given clade
        _preorder(obs := np.full(n, 0), self.tree1, stack, start=2)
        exp = np.array([2, 3, 4, 5, 6, 0, 0])
        npt.assert_array_equal(obs, exp)

        # alternative tree
        _preorder(obs := np.full(n, 0), self.tree1v2, stack)
        npt.assert_array_equal(obs, self.preodr1v2)

        # another example
        stack = np.full(n := self.tree3.shape[0], 0)
        _preorder(obs := np.full(n, 0), self.tree3, stack)
        npt.assert_array_equal(obs, self.preodr3)

    def test_postorder(self):
        """Perform postorder traversal."""
        n = self.tree1.shape[0]
        stack = np.full(n, 0)

        # entire tree
        _postorder(obs := np.full(n, 0), self.tree1, stack)
        npt.assert_array_equal(obs, self.posodr1)

        # given clade
        _postorder(obs := np.full(n, 0), self.tree1, stack, start=2)
        exp = np.array([3, 5, 6, 4, 2, 0, 0])
        npt.assert_array_equal(obs, exp)

        # alternative tree
        _postorder(obs := np.full(n, 0), self.tree1v2, stack)
        npt.assert_array_equal(obs, self.posodr1v2)

        # another example
        stack = np.full(n := self.tree3.shape[0], 0)
        _postorder(obs := np.full(n, 0), self.tree3, stack)
        npt.assert_array_equal(obs, self.posodr3)

    def test_insert_taxon_treenode(self):
        """Insert a taxon between a target node and its parent."""
        # insert into a regular branch
        obs = TreeNode.read([self.nwk1m1])
        _insert_taxon_treenode("e", obs.find("d"), obs)
        exp = TreeNode.read([self.nwk1])
        self.assertEqual(obs.compare_rfd(exp), 0)

        # insert into the root branch
        obs = TreeNode.read([self.nwk1m1])
        _insert_taxon_treenode("e", obs, obs)
        exp = TreeNode.read(["((b,(c,d)),e)a;"])
        self.assertEqual(obs.compare_rfd(exp), 0)

    def test_insert_taxon(self):
        """Insert a taxon between a target node and its parent."""
        # insert taxon e (4) above d (order=4, size=1)
        obs = self.tree1m1.copy(), self.preodr1m1.copy()
        _insert_taxon(4, 4, 1, *obs)
        exp = np.array([
            [1, 2, 0, 0],
            [0, 1, 0, 2],
            [3, 5, 0, 1],
            [0, 2, 2, 5],
            [0, 3, 5, 6],
            [4, 6, 2, 3],
            [0, 4, 5, 4],
        ]), np.array([
            0, 1, 2, 3, 5, 4, 6
        ])
        for o, e in zip(obs, exp):
            npt.assert_array_equal(o, e)

        # insert taxon e (4) above b (order=1, size=1)
        obs = self.tree1m1.copy(), self.preodr1m1.copy()
        _insert_taxon(4, 1, 1, *obs)
        exp = np.array([
            [5, 2, 0, 0],
            [0, 1, 5, 6],
            [3, 4, 0, 5],
            [0, 2, 2, 4],
            [0, 3, 2, 3],
            [1, 6, 0, 2],
            [0, 4, 5, 1],
        ]), np.array([
            0, 5, 1, 6, 2, 3, 4
        ])
        for o, e in zip(obs, exp):
            npt.assert_array_equal(o, e)

        # insert taxon e (4) above (c,d) (order=2, size=3)
        obs = self.tree1m1.copy(), self.preodr1m1.copy()
        _insert_taxon(4, 2, 3, *obs)
        exp = np.array([
            [1, 5, 0, 0],
            [0, 1, 0, 5],
            [3, 4, 5, 6],
            [0, 2, 2, 4],
            [0, 3, 2, 3],
            [2, 6, 0, 1],
            [0, 4, 5, 2],
        ]), np.array([
            0, 1, 5, 2, 3, 4, 6
        ])
        for o, e in zip(obs, exp):
            npt.assert_array_equal(o, e)

        # insert taxon e (4) into the root branch (idx=0, size=5)
        obs = self.tree1m1.copy(), self.preodr1m1.copy()
        _insert_taxon(4, 0, 5, *obs)
        exp = np.array([
            [5, 6, 0, 0],
            [0, 1, 5, 2],
            [3, 4, 5, 1],
            [0, 2, 2, 4],
            [0, 3, 2, 3],
            [1, 2, 0, 6],
            [0, 4, 0, 5],
        ]), np.array([
            0, 5, 1, 2, 3, 4, 6
        ])
        for o, e in zip(obs, exp):
            npt.assert_array_equal(o, e)

        # another example: all possible insertions
        taxa, tree, order, sizes = self.taxa3, self.tree3, self.preodr3, self.sizes3
        n = tree.shape[0] - 2
        k = len(taxa) - 1
        taxamap = {}

        for node in self.preodr3[:-2][::-1]:
            if tree[node, 0] == 0:
                taxamap[node] = [taxa[tree[node, 1]]]
            else:
                taxamap[node] = taxamap[tree[node, 0]] + taxamap[tree[node, 1]]
        obj = TreeNode.read([self.nwk3])

        for i in range(n):
            tag = order[i]
            _insert_taxon(k, i, sizes[tag], tree_ := tree.copy(), order.copy())
            obs = _to_treenode(tree_, taxa)
            exp = obj.copy()
            _insert_taxon_treenode("g", exp.lca(taxamap[tag]), exp)
            self.assertEqual(obs.compare_rfd(exp), 0)

    def test_avgdist_matrix_naive(self):
        """Calculate an average distance matrix using a naive method."""
        # Test if the algorithm reproduces the manually calculated result.
        n = self.tree1.shape[0]
        obs = np.zeros((n, n), dtype=float)
        _avgdist_matrix_naive(obs, self.dm1, self.tree1, self.preodr1, self.tacts1)
        exp = np.array([
            [ 0.   ,  5.   ,  8.667,  9.   ,  8.5  ,  8.   ,  9.   ],
            [ 5.   ,  0.   ,  9.667, 10.   ,  9.5  ,  9.   , 10.   ],
            [ 8.667,  9.667,  0.   ,  9.5  ,  9.   ,  8.5  ,  9.5  ],
            [ 9.   , 10.   ,  9.5  ,  0.   ,  7.5  ,  7.   ,  8.   ],
            [ 8.5  ,  9.5  ,  9.   ,  7.5  ,  0.   ,  8.   ,  9.   ],
            [ 8.   ,  9.   ,  8.5  ,  7.   ,  8.   ,  0.   ,  3.   ],
            [ 9.   , 10.   ,  9.5  ,  8.   ,  9.   ,  3.   ,  0.   ],
        ])
        npt.assert_array_equal(obs.round(3), exp)

        # incomplete tree
        obs = np.zeros((n, n), dtype=float)
        _avgdist_matrix_naive(
            obs, self.dm1, self.tree1m1, self.preodr1m1, self.tacts1m1
        )
        exp = np.array([
            [ 0. ,  5. ,  9. ,  9. ,  9. ,  0. ,  0. ],
            [ 5. ,  0. , 10. , 10. , 10. ,  0. ,  0. ],
            [ 9. , 10. ,  0. ,  9.5,  9.5,  0. ,  0. ],
            [ 9. , 10. ,  9.5,  0. ,  8. ,  0. ,  0. ],
            [ 9. , 10. ,  9.5,  8. ,  0. ,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  0. ,  0. ,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  0. ,  0. ,  0. ,  0. ],
        ])
        npt.assert_allclose(obs, exp)

        # alternative tree
        obs = np.zeros((n, n), dtype=float)
        _avgdist_matrix_naive(
            obs, self.dm1, self.tree1v2, self.preodr1v2, self.tacts1v2
        )
        exp = np.array([
            [ 0.  ,  7.  ,  8.5 ,  5.  ,  9.  ,  8.  ,  9.  ],
            [ 7.  ,  0.  ,  7.5 ,  8.  ,  6.67,  6.  ,  9.  ],
            [ 8.5 ,  7.5 ,  0.  ,  9.5 ,  5.5 ,  6.67,  9.  ],
            [ 5.  ,  8.  ,  9.5 ,  0.  , 10.  ,  9.  , 10.  ],
            [ 9.  ,  6.67,  5.5 , 10.  ,  0.  ,  3.  ,  8.  ],
            [ 8.  ,  6.  ,  6.67,  9.  ,  3.  ,  0.  ,  7.  ],
            [ 9.  ,  9.  ,  9.  , 10.  ,  8.  ,  7.  ,  0.  ],
        ])
        npt.assert_array_equal(obs.round(2), exp)

    def test_avgdist_matrix(self):
        """Calculate an average distance matrix."""
        # Test if the algorithm produces the same result as the naive method does
        # (condensed upper triangle).
        dm, tree, order, tacts = self.dm1, self.tree1, self.preodr1, self.tacts1
        n = tree.shape[0]
        obs = np.zeros(_cond_n(n), dtype=float)
        _avgdist_matrix(obs, dm, tree, order, tacts)
        exp = np.zeros((n, n), dtype=float)
        _avgdist_matrix_naive(exp, dm, tree, order, tacts)
        npt.assert_allclose(obs, squareform(exp, checks=False))

        # make sure all condensed cells are populated
        _avgdist_matrix(obs := np.full(_cond_n(n), np.nan), dm, tree, order, tacts)
        npt.assert_allclose(obs, squareform(exp, checks=False))

        # incomplete tree
        tree, order, tacts = self.tree1m1, self.preodr1m1, self.tacts1m1
        n_act = tacts[0] * 2 - 1
        _avgdist_matrix(obs := np.zeros(_cond_n(n_act)), dm, tree, order, tacts)
        _avgdist_matrix_naive(exp := np.zeros((n, n)), dm, tree, order, tacts)
        npt.assert_allclose(obs, squareform(exp[:n_act, :n_act], checks=False))

        # example 1 v2
        tree, order, tacts = self.tree1v2, self.preodr1v2, self.tacts1v2
        _avgdist_matrix(obs := np.zeros(_cond_n(n)), dm, tree, order, tacts)
        _avgdist_matrix_naive(exp := np.zeros((n, n)), dm, tree, order, tacts)
        npt.assert_allclose(obs, squareform(exp, checks=False))

        # example 2 (complete): serial and parallel
        dm, tree, order, tacts = self.dm2, self.tree2, self.preodr2, self.tacts2
        n = tree.shape[0]
        _avgdist_matrix(obs := np.zeros(_cond_n(n)), dm, tree, order, tacts)
        _avgdist_matrix_naive(exp := np.zeros((n, n)), dm, tree, order, tacts)
        npt.assert_allclose(obs, squareform(exp, checks=False))

        index = np.empty(n, dtype=int)
        index[order] = np.arange(n)
        clades = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        roots = np.empty(n, dtype=int)
        skel = np.empty(n, dtype=int)
        for enc in (1, 2, 4, 8):
            iroo, nchu, iskel = _clade_chunk(
                n, order, tacts, enc, clades, chunks, roots, skel, True
            )
            obs_p = np.full(_cond_n(n), np.nan)
            _avgdist_matrix_p(
                obs_p, dm, tree, order, index, tacts,
                clades, chunks, roots, skel, iroo, nchu, iskel,
            )
            npt.assert_array_equal(obs_p, obs)

        # example 3 (incomplete)
        dm, tree, order, tacts = self.dm3, self.tree3, self.preodr3, self.tacts3
        n = tree.shape[0]
        n_act = tacts[0] * 2 - 1
        _avgdist_matrix(obs := np.zeros(_cond_n(n_act)), dm, tree, order, tacts)
        _avgdist_matrix_naive(exp := np.zeros((n, n)), dm, tree, order, tacts)
        npt.assert_allclose(obs, squareform(exp[:n_act, :n_act], checks=False))

    def test_bal_avgdist_matrix(self):
        """Calculate a balanced average distance matrix."""
        dm, tree, order, sizes = self.dm1, self.tree1, self.preodr1, self.sizes1
        n = sizes[0]
        _bal_avgdist_matrix(obs := np.zeros(_cond_n(n)), dm, tree, order, sizes)
        exp = np.array([
            [ 0.  ,  5.  ,  8.75,  9.  ,  8.5 ,  8.  ,  9.  ],
            [ 5.  ,  0.  ,  9.75, 10.  ,  9.5 ,  9.  , 10.  ],
            [ 8.75,  9.75,  0.  ,  9.5 ,  9.  ,  8.5 ,  9.5 ],
            [ 9.  , 10.  ,  9.5 ,  0.  ,  7.5 ,  7.  ,  8.  ],
            [ 8.5 ,  9.5 ,  9.  ,  7.5 ,  0.  ,  7.75,  8.75],
            [ 8.  ,  9.  ,  8.5 ,  7.  ,  7.75,  0.  ,  3.  ],
            [ 9.  , 10.  ,  9.5 ,  8.  ,  8.75,  3.  ,  0.  ],
        ])
        npt.assert_allclose(obs, squareform(exp, checks=False))

        _bal_avgdist_matrix(obs := np.full(_cond_n(n), np.nan), dm, tree, order, sizes)
        npt.assert_allclose(obs, squareform(exp, checks=False))

        dm, tree, order, sizes = self.dm3, self.tree3, self.preodr3, self.sizes3
        n = sizes[0]
        _bal_avgdist_matrix(obs := np.zeros(_cond_n(n)), dm, tree, order, sizes)
        exp = np.array([
            [0.   , 1.607, 1.645, 1.69 , 1.524, 1.687, 1.604, 1.661, 1.72 ],
            [1.607, 0.   , 0.965, 1.362, 1.211, 1.475, 0.455, 1.328, 1.395],
            [1.645, 0.965, 0.   , 1.033, 0.897, 1.581, 1.03 , 0.995, 1.071],
            [1.69 , 1.362, 1.033, 0.   , 0.529, 1.504, 0.562, 0.895, 0.995],
            [1.524, 1.211, 0.897, 0.529, 0.   , 1.446, 0.348, 0.463, 0.596],
            [1.687, 1.475, 1.581, 1.504, 1.446, 0.   , 1.439, 1.484, 1.523],
            [1.604, 0.455, 1.03 , 0.562, 0.348, 1.439, 0.   , 0.506, 0.618],
            [1.661, 1.328, 0.995, 0.895, 0.463, 1.484, 0.506, 0.   , 0.712],
            [1.72 , 1.395, 1.071, 0.995, 0.596, 1.523, 0.618, 0.712, 0.   ],
        ])
        npt.assert_array_equal(obs.round(3), squareform(exp, checks=False))

        # parallel version on example 2 (complete)
        dm, tree, order, sizes = self.dm2, self.tree2, self.preodr2, self.sizes2
        n = sizes[0]
        _bal_avgdist_matrix(obs := np.zeros(_cond_n(n)), dm, tree, order, sizes)
        index = np.empty(n, dtype=int)
        index[order] = np.arange(n)
        clades = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        roots = np.empty(n, dtype=int)
        skel = np.empty(n, dtype=int)
        for enc in (1, 2, 4, 8):
            iroo, nchu, iskel = _clade_chunk(
                n, order, sizes, enc, clades, chunks, roots, skel
            )
            obs_p = np.full(_cond_n(n), np.nan)
            _bal_avgdist_matrix_p(
                obs_p, dm, tree, order, index, sizes,
                clades, chunks, roots, skel, iroo, nchu, iskel,
            )
            npt.assert_array_equal(obs_p, obs)

    def test_avgdist_matrix_p_large(self):
        """Exercise inner >=512 prange loops in parallel matrix builders."""
        def _bal_sub(tip_ids):
            if len(tip_ids) == 1:
                return TreeNode(tip_ids[0])
            mid = len(tip_ids) // 2
            node = TreeNode()
            node.extend([_bal_sub(tip_ids[:mid]), _bal_sub(tip_ids[mid:])])
            return node

        # Root taxon t0 with two 257-tip clades (513 nodes each >= _PAR_MIN_SPAN=512).
        m = 515
        taxa = [f"t{i}" for i in range(m)]
        root = TreeNode()
        root.extend([
            TreeNode(taxa[0]),
            _bal_sub(taxa[1:258]),
            _bal_sub(taxa[258:]),
        ])
        tree = _root_from_treenode(root, taxa)
        n = tree.shape[0]
        order = np.arange(n, dtype=int)
        index = np.arange(n, dtype=int)
        tacts = np.empty(n, dtype=int)
        sizes = np.empty(n, dtype=int)
        _calc_tacts(n, tree, order, tacts)
        _calc_sizes(n, tree, order, sizes)

        rng = np.random.default_rng(0)
        mat = rng.random((m, m))
        dm = np.ascontiguousarray(mat + mat.T)
        np.fill_diagonal(dm, 0.0)

        clades = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        roots = np.empty(n, dtype=int)
        skel = np.empty(n, dtype=int)

        # OLS: enc=4 puts both 513-node child clades in skeleton & upper roots
        _avgdist_matrix(exp := np.full(_cond_n(n), np.nan), dm, tree, order, tacts)
        iroo, nchu, iskel = _clade_chunk(
            n, order, tacts, 4, clades, chunks, roots, skel, True
        )
        obs = np.full(_cond_n(n), np.nan)
        _avgdist_matrix_p(
            obs, dm, tree, order, index, tacts,
            clades, chunks, roots, skel, iroo, nchu, iskel,
        )
        npt.assert_array_equal(obs, exp)

        # Balanced: same tree and chunking
        _bal_avgdist_matrix(exp := np.full(_cond_n(n), np.nan), dm, tree, order, sizes)
        iroo, nchu, iskel = _clade_chunk(
            n, order, sizes, 4, clades, chunks, roots, skel
        )
        obs = np.full(_cond_n(n), np.nan)
        _bal_avgdist_matrix_p(
            obs, dm, tree, order, index, sizes,
            clades, chunks, roots, skel, iroo, nchu, iskel,
        )
        npt.assert_array_equal(obs, exp)

    def test_parallel_params_and_dm(self):
        """Validate parallel/factor normalization, guards, and zero-copy dm."""
        # _prepare_dm: Fortran-contiguous uses zero-copy transpose view
        dm_f = DistanceMatrix(np.asfortranarray(self.dm2), self.taxa2)
        arr_f = _prepare_dm(dm_f)
        self.assertTrue(arr_f.flags.c_contiguous)
        self.assertTrue(np.shares_memory(arr_f, dm_f.data))
        npt.assert_array_equal(arr_f, self.dm2)

        # arbitrary strided slice falls back to a C-contiguous copy
        big = np.zeros((2 * len(self.taxa2), 2 * len(self.taxa2)), dtype=float)
        big[::2, ::2] = self.dm2
        dm_s = DistanceMatrix(big[::2, ::2], self.taxa2)
        arr_s = _prepare_dm(dm_s)
        self.assertTrue(arr_s.flags.c_contiguous)
        npt.assert_array_equal(arr_s, self.dm2)

        # non-NumPy array-like backing (without `.flags`, e.g., Dask) converts cleanly
        class _ForeignDM:
            _flags = {"CONDENSED": False}

            def __init__(self, arr):
                self.data = arr.tolist()

        arr_foreign = _prepare_dm(_ForeignDM(self.dm2))
        self.assertTrue(arr_foreign.flags.c_contiguous)
        npt.assert_array_equal(arr_foreign, self.dm2)

        # _parse_parallel normalizes NumPy scalars (int and bool_) to plain Python ints
        _, par, fac = _parse_parallel(np.int8(100), np.uint8(16))
        self.assertIs(type(par), int)
        self.assertIs(type(fac), int)
        self.assertEqual((par, fac), (100, 16))
        self.assertEqual(_parse_parallel(True, 4)[1], 1)
        self.assertEqual(_parse_parallel(False, 4)[1], 0)
        self.assertEqual(_parse_parallel(np.bool_(True), 4)[1], 1)
        self.assertEqual(_parse_parallel(np.bool_(False), 4)[1], 0)

        # _swap_branches rejects neither/both of `tacts` and `sizes` without mutating
        tree_orig = self.tree1.copy()
        tree_chk = tree_orig.copy()
        stk = np.zeros(tree_chk.shape[0], dtype=int)
        with self.assertRaises(ValueError):
            _swap_branches(2, 0, tree_chk, self.preodr1, self.preidx1, stk)
        npt.assert_array_equal(tree_chk, tree_orig)
        with self.assertRaises(ValueError):
            _swap_branches(
                2, 0, tree_chk, self.preodr1, self.preidx1, stk,
                tacts=self.tacts1, sizes=self.sizes1,
            )
        npt.assert_array_equal(tree_chk, tree_orig)

        with self.assertRaises(ValueError):
            _parse_parallel(10, 0)
        with self.assertRaises(ValueError):
            _parse_parallel(10, -2)
        with self.assertRaises(ValueError):
            _parse_parallel(-1, 4)

        # Public API rejects factor=0 and handles NumPy fixed-width scalars safely
        dm = DistanceMatrix(self.dm2, self.taxa2)
        t_init = gme(dm)
        for fn in (
            lambda **kw: gme(dm, **kw),
            lambda **kw: bme(dm, **kw),
            lambda **kw: nni(t_init, dm, balanced=False, **kw),
            lambda **kw: nni(t_init, dm, balanced=True, **kw),
        ):
            with self.assertRaises(ValueError):
                fn(parallel=True, factor=0)
            fn(parallel=np.int8(4), factor=np.uint8(4))

        # Direct Cython chunking guards against enc <= 0
        n = self.tree2.shape[0]
        buf = np.empty(n + 1, dtype=int)
        with self.assertRaises(ValueError):
            _clade_chunk(n, self.preodr2, self.sizes2, 0, buf, buf, buf)
        with self.assertRaises(ValueError):
            _bal_avgdist_chunk(
                n, 1, self.preodr2, self.sizes2, self.sizes2,
                buf, buf, buf, 0, buf, buf,
            )

    def test_avgdist_taxon_naive(self):
        """Calculate taxon-to-subtree average distances using a naive method."""
        # Test if the algorithm reproduces the manually calculated result.
        n = self.tree1.shape[0]
        taxon = self.dm1.shape[0] - 1
        obs = np.zeros((2, n), dtype=float)
        _avgdist_taxon_naive(
            obs, taxon, self.dm1, self.tree1m1, self.preodr1m1, self.tacts1m1
        )
        exp = np.array([[6.333, 9.   , 5.   , 7.   , 3.   , 0.   , 0.   ],
                        [8.   , 6.   , 8.5  , 6.667, 8.   , 0.   , 0.   ]])
        npt.assert_array_equal(obs.round(3), exp)

    def test_avgdist_taxon(self):
        """Calculate taxon-to-subtree average distances (lower subtrees + root)."""
        # Test if the algorithm produces the same result as the naive method does.
        dm = self.dm1
        taxon = dm.shape[0] - 1
        tree, order, tacts = self.tree1m1, self.preodr1m1, self.tacts1m1
        n = tree.shape[0]
        _avgdist_taxon(obs := np.zeros((2, n)), taxon, dm, tree, order, tacts)
        _avgdist_taxon_naive(exp := np.zeros((2, n)), taxon, dm, tree, order, tacts)
        npt.assert_allclose(obs[0], exp[0])
        self.assertAlmostEqual(obs[1, 0], exp[1, 0])

        # parallel version
        clades = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        roots = np.empty(n, dtype=int)
        skel = np.empty(n, dtype=int)
        obs = np.zeros((2, n))
        _, nchu, iskel = _clade_chunk(
            n - 2, order, tacts, 2, clades, chunks, roots, skel, True
        )
        _avgdist_taxon_p(
            obs, taxon, dm, tree, order, tacts, clades, chunks, roots, skel, nchu, iskel
        )
        npt.assert_allclose(obs[0], exp[0])
        self.assertAlmostEqual(obs[1, 0], exp[1, 0])

    def test_bal_avgdist_taxon(self):
        """Calculate taxon-to-subtree balanced average distances (lower + root)."""
        dm = self.dm1
        tree, order, sizes = self.tree1m1, self.preodr1m1, self.sizes1m1
        k = dm.shape[0] - 1
        n = tree.shape[0]
        obs = np.zeros((2, n))
        _bal_avgdist_taxon(n - 2, k, dm, obs, tree, order)
        exp0 = np.array([7.0, 9.0, 5.0, 7.0, 3.0, 0.0, 0.0])
        npt.assert_allclose(obs[0], exp0)
        self.assertAlmostEqual(obs[1, 0], 8.0)

        # parallel version
        clades = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        roots = np.empty(n, dtype=int)
        skel = np.empty(n, dtype=int)
        obs_p = np.zeros((2, n))
        _, nchu, iskel = _clade_chunk(
            n - 2, order, sizes, 2, clades, chunks, roots, skel
        )
        _bal_avgdist_taxon_p(
            k, dm, obs_p, tree, order, sizes, clades, chunks, roots, skel, nchu, iskel
        )
        npt.assert_allclose(obs_p, obs)

        dm = self.dm3
        tree, order, sizes = self.tree3, self.preodr3, self.sizes3
        k = dm.shape[0] - 1
        n = tree.shape[0]
        obs = np.zeros((2, n))
        _bal_avgdist_taxon(n - 2, k, dm, obs, tree, order)
        exp0 = np.array(
            [0.639, 0.411, 0.866, 0.515, 0.308, 1.463, 0.269, 0.471, 0.558, 0.0, 0.0]
        )
        npt.assert_array_equal(obs[0].round(3), exp0)
        self.assertEqual(obs[1, 0].round(3), 1.59)

        clades = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        roots = np.empty(n, dtype=int)
        skel = np.empty(n, dtype=int)
        obs_p = np.zeros((2, n))
        _, nchu, iskel = _clade_chunk(
            n - 2, order, sizes, 3, clades, chunks, roots, skel
        )
        _bal_avgdist_taxon_p(
            k, dm, obs_p, tree, order, sizes, clades, chunks, roots, skel, nchu, iskel
        )
        npt.assert_allclose(obs_p, obs)

    def test_avgdist_d2_insert(self):
        """Update distant-2 subtree average distances after taxon insertion."""
        n = self.tree1.shape[0]
        taxon = self.dm1.shape[0] - 1
        # The following values were taken from the full-scale distance matrix.
        ad2 = np.array([
            [ 0. ,  0. ],  # 0: a (root)
            [10. ,  5. ],  # 1: b
            [10. ,  9. ],  # 2: (c,d)
            [ 8. ,  9.5],  # 3: c
            [ 8. ,  9.5],  # 4: d
            [ 0. ,  0. ],  # 5: empty
            [ 0. ,  0. ],  # 6: empty
        ]).T
        spine = np.empty(n, dtype=int)
        sibs = np.empty(n, dtype=int)
        sav_sp = np.empty(n, dtype=float)
        sav_sb = np.empty(n, dtype=float)

        # Insert e as a sibling of d. This should recover tree1.
        target = 4
        _avgdist_taxon_naive(
            adk := np.zeros((2, n), dtype=float), taxon, self.dm1, self.tree1m1,
            self.preodr1m1, self.tacts1m1
        )
        _avgdist_d2_insert(
            obs := ad2.copy(), target, adk, self.tree1m1, self.preodr1m1,
            self.tacts1m1.copy(), spine, sibs, sav_sp, sav_sb
        )
        exp = np.array([
            [0.   , 0.   ],  # 0: a (root)
            [9.667, 5.   ],  # 1: b
            [9.667, 8.667],  # 2: (c,(e,d))
            [7.5  , 9.5  ],  # 3: c
            [3.   , 9.   ],  # 4: d
            [7.5  , 9.   ],  # 5: (e,d)
            [3.   , 8.   ],  # 6: e
        ]).T
        npt.assert_array_equal(obs.round(3), exp)

        # another example: all possible insertions (serial and parallel)
        dm, tree, order, tacts = self.dm3, self.tree3, self.preodr3, self.tacts3
        n = tree.shape[0]
        k = tacts[0] + 1
        ran_ = np.arange(n)

        # get distant-2 values from the full matrix
        n_act = n - 2
        _avgdist_matrix(adm_c := np.zeros(_cond_n(n_act)), dm, tree, order, tacts)
        adm = np.zeros((n, n))
        adm[:n_act, :n_act] = squareform(adm_c)
        ad2 = np.ascontiguousarray(
            np.vstack([adm[ran_, tree[ran_, 3]], adm[ran_, tree[ran_, 2]]])
        )
        _avgdist_taxon_naive(adk := np.zeros((2, n)), k, dm, tree, order, tacts)
        spine = np.empty(n, dtype=int)
        sibs = np.empty(n, dtype=int)
        sav_sp = np.empty(n, dtype=float)
        sav_sb = np.empty(n, dtype=float)

        for par_flag in (False, True):
            for i in range(n - 2):
                tree_, order_, tacts_ = tree.copy(), order.copy(), tacts.copy()

                # calculate distant-2 values using the algorithm
                _avgdist_d2_insert(
                    obs := ad2.copy(), i, adk, tree_, order_, tacts_,
                    spine, sibs, sav_sp, sav_sb, par_flag
                )

                # insert taxon and calculate full matrix
                _insert_taxon(k, i, tacts_[order_[i]] * 2 - 1, tree_, order_)
                _avgdist_matrix(
                    adm_c := np.zeros(_cond_n(n)), dm, tree_, order_, tacts_
                )
                adm = squareform(adm_c)
                exp = np.ascontiguousarray(
                    np.vstack([adm[ran_, tree_[ran_, 3]], adm[ran_, tree_[ran_, 2]]])
                )

                npt.assert_allclose(obs, exp)

    def test_bal_avgdist_insert_1(self):
        """Update balanced average distance matrix after taxon insertion.

        Phase 1 (serial).

        """
        # Test if the algorithm produces the same result as calculated from the full
        # matrix after taxon insertion.
        tree, order, sizes, deeps = (
            self.tree1m1, self.preodr1m1, self.sizes1m1, self.deeps1m1
        )
        n = tree.shape[0]
        npots = 2.0 ** -np.arange((n + 1) // 2)
        diffs = np.zeros(n)
        ancs = np.zeros(n, dtype=int)
        ancx = np.zeros(n, dtype=int)
        adm = np.array([
            [ 0. ,  5. ,  9. ,  9. ,  9. ,  0. ,  0. ],
            [ 0. ,  0. , 10. , 10. , 10. ,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  9.5,  9.5,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  0. ,  8. ,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  0. ,  0. ,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  0. ,  0. ,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  0. ,  0. ,  0. ,  0. ],
        ])
        adm = squareform(adm + adm.T)
        adk = np.array([
            [7.  , 9.  , 5.  , 7.  , 3.  , 0.  , 0.  ],
            [8.  , 6.5 , 8.5 , 5.75, 7.75, 0.  , 0.  ],
        ])
        # Insert e as a sibling of d. This should recover tree1.
        itag = 4
        _bal_avgdist_insert(
            n - 2, itag, obs := adm, adk, tree, order, sizes, deeps, diffs, npots,
            ancs, ancx
        )
        exp = np.array([
            [ 0.  ,  5.  ,  8.75,  9.  ,  9.  ,  8.5 ,  8.  ],
            [ 0.  ,  0.  ,  9.75, 10.  , 10.  ,  9.5 ,  9.  ],
            [ 0.  ,  0.  ,  0.  ,  9.5 ,  9.5 ,  9.  ,  8.5 ],
            [ 0.  ,  0.  ,  0.  ,  0.  ,  8.  ,  7.5 ,  7.  ],
            [ 0.  ,  0.  ,  0.  ,  0.  ,  0.  ,  0.  ,  3.  ],
            [ 0.  ,  0.  ,  0.  ,  0.  ,  8.75,  0.  ,  7.75],
            [ 0.  ,  0.  ,  0.  ,  0.  ,  0.  ,  0.  ,  0.  ],
        ])
        npt.assert_allclose(obs, squareform(exp + exp.T))

        # another example: all possible insertions
        dm, tree, order, sizes, deeps = (
            self.dm3, self.tree3, self.preodr3, self.sizes3, self.deeps3
        )
        n = tree.shape[0]
        m = dm.shape[0] - 1
        n_act = n - 2
        _bal_avgdist_matrix(adm_c := np.zeros(_cond_n(n_act)), dm, tree, order, sizes)
        adm = np.zeros((n, n))
        adm[:n_act, :n_act] = squareform(adm_c)
        adm = squareform(adm)
        _bal_avgdist_taxon(n - 2, m, dm, adk := np.zeros((2, n)), tree, order)
        _bal_min_branch(n - 2, np.zeros(n), adm, adk, tree, order)
        npots = 2.0 ** -np.arange(m)
        diffs = np.zeros(n)
        ancs = np.zeros(n, dtype=int)
        ancx = np.zeros(n, dtype=int)

        for i in range(n - 2):
            # update matrix using the algorithm
            tree_, order_, sizes_ = tree.copy(), order.copy(), sizes.copy()
            _bal_avgdist_insert(
                n - 2, i, obs := adm.copy(), adk.copy(), tree_, order_, sizes_,
                deeps.copy(), diffs, npots, ancs, ancx
            )
            # insert taxon and calculate full matrix
            _insert_taxon(m, i, sizes_[order_[i]], tree_, order_)
            exp = np.zeros(_cond_n(n))
            _bal_avgdist_matrix(exp, dm, tree_, order_, sizes_)

            npt.assert_allclose(obs, exp)

    def test_bal_avgdist_insert_2(self):
        """Update balanced average distance matrix after taxon insertion.

        Phase 2 (flat serial, nested parallel).

        """
        # Test if the algorithm produces the same result as calculated from the full
        # matrix after taxon insertion.
        tree, order, sizes, deeps, pairs = (
            self.tree1m1, self.preodr1m1, self.sizes1m1, self.deeps1m1,
            self.pairs1m1
        )
        n = tree.shape[0]
        npots = 2.0 ** -np.arange((n + 1) // 2)
        diffs = np.zeros(n)
        ancs = np.zeros(n, dtype=int)
        ancx = np.zeros(n, dtype=int)
        segs = np.empty(n + 1, dtype=int)
        lvls = np.empty(n, dtype=int)
        oops = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        chunks[0] = 0
        chusegs = np.empty(n, dtype=int)
        chusegs[0] = 0
        adm = np.array([
            [ 0. ,  5. ,  9. ,  9. ,  9. ,  0. ,  0. ],
            [ 0. ,  0. , 10. , 10. , 10. ,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  9.5,  9.5,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  0. ,  8. ,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  0. ,  0. ,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  0. ,  0. ,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  0. ,  0. ,  0. ,  0. ],
        ])
        adm = squareform(adm + adm.T)
        adk = np.array([
            [7.  , 9.  , 5.  , 7.  , 3.  , 0.  , 0.  ],
            [8.  , 6.5 , 8.5 , 5.75, 7.75, 0.  , 0.  ],
        ])
        # Insert e as a sibling of d. This should recover tree1.
        itag = 4
        tag = order[itag]
        deep = deeps[tag]
        _bal_insert_plan(
            n - 2, itag, adm, adk, tree, order, sizes, deeps, pairs, diffs, ancs,
            ancx, segs, lvls, oops, True)

        # The target node has a depth of 2. Therefore it has two ancestors (parent and
        # root).
        obs = (segs == n - 2).argmax()
        self.assertEqual(obs, 3)
        npt.assert_array_equal(segs[:obs + 1], [0, 2, 4, 5])
        npt.assert_array_equal(lvls[:obs], [1, 0, 0])
        npt.assert_array_equal(oops[:obs], [2, 0, 0])

        # This is an extremely simple case. Only the root node has 2 operations, while
        # all other nodes have 0. Therefore, regardless how many chunks are desired,
        # there will always be one chunk generated, which includes just the root.
        enc = 3  # aim for 3 chunks (get 2)
        nc = _bal_avgdist_chunk(
            n - 2, itag, order, sizes, pairs, segs, lvls, oops, enc, chunks, chusegs)
        self.assertEqual(nc, 2)
        _bal_update_spine(tag, deep, sizes, pairs, ancs)
        lvls[deep] = -1
        _bal_avgdist_nest(
            itag, deep, obs := adm, order, sizes, deeps, diffs, npots, ancs, ancx,
            segs, lvls, nc, chunks, chusegs)
        exp = np.array([
            [ 0.  ,  5.  ,  8.75,  9.  ,  9.  ,  8.5 ,  8.  ],
            [ 0.  ,  0.  ,  9.75, 10.  , 10.  ,  9.5 ,  9.  ],
            [ 0.  ,  0   ,  0.  ,  9.5 ,  9.5 ,  9.  ,  8.5 ],
            [ 0.  ,  0.  ,  0.  ,  0.  ,  8.  ,  7.5 ,  7.  ],
            [ 0.  ,  0.  ,  0.  ,  0.  ,  0.  ,  0.  ,  3.  ],
            [ 0.  ,  0.  ,  0.  ,  0.  ,  8.75,  0.  ,  7.75],
            [ 0.  ,  0.  ,  0.  ,  0.  ,  0.  ,  0.  ,  0.  ],
        ])
        npt.assert_allclose(obs, squareform(exp + exp.T))

        # another example: all possible insertions (incl. root & internal nodes)
        dm, tree, order, sizes, deeps = (
            self.dm3, self.tree3, self.preodr3, self.sizes3, self.deeps3
        )
        n = tree.shape[0]
        m = dm.shape[0] - 1
        n_act = n - 2
        _bal_avgdist_matrix(adm_c := np.zeros(_cond_n(n_act)), dm, tree, order, sizes)
        adm = np.zeros((n, n))
        adm[:n_act, :n_act] = squareform(adm_c)
        adm = squareform(adm)
        _bal_avgdist_taxon(n_act, m, dm, adk := np.zeros((2, n)), tree, order)
        _bal_min_branch(n_act, np.zeros(n), adm, adk, tree, order)
        pairs = np.empty(n, dtype=int)
        _calc_pairs(n_act, tree, order, sizes, pairs)
        npots = 2.0 ** -np.arange(m)
        diffs = np.zeros(n)
        ancs = np.zeros(n, dtype=int)
        ancx = np.zeros(n, dtype=int)
        segs = np.empty(n + 1, dtype=int)
        lvls = np.empty(n, dtype=int)
        oops = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        chunks[0] = 0
        chusegs = np.empty(n, dtype=int)
        chusegs[0] = 0

        for i in range(n_act):
            tree_, order_, sizes_, deeps_, pairs_ = (
                tree.copy(), order.copy(), sizes.copy(), deeps.copy(), pairs.copy()
            )
            tag = order_[i]
            size, deep = sizes_[tag], deeps_[tag]
            obs = adm.copy()
            _bal_insert_plan(
                n_act, i, obs, adk.copy(), tree_, order_, sizes_, deeps_, pairs_,
                diffs, ancs, ancx, segs, lvls, oops, True
            )
            nc = _bal_avgdist_chunk(
                n_act, i, order_, sizes_, pairs_, segs, lvls, oops, 3, chunks, chusegs
            )
            _bal_update_spine(tag, deep, sizes_, pairs_, ancs)
            lvls[deep] = -1
            _bal_avgdist_nest(
                i, deep, obs, order_, sizes_, deeps_, diffs, npots, ancs, ancx,
                segs, lvls, nc, chunks, chusegs
            )
            _insert_taxon(m, i, size, tree_, order_)
            exp = np.zeros(_cond_n(n))
            _bal_avgdist_matrix(exp, dm, tree_, order_, sizes_)
            npt.assert_allclose(obs, exp)

    def test_bal_avgdist_insert_3(self):
        """Update balanced average distance matrix after taxon insertion.

        Phase 3 (flat and nested both parallel).

        """
        # Test if the algorithm produces the same result as calculated from the full
        # matrix after taxon insertion.
        tree, order, sizes, deeps, pairs = (
            self.tree1m1, self.preodr1m1, self.sizes1m1, self.deeps1m1,
            self.pairs1m1
        )
        n = tree.shape[0]
        npots = 2.0 ** -np.arange((n + 1) // 2)
        diffs = np.zeros(n)
        ancs = np.zeros(n, dtype=int)
        ancx = np.zeros(n, dtype=int)
        segs = np.empty(n + 1, dtype=int)
        lvls = np.empty(n, dtype=int)
        oops = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        chunks[0] = 0
        chusegs = np.empty(n, dtype=int)
        chusegs[0] = 0
        adm = np.array([
            [ 0. ,  5. ,  9. ,  9. ,  9. ,  0. ,  0. ],
            [ 0. ,  0. , 10. , 10. , 10. ,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  9.5,  9.5,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  0. ,  8. ,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  0. ,  0. ,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  0. ,  0. ,  0. ,  0. ],
            [ 0. ,  0. ,  0. ,  0. ,  0. ,  0. ,  0. ],
        ])
        adm = squareform(adm + adm.T)
        adk = np.array([
            [7.  , 9.  , 5.  , 7.  , 3.  , 0.  , 0.  ],
            [8.  , 6.5 , 8.5 , 5.75, 7.75, 0.  , 0.  ],
        ])
        # Insert e as a sibling of d. This should recover tree1.
        itag = 4
        tag = order[itag]
        size = sizes[tag]
        deep = deeps[tag]
        _bal_insert_plan(
            n - 2, itag, adm, adk, tree, order, sizes, deeps, pairs, diffs, ancs,
            ancx, segs, lvls, oops, False)
        enc = 3
        nc = _bal_avgdist_chunk(
            n - 2, itag, order, sizes, pairs, segs, lvls, oops, enc, chunks, chusegs)
        _bal_update_spine(tag, deep, sizes, pairs, ancs)
        lvls[deep] = -1
        _bal_avgdist_flat(n - 2, itag, size, order, adm, adk, diffs, deeps)
        _bal_avgdist_nest(
            itag, deep, obs := adm, order, sizes, deeps, diffs, npots, ancs, ancx,
            segs, lvls, nc, chunks, chusegs)
        exp = np.array([
            [ 0.  ,  5.  ,  8.75,  9.  ,  9.  ,  8.5 ,  8.  ],
            [ 0.  ,  0.  ,  9.75, 10.  , 10.  ,  9.5 ,  9.  ],
            [ 0.  ,  0   ,  0.  ,  9.5 ,  9.5 ,  9.  ,  8.5 ],
            [ 0.  ,  0.  ,  0.  ,  0.  ,  8.  ,  7.5 ,  7.  ],
            [ 0.  ,  0.  ,  0.  ,  0.  ,  0.  ,  0.  ,  3.  ],
            [ 0.  ,  0.  ,  0.  ,  0.  ,  8.75,  0.  ,  7.75],
            [ 0.  ,  0.  ,  0.  ,  0.  ,  0.  ,  0.  ,  0.  ],
        ])
        npt.assert_allclose(obs, squareform(exp + exp.T))

        # another example: all possible insertions (incl. root & internal nodes)
        dm, tree, order, sizes, deeps = (
            self.dm3, self.tree3, self.preodr3, self.sizes3, self.deeps3
        )
        n = tree.shape[0]
        m = dm.shape[0] - 1
        n_act = n - 2
        _bal_avgdist_matrix(adm_c := np.zeros(_cond_n(n_act)), dm, tree, order, sizes)
        adm = np.zeros((n, n))
        adm[:n_act, :n_act] = squareform(adm_c)
        adm = squareform(adm)
        _bal_avgdist_taxon(n_act, m, dm, adk := np.zeros((2, n)), tree, order)
        _bal_min_branch(n_act, np.zeros(n), adm, adk, tree, order)
        pairs = np.empty(n, dtype=int)
        _calc_pairs(n_act, tree, order, sizes, pairs)
        npots = 2.0 ** -np.arange(m)
        diffs = np.zeros(n)
        ancs = np.zeros(n, dtype=int)
        ancx = np.zeros(n, dtype=int)
        segs = np.empty(n + 1, dtype=int)
        lvls = np.empty(n, dtype=int)
        oops = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        chunks[0] = 0
        chusegs = np.empty(n, dtype=int)
        chusegs[0] = 0

        for i in range(n_act):
            tree_, order_, sizes_, deeps_, pairs_ = (
                tree.copy(), order.copy(), sizes.copy(), deeps.copy(), pairs.copy()
            )
            tag = order_[i]
            size, deep = sizes_[tag], deeps_[tag]
            obs, adk_ = adm.copy(), adk.copy()
            _bal_insert_plan(
                n_act, i, obs, adk_, tree_, order_, sizes_, deeps_, pairs_,
                diffs, ancs, ancx, segs, lvls, oops, False
            )
            nc = _bal_avgdist_chunk(
                n_act, i, order_, sizes_, pairs_, segs, lvls, oops, 3, chunks, chusegs
            )
            _bal_update_spine(tag, deep, sizes_, pairs_, ancs)
            lvls[deep] = -1
            _bal_avgdist_flat(n_act, i, size, order_, obs, adk_, diffs, deeps_)
            _bal_avgdist_nest(
                i, deep, obs, order_, sizes_, deeps_, diffs, npots, ancs, ancx,
                segs, lvls, nc, chunks, chusegs
            )
            _insert_taxon(m, i, size, tree_, order_)
            exp = np.zeros(_cond_n(n))
            _bal_avgdist_matrix(exp, dm, tree_, order_, sizes_)
            npt.assert_allclose(obs, exp)

    def test_bal_insert_plan(self):
        """Navigate a tree and plan on subsequent parallelization."""
        # This is a relatively large tree with 19 nodes and 10 tips.
        obj = TreeNode.read([self.nwk6])
        n = obj.count()
        m = obj.count(tips=True)

        # Generate tree topology array.
        tree = np.empty((n + 2, 4), dtype=int)
        taxmap = {x.name: int(x.name) for x in obj.tips()}
        _from_treenode(obj, taxmap, tree)

        # Generate tree properties based on the topology.
        order = np.empty(n + 2, dtype=int)
        order[:n] = np.arange(n)
        sizes = np.empty(n + 2, dtype=int)
        _calc_sizes(n, tree, order, sizes)
        deeps = np.empty(n + 2, dtype=int)
        _calc_deeps(n, tree, order, deeps)
        pairs = np.empty(n + 2, dtype=int)
        _calc_pairs(n, tree, order, sizes, pairs)

        # Fill the matrices with zeros, as this test primarily concerns parallelization
        # planning, whereas numeric accuracy was assessed in `test_bal_avgdist_insert_
        # 2`.
        adm = np.zeros(_cond_n(n + 2), dtype=float)
        adk = np.zeros((2, n + 2), dtype=float)

        # Allocate arrays that will be filled.
        diffs = np.empty(n + 2, dtype=float)
        ancs = np.empty(n + 2, dtype=int)
        ancx = np.empty(n + 2, dtype=int)
        segs = np.empty(n + 3, dtype=int)
        lvls = np.empty(n + 2, dtype=int)
        oops = np.empty(n + 2, dtype=int)

        # We will insert a taxon into the branch above node 8. This node has a depth of
        # 3, meaning it has three ancestors: 7 (parent), 1 (grandparent) and 0 (root).
        # Meanwhile, 8 itself is the left child of its parent (7), therefore it has a
        # right sibling: 15. Moving up, it has a left cousin 2 and a right cousin 18.
        itag = 8
        tag = order[itag]
        size = sizes[tag]
        deep = deeps[tag]

        # do the job
        _bal_insert_plan(n, itag, adm, adk, tree, order, sizes, deeps, pairs, diffs,
                         ancs, ancx, segs, lvls, oops, True)

        # ancestors
        npt.assert_array_equal(ancs[:deep], [7, 1, 0])
        npt.assert_array_equal(ancx[:deep], [111, 18, -1])  # condensed row offsets

        # segments (ancestors high-to-low, self, right cousins low-to-high)
        n_segs = (segs == n).argmax()
        self.assertEqual(n_segs, 6)
        npt.assert_array_equal(segs[:n_segs + 1], [0, 1, 7, 8, 15, 18, 19])

        # levels up from parent
        npt.assert_array_equal(lvls[:n_segs], [2, 1, 0, 0, 0, 2])

        # numbers of operations
        npt.assert_array_equal(oops[:n_segs], [22, 18, 6, 4, 2, 2])

        # update sizes and pairs
        _bal_update_spine(tag, deep, sizes, pairs, ancs)

        # Update tree topoloy, then calculate sizes, deeps and pairs from scratch, and
        # compare them with the incrementally updated results.
        _insert_taxon(m + 1, itag, size, tree, order)
        exp = np.empty(n + 2, dtype=int)
        _calc_sizes(n + 2, tree, order, exp)
        npt.assert_array_equal(sizes, exp)
        exp = np.empty(n + 2, dtype=int)
        _calc_deeps(n + 2, tree, order, exp)
        npt.assert_array_equal(deeps, exp)
        exp = np.empty(n + 2, dtype=int)
        _calc_pairs(n + 2, tree, order, sizes, exp)
        npt.assert_array_equal(pairs, exp)

    def test_bal_avgdist_chunk(self):
        """Partition nodes into chunks with roughly even workloads."""
        # Use the same example as above.
        # preparation (which is long...)
        obj = TreeNode.read([self.nwk6])
        n = obj.count()
        tree = np.empty((n + 2, 4), dtype=int)
        taxmap = {x.name: int(x.name) for x in obj.tips()}
        _from_treenode(obj, taxmap, tree)
        order = np.empty(n + 2, dtype=int)
        order[:n] = np.arange(n)
        sizes = np.empty(n + 2, dtype=int)
        _calc_sizes(n, tree, order, sizes)
        deeps = np.empty(n + 2, dtype=int)
        _calc_deeps(n, tree, order, deeps)
        pairs = np.empty(n + 2, dtype=int)
        _calc_pairs(n, tree, order, sizes, pairs)
        adm = np.zeros(_cond_n(n + 2), dtype=float)
        adk = np.zeros((2, n + 2), dtype=float)
        diffs = np.empty(n + 2, dtype=float)
        ancs = np.empty(n + 2, dtype=int)
        ancx = np.empty(n + 2, dtype=int)
        segs = np.empty(n + 3, dtype=int)
        lvls = np.empty(n + 2, dtype=int)
        oops = np.empty(n + 2, dtype=int)
        itag = 8
        _bal_insert_plan(n, itag, adm, adk, tree, order, sizes, deeps, pairs, diffs,
                         ancs, ancx, segs, lvls, oops, True)

        n_segs = (segs == n).argmax()
        self.assertEqual(n_segs, 6)
        npt.assert_array_equal(segs[:n_segs + 1], [0, 1, 7, 8, 15, 18, 19])

        # chunk boundaries and segment status per chunk
        chunks = np.zeros(n + 1, dtype=int)
        chunks[0] = 0
        chusegs = np.zeros(n, dtype=int)
        chusegs[0] = 1

        # We aim at dividing the tree into 4 chunks (capacity per chunk: 6). Eventually
        # we get 5.
        enc = 4
        obs = _bal_avgdist_chunk(
            n, itag, order, sizes, pairs, segs, lvls, oops, enc, chunks, chusegs)
        self.assertEqual(obs, 5)

        # chunk 0: nodes 0, 1: ops = 2 + 1 = 3 (next node has ops = 5 which exceeds
        # remaining space, so move to new chunk)
        # chunk 1: nodes 2, 3: ops = 5 + 1 = 6
        # chunk 2: nodes 4..8: ops = 3 + 1 + 1 + 0 + 0 = 5
        # chunk 3: nodes 9..17: ops = 2 + 0 + 0 + 2 + 0 + 0 + 2 + 0 + 0 = 6
        # chunk 4: node 18: ops = 2 (remaining nodes; chunk not filled)
        npt.assert_array_equal(chunks[:obs + 1], [0, 2, 4, 9, 18, 19])
        npt.assert_array_equal(chusegs[:obs], [1, 2, 2, 4, 5])

    def test_ols_lengths(self):
        """Calculate tree branch lengths using an OLS framework."""
        # Example 1: This should recover the same branch lengths as in the original
        # tree.
        dm, tree, order, tacts = self.dm1, self.tree1, self.preodr1, self.tacts1
        n = tree.shape[0]
        _avgdist_matrix(adm := np.zeros(_cond_n(n)), dm, tree, order, tacts)
        _ols_lengths(obs := np.zeros(n), adm, tree, tacts)
        npt.assert_allclose(obs, self.lens1)

        # Example 2: The output is close but not precisely identical to those in the
        # original tree.
        dm, tree, order, tacts = self.dm2, self.tree2, self.preodr2, self.tacts2
        n = tree.shape[0]
        _avgdist_matrix(adm := np.zeros(_cond_n(n)), dm, tree, order, tacts)
        _ols_lengths(obs := np.zeros(n), adm, tree, tacts)
        exp = np.array([
            0.91769, 0.76891, 0.42026875, 0.35793125, 0.04316597, 0.28054444,
            0.03137847, 0.15226875, 0.04148125, 0.12214, 0.14706])
        npt.assert_allclose(obs, exp)

    def test_ols_lengths_d2(self):
        """Calculate tree branch lengths using an OLS framework."""
        # Test if result matches that calculated from the full matrix.
        # example 1
        dm, tree, order, tacts = self.dm1, self.tree1, self.preodr1, self.tacts1
        n = tree.shape[0]
        ran_ = np.arange(n)
        _avgdist_matrix(adm_c := np.zeros(_cond_n(n)), dm, tree, order, tacts)
        adm = squareform(adm_c)
        ad2 = np.ascontiguousarray(
            np.vstack([adm[ran_, tree[ran_, 3]], adm[ran_, tree[ran_, 2]]])
        )
        _ols_lengths_d2(obs := np.zeros(n), ad2, tree, tacts)
        _ols_lengths(exp := np.zeros(n), adm_c, tree, tacts)
        npt.assert_allclose(obs, exp)

        # example 2
        dm, tree, order, tacts = self.dm2, self.tree2, self.preodr2, self.tacts2
        n = tree.shape[0]
        ran_ = np.arange(n)
        _avgdist_matrix(adm_c := np.zeros(_cond_n(n)), dm, tree, order, tacts)
        adm = squareform(adm_c)
        ad2 = np.ascontiguousarray(
            np.vstack([adm[ran_, tree[ran_, 3]], adm[ran_, tree[ran_, 2]]])
        )
        _ols_lengths_d2(obs := np.zeros(n), ad2, tree, tacts)
        _ols_lengths(exp := np.zeros(n), adm_c, tree, tacts)
        npt.assert_allclose(obs, exp)

    def test_bal_lengths(self):
        """Calculate tree branch lengths using a balanced framework."""
        # Example 1: In this simple example, OLS and balanced frameworks produce the
        # same branch lengths.
        dm, tree, order, sizes = self.dm1, self.tree1, self.preodr1, self.sizes1
        n = sizes[0]
        _bal_avgdist_matrix(adm := np.zeros(_cond_n(n)), dm, tree, order, sizes)
        _bal_lengths(obs := np.zeros(n), adm, tree)
        npt.assert_allclose(obs, self.lens1)

        # Example 2: Also slightly different from the original branch lengths.
        dm, tree, order, sizes = self.dm2, self.tree2, self.preodr2, self.sizes2
        n = sizes[0]
        _bal_avgdist_matrix(adm := np.zeros(_cond_n(n)), dm, tree, order, sizes)
        _bal_lengths(obs := np.zeros(n), adm, tree)
        exp = np.array([
            0.92853125, 0.75806875, 0.41086875, 0.36733125, 0.04648125, 0.28469375,
            0.02695625, 0.15393125, 0.03981875, 0.11678125, 0.15241875])
        npt.assert_allclose(obs, exp)

    def test_ols_min_branch_d2(self):
        """Find the branch with minimum length change using an OLS framework."""
        # Test if result matches ground truth.
        dm, tree, order, tacts = self.dm1, self.tree1m1, self.preodr1m1, self.tacts1m1
        n = tree.shape[0]
        n_act = n - 2
        k = dm.shape[0] - 1
        ran_ = np.arange(n)
        _avgdist_matrix(adm_c := np.zeros(_cond_n(n_act)), dm, tree, order, tacts)
        adm = np.zeros((n, n))
        adm[:n_act, :n_act] = squareform(adm_c)
        ad2 = np.ascontiguousarray(
            np.vstack([adm[ran_, tree[ran_, 3]], adm[ran_, tree[ran_, 2]]])
        )
        _avgdist_taxon(adk := np.zeros((2, n)), k, dm, tree, order, tacts)
        res = _ols_min_branch_d2(obs := np.zeros(n), ad2, adk, tree, order, tacts)
        self.assertEqual(res, 4)
        exp = np.array([0, 0, -2, -2, -3, 0, 0], dtype=float)
        # The algorithm omits factor 0.5, therefore we need to x2 here.
        npt.assert_allclose(obs, 2 * exp)
        # Fused pass must also populate upper subtree distances in `adk[1]`.
        _avgdist_taxon_naive(exp_adk := np.zeros((2, n)), k, dm, tree, order, tacts)
        npt.assert_allclose(adk, exp_adk)

        # Test if result matches that calculated from the entire tree.
        dm, tree, order, tacts = self.dm3, self.tree3, self.preodr3, self.tacts3
        n = tree.shape[0]
        n_act = n - 2
        k = dm.shape[0] - 1
        ran_ = np.arange(n)
        _avgdist_matrix(adm_c := np.zeros(_cond_n(n_act)), dm, tree, order, tacts)
        adm = np.zeros((n, n))
        adm[:n_act, :n_act] = squareform(adm_c)
        ad2 = np.ascontiguousarray(
            np.vstack([adm[ran_, tree[ran_, 3]], adm[ran_, tree[ran_, 2]]])
        )
        _avgdist_taxon(adk := np.zeros((2, n)), k, dm, tree, order, tacts)
        res = _ols_min_branch_d2(obs := np.zeros(n), ad2, adk, tree, order, tacts)

        # Parallel version must match serial version exactly (lens, adk, and min_i).
        clades = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        roots = np.empty(n, dtype=int)
        rlens = np.empty(n, dtype=float)
        skel = np.empty(n, dtype=int)
        adk_p = np.zeros((2, n))
        obs_p = np.zeros(n)
        iroo, nchu, iskel = _clade_chunk(
            n_act, order, tacts, 3, clades, chunks, roots, skel, True
        )
        _avgdist_taxon_p(
            adk_p, k, dm, tree, order, tacts, clades, chunks, roots, skel, nchu, iskel
        )
        res_p = _ols_min_branch_d2_p(
            obs_p, ad2, adk_p, tree, order, tacts,
            clades, chunks, roots, rlens, iroo, nchu
        )
        self.assertEqual(res_p, res)
        npt.assert_allclose(obs_p, obs)
        npt.assert_allclose(adk_p, adk)

        # For each branch, insert taxon, calculate full matrix, then calculate and sum
        # all branch lengths. The difference between each sum and the sum by the root
        # branch is the length change value calculated by the algorithm.
        exp = np.zeros(n)
        for i in range(n - 2):
            size = tacts[order[i]] * 2 - 1
            _insert_taxon(k, i, size, tree_ := tree.copy(), order_ := order.copy())
            _calc_tacts(n, tree_, order_, tacts_ := np.empty(n, dtype=int))
            _avgdist_matrix(adm := np.zeros(_cond_n(n)), dm, tree_, order_, tacts_)
            _ols_lengths(lens := np.zeros(n), adm, tree_, tacts_)
            exp[order[i]] = lens.sum()
        exp[:n - 2] -= exp[0]

        npt.assert_allclose(obs, exp * 2)
        self.assertEqual(order[res], exp[:n - 2].argmin())

    def test_bal_min_branch(self):
        """Find the branch with minimum length change using a balacned framework."""
        # Test if result matches ground truth.
        dm = self.dm1
        tree, order, sizes = self.tree1m1, self.preodr1m1, self.sizes1m1
        n = tree.shape[0]
        n_act = n - 2
        k = dm.shape[0] - 1
        _bal_avgdist_matrix(adm_c := np.zeros(_cond_n(n_act)), dm, tree, order, sizes)
        adm = np.zeros((n, n))
        adm[:n_act, :n_act] = squareform(adm_c)
        adm = squareform(adm)
        _bal_avgdist_taxon(n - 2, k, dm, adk := np.zeros((2, n)), tree, order)
        res = _bal_min_branch(n - 2, obs := np.zeros(n), adm, adk, tree, order)
        self.assertEqual(res, 4)
        exp = np.array([0, 0, -2, -2, -3, 0, 0], dtype=float)
        # The algorithm omits factor 0.25, therefore we need to x4 here.
        npt.assert_allclose(obs, 4 * exp)
        # Fused pass must populate upper subtree distances in `adk[1]`.
        npt.assert_allclose(adk[1], [8.0, 6.5, 8.5, 5.75, 7.75, 0.0, 0.0])

        # Test if result matches that calculated from the entire tree.
        dm, tree, order, sizes = self.dm3, self.tree3, self.preodr3, self.sizes3
        n = tree.shape[0]
        n_act = n - 2
        k = dm.shape[0] - 1
        _bal_avgdist_matrix(adm_c := np.zeros(_cond_n(n_act)), dm, tree, order, sizes)
        adm = np.zeros((n, n))
        adm[:n_act, :n_act] = squareform(adm_c)
        adm = squareform(adm)
        _bal_avgdist_taxon(n - 2, k, dm, adk := np.zeros((2, n)), tree, order)
        res = _bal_min_branch(n - 2, obs := np.zeros(n), adm, adk, tree, order)
        exp = np.zeros(n)
        for i in range(n - 2):
            size = sizes[order[i]]
            _insert_taxon(k, i, size, tree_ := tree.copy(), order_ := order.copy())
            _calc_sizes(n, tree_, order_, sizes_ := np.empty(n, dtype=int))
            adm_c = np.zeros(_cond_n(n))
            _bal_avgdist_matrix(adm_c, dm, tree_, order_, sizes_)
            _bal_lengths(lens := np.zeros(n), adm_c, tree_)
            exp[order[i]] = lens.sum()
        exp[:n - 2] -= exp[0]

        npt.assert_allclose(obs, 4 * exp)
        self.assertEqual(order[res], exp[:n - 2].argmin())

    def test_clade_chunk(self):
        """Partition tree into balanced chunks of disjoint clades."""
        obj = TreeNode.read([self.nwk6])
        n = obj.count()
        tree = np.empty((n, 4), dtype=int)
        taxmap = {x.name: i for i, x in enumerate(obj.tips())}
        _from_treenode(obj, taxmap, tree)
        order = np.arange(n, dtype=int)
        sizes = np.empty(n, dtype=int)
        tacts = np.empty(n, dtype=int)
        _calc_sizes(n, tree, order, sizes)
        _calc_tacts(n, tree, order, tacts)

        # Divide into two chunks using `sizes` (BME) without `skel`.
        roots = np.empty(n, dtype=int)
        clades = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        iroo, nchu, iskel = _clade_chunk(n, order, sizes, 2, clades, chunks, roots)
        self.assertEqual((iroo, nchu, iskel), (5, 2, 0))
        npt.assert_array_equal(roots[:iroo], [0, 1, 2, 7, 18])
        npt.assert_array_equal(clades[:chunks[nchu]], [2, 3])
        npt.assert_array_equal(chunks[:nchu + 1], [0, 1, 2])

        # Same tree using `tacts` (GME, `is_tact=True`) with `skel` must produce
        # identical chunks/clades/roots, and `skel` equals `roots` minus `clades`.
        roots_t = np.empty(n, dtype=int)
        clades_t = np.empty(n, dtype=int)
        chunks_t = np.empty(n + 1, dtype=int)
        skel = np.empty(n, dtype=int)
        iroo_t, nchu_t, iskel_t = _clade_chunk(
            n, order, tacts, 2, clades_t, chunks_t, roots_t, skel, True
        )
        self.assertEqual((iroo_t, nchu_t, iskel_t), (5, 2, 3))
        npt.assert_array_equal(roots_t[:iroo_t], roots[:iroo])
        npt.assert_array_equal(clades_t[:chunks_t[nchu_t]], clades[:chunks[nchu]])
        npt.assert_array_equal(chunks_t[:nchu_t + 1], chunks[:nchu + 1])
        npt.assert_array_equal(skel[:iskel_t], [0, 1, 18])

        # Edge case: minimal 3-taxon tree (all non-root nodes are tips, 0 clades).
        iroo3, nchu3, iskel3 = _clade_chunk(
            3, np.arange(3, dtype=int), np.array([3, 1, 1], dtype=int), 1,
            clades, chunks, roots, skel,
        )
        self.assertEqual((iroo3, nchu3, iskel3), (3, 1, 3))
        npt.assert_array_equal(chunks[:nchu3 + 1], [0, 0])
        npt.assert_array_equal(skel[:iskel3], [0, 1, 2])

    def test_bal_min_branch_p(self):
        """Find the branch with minimum length change (parallel version)."""
        # Test if the parallel code can recover the output of the serial code.
        dm = self.dm1
        tree, order, sizes = self.tree1m1, self.preodr1m1, self.sizes1m1
        n = tree.shape[0]
        n_act = n - 2
        k = dm.shape[0] - 1
        _bal_avgdist_matrix(adm_c := np.zeros(_cond_n(n_act)), dm, tree, order, sizes)
        adm = np.zeros((n, n))
        adm[:n_act, :n_act] = squareform(adm_c)
        adm = squareform(adm)
        _bal_avgdist_taxon(n - 2, k, dm, adk := np.zeros((2, n)), tree, order)

        # additional preparations
        roots = np.empty(n, dtype=int)
        rlens = np.empty(n, dtype=float)
        clades = np.empty(n, dtype=int)
        chunks = np.empty(n + 1, dtype=int)
        enc = 2

        iroo, nchu, _ = _clade_chunk(n - 2, order, sizes, enc, clades, chunks, roots)
        res = _bal_min_branch_p(
            obs := np.zeros(n), adm, adk, tree, order, sizes,
            clades, chunks, roots, rlens, iroo, nchu,
        )
        self.assertEqual(res, 4)
        exp = np.array([0, 0, -2, -2, -3, 0, 0], dtype=float)
        npt.assert_allclose(obs, 4 * exp)

        # A large, complex example:
        obj = TreeNode.read([self.nwk6])
        n = obj.count()
        m = obj.count(tips=True)
        tree = np.empty((n + 2, 4), dtype=int)
        taxmap = {x.name: i for i, x in enumerate(obj.tips())}
        _from_treenode(obj, taxmap, tree)
        order = np.empty(n + 2, dtype=int)
        order[:n] = np.arange(n)
        sizes = np.empty(n + 2, dtype=int)
        _calc_sizes(n, tree, order, sizes)

        # Fill it with random data.
        rng = np.random.default_rng(42)
        adm = np.zeros((n + 2, n + 2), dtype=float)
        adm[np.triu_indices(n, 1)] = rng.random(_cond_n(n))
        adm += adm.T
        adm = squareform(adm)
        dm = rng.random(m).reshape(1, -1)  # we just need one row
        adk = np.zeros((2, n + 2), dtype=float)
        lens = np.zeros(n + 2, dtype=float)

        roots = np.zeros(n, dtype=int)
        rlens = np.zeros(n, dtype=float)
        clades = np.zeros(n, dtype=int)
        chunks = np.zeros(n + 1, dtype=int)
        skel = np.zeros(n, dtype=int)

        # Trying to divide the tree into two chunks.
        enc = 2
        iroo, nchu, iskel = _clade_chunk(
            n, order, sizes, enc, clades, chunks, roots, skel
        )
        _bal_avgdist_taxon_p(
            0, dm, adk, tree, order, sizes, clades, chunks, roots, skel, nchu, iskel
        )
        obs = _bal_min_branch_p(
            lens, adm, adk, tree, order, sizes, clades, chunks, roots, rlens, iroo, nchu
        )

        # This will find node 5.
        self.assertEqual(obs, 5)
        exp = np.array([ 0.   , -0.336, -0.26 , -0.281, -0.14 , -0.832 , 0.104, -0.266,
                        -0.265, -0.361, -0.793, -0.728,  0.38 ,  1.015,  1.502,  0.557,
                         1.442,  0.84 ,  0.68 ])
        npt.assert_array_equal(lens[:n].round(3), exp)

        # Check if serial and parallel results (both `lens` and `adk`) are the same.
        adk_s = np.zeros((2, n + 2), dtype=float)
        lens_s = np.zeros(n + 2, dtype=float)
        _bal_avgdist_taxon(n, 0, dm, adk_s, tree, order)
        exp = _bal_min_branch(n, lens_s, adm, adk_s, tree, order)
        self.assertEqual(obs, exp)
        npt.assert_allclose(lens, lens_s)
        npt.assert_allclose(adk, adk_s)

        # Initial roots [0, 1, 2, 7, 18] had clade roots 2 and 7 updated to 5 and 10.
        self.assertEqual(iroo, 5)
        npt.assert_array_equal(roots[:iroo], [0, 1, 5, 10, 18])
        npt.assert_array_equal(clades[:2], [2, 3])
        npt.assert_array_equal(chunks[:nchu + 1], [0, 1, 2])

    def test_swap_branches(self):
        # example 1: swap (e,d) with b
        # swap with tacts (for OLS framework)
        tree, order, index, tacts = (
            self.tree1.copy(), self.preodr1.copy(), self.preidx1.copy(),
            self.tacts1.copy())
        n = tree.shape[0]
        stack = np.full(n, 0)
        _swap_branches(2, 1, tree, order, index, stack, tacts=tacts)

        # make sure tree topology, node order and attributes are valid
        _check_tree(tree)
        _preorder(order_ := np.empty(n, dtype=int), tree, stack)
        npt.assert_array_equal(order, order_)
        index_ = np.empty(n, dtype=int)
        index_[order] = np.arange(n)
        npt.assert_array_equal(index, index_)
        _calc_tacts(n, tree, order, tacts_ := np.empty(n, dtype=int))
        npt.assert_array_equal(tacts, tacts_)

        # check new parent mapping
        self.assertEqual(tree[4, 2], 0)
        self.assertEqual(tree[1, 2], 2)

        # swap with sizes and deeps (for balanced framework)
        tree, order, index, sizes, deeps = (
            self.tree1.copy(), self.preodr1.copy(), self.preidx1.copy(),
            self.sizes1.copy(), self.deeps1.copy())
        _swap_branches(2, 1, tree, order, index, stack, sizes=sizes, deeps=deeps)

        _check_tree(tree)
        _preorder(order_ := np.empty(n, dtype=int), tree, stack)
        npt.assert_array_equal(order, order_)
        index_ = np.empty(n, dtype=int)
        index_[order] = np.arange(n)
        npt.assert_array_equal(index, index_)
        _calc_sizes(n, tree, order, sizes_ := np.empty(n, dtype=int))
        npt.assert_array_equal(sizes, sizes_)
        _calc_deeps(n, tree, order, deeps_ := np.empty(n, dtype=int))
        npt.assert_array_equal(deeps, deeps_)

        self.assertEqual(tree[4, 2], 0)
        self.assertEqual(tree[1, 2], 2)

        # example 4: all possible swaps
        taxa, tree, order, index, tacts, sizes, deeps = (
            self.taxa4, self.tree4, self.preodr4, self.preidx4,
            self.tacts4, self.sizes4, self.deeps4,
        )
        n = tree.shape[0]
        stack = np.full(n, 0)

        taxamap = {}
        for node in order[::-1]:
            if tree[node, 0] == 0:
                taxamap[node] = [taxa[tree[node, 1]]]
            else:
                taxamap[node] = taxamap[tree[node, 0]] + taxamap[tree[node, 1]]

        for node in range(1, n):
            if tree[node, 0] == 0:
                continue
            node1 = taxamap[tree[node, 3]]
            for side in range(2):
                tree_, order_, index_, tacts_ = (
                    tree.copy(), order.copy(), index.copy(), tacts.copy())
                node2 = taxamap[tree[node, side]]
                exp = _to_treenode(tree_, taxa)
                _swap_branches_treenode(exp.lca(node1), exp.lca(node2))

                _swap_branches(node, side, tree_, order_, index_, stack, tacts=tacts_)
                _check_tree(tree_)
                obs = _to_treenode(tree_, taxa)
                self.assertEqual(obs.compare_rfd(exp), 0)

                _preorder(exp_o := np.empty(n, dtype=int), tree_, stack)
                npt.assert_array_equal(order_, exp_o)
                exp_i = np.empty(n, dtype=int)
                exp_i[order_] = np.arange(n)
                npt.assert_array_equal(index_, exp_i)
                _calc_tacts(n, tree_, order_, exp_t := np.empty(n, dtype=int))
                npt.assert_array_equal(tacts_, exp_t)

                tree_b, order_b, index_b, sizes_, deeps_ = (
                    tree.copy(), order.copy(), index.copy(), sizes.copy(), deeps.copy())
                _swap_branches(
                    node, side, tree_b, order_b, index_b, stack,
                    sizes=sizes_, deeps=deeps_)
                npt.assert_array_equal(tree_b, tree_)
                npt.assert_array_equal(order_b, order_)
                npt.assert_array_equal(index_b, index_)
                _calc_sizes(n, tree_b, order_b, exp_s := np.empty(n, dtype=int))
                npt.assert_array_equal(sizes_, exp_s)
                _calc_deeps(n, tree_b, order_b, exp_d := np.empty(n, dtype=int))
                npt.assert_array_equal(deeps_, exp_d)

    def test_avgdist_swap(self):
        """Update average distance matrix after branch swapping."""
        # Test if the algorithm produces the same result as calculated from the full
        # matrix after branch swapping.

        # example 1: swap (e,d) with b
        dm, tree, order, index, tacts = (
            self.dm1, self.tree1, self.preodr1, self.preidx1, self.tacts1)
        n = tree.shape[0]
        nc = _cond_n(n)
        stack = np.full(n, 0)
        _avgdist_matrix(adm := np.zeros(nc), dm, tree, order, tacts)
        _swap_branches(2, 1, tree, order, index, stack, tacts=tacts)
        _avgdist_swap(index[2], 1, obs := adm.copy(), tree, order, tacts)
        _avgdist_matrix(exp := np.zeros(nc), dm, tree, order, tacts)
        npt.assert_allclose(obs, exp)

        # example 4: all possible swaps
        dm, tree, order, index, tacts = (
            self.dm4, self.tree4, self.preodr4, self.preidx4, self.tacts4)
        n = tree.shape[0]
        nc = _cond_n(n)
        stack = np.full(n, 0)
        _avgdist_matrix(adm := np.zeros(nc), dm, tree, order, tacts)
        for node in range(1, n):
            if tree[node, 0] == 0:  # omit tips
                continue
            for side in range(2):  # left and right
                tree_, order_, index_, tacts_ = (
                    tree.copy(), order.copy(), index.copy(), tacts.copy())
                _swap_branches(
                    node, side, tree_, order_, index_, stack, tacts=tacts_)
                _avgdist_swap(
                    index_[node], side, obs := adm.copy(), tree_, order_, tacts_)
                _avgdist_matrix(
                    exp := np.zeros(nc), dm, tree_, order_, tacts_)
                npt.assert_allclose(obs, exp)
                _avgdist_swap(
                    index_[node], side, obs_p := adm.copy(), tree_, order_, tacts_,
                    True)
                npt.assert_array_equal(obs_p, obs)

    def test_bal_avgdist_swap(self):
        """Update balanced average distance matrix after branch swapping."""
        # Test if the algorithm produces the same result as calculated from the full
        # matrix after branch swapping.

        # example 1: swap (e,d) with b
        dm, tree, order, index, sizes, deeps = (
            self.dm1, self.tree1, self.preodr1, self.preidx1, self.sizes1, self.deeps1
        )
        n = tree.shape[0]
        nc = _cond_n(n)
        diffs = np.zeros(n)
        stack = np.full(n, 0)
        ancx = np.empty(n, dtype=int)
        lvls = np.empty(n, dtype=int)
        npots = np.ldexp(1.0, -np.arange((n + 1) // 2))
        _bal_avgdist_matrix(adm := np.zeros(nc), dm, tree, order, sizes)
        _swap_branches(2, 1, tree, order, index, stack, sizes=sizes, deeps=deeps)
        _bal_avgdist_swap(
            obs := adm.copy(), 2, 1, tree, order, index, sizes, deeps, diffs, npots,
            stack, ancx, lvls)
        _bal_avgdist_matrix(exp := np.zeros(nc), dm, tree, order, sizes)
        npt.assert_allclose(obs, exp)

        # example 4: all possible swaps (serial and parallel)
        dm, tree, order, index, sizes, deeps = (
            self.dm4, self.tree4, self.preodr4, self.preidx4, self.sizes4, self.deeps4
        )
        n = tree.shape[0]
        nc = _cond_n(n)
        diffs = np.zeros(n)
        stack = np.full(n, 0)
        ancx = np.empty(n, dtype=int)
        lvls = np.empty(n, dtype=int)
        npots = np.ldexp(1.0, -np.arange((n + 1) // 2))
        _bal_avgdist_matrix(adm := np.zeros(nc), dm, tree, order, sizes)
        for node in range(1, n):
            if tree[node, 0] == 0:
                continue
            for side in range(2):
                tree_, order_, index_, sizes_, deeps_ = (
                    tree.copy(), order.copy(), index.copy(), sizes.copy(),
                    deeps.copy())
                _swap_branches(
                    node, side, tree_, order_, index_, stack, sizes=sizes_,
                    deeps=deeps_)
                _bal_avgdist_swap(
                    obs := adm.copy(), node, side, tree_, order_, index_, sizes_,
                    deeps_, diffs, npots, stack, ancx, lvls)
                _bal_avgdist_matrix(exp := np.zeros(nc), dm, tree_, order_, sizes_)
                npt.assert_allclose(obs, exp)
                _bal_avgdist_swap(
                    obs_p := adm.copy(), node, side, tree_, order_, index_, sizes_,
                    deeps_, diffs, npots, stack, ancx, lvls, True)
                npt.assert_array_equal(obs_p, obs)

    def test_ols_all_swaps(self):
        """Evaluate possible swaps at all branches of a tree."""
        dm, tree, order, index, tacts = (
            self.dm4, self.tree4, self.preodr4, self.preidx4, self.tacts4)
        n = tree.shape[0]
        _avgdist_matrix(adm := np.empty(_cond_n(n)), dm, tree, order, tacts)
        _ols_lengths(lens := np.empty(n), adm, tree, tacts)
        lensum = lens.sum()

        # Nodes 2 and 3 will have length reduction.
        sides = np.empty(n, dtype=int)
        _ols_all_swaps(lens, adm, tree, tacts, sides)
        exp = np.array([0, 0, -0.47035, -0.03426528, 0, 0, 0, 0, 0, 0, 0])
        npt.assert_allclose(lens, exp)

        # For each of those two branches, perform branch swapping, update average
        # distance matrix, calculate total tree length, and check if the actual
        # tree length gain equals to the algorithm-calculated value.
        stack = np.full(n, 0)
        for node in np.flatnonzero(lens):
            side = sides[node]
            tree_, order_, index_, tacts_ = (
                tree.copy(), order.copy(), index.copy(), tacts.copy())
            _swap_branches(node, side, tree_, order_, index_, stack, tacts=tacts_)
            _avgdist_swap(
                index_[node], side, adm_ := adm.copy(), tree_, order_, tacts_)
            _ols_lengths(lens_ := np.empty(n), adm_, tree_, tacts_)

            # The algorithm omits factor 0.5, therefore we need to x2 here.
            self.assertAlmostEqual(lens[node], 2 * (lens_.sum() - lensum))

    def test_ols_corner_swaps(self):
        """Update swaps of the four corner branches of a swapped branch."""
        dm, tree, order, index, tacts = (
            self.dm4, self.tree4, self.preodr4, self.preidx4, self.tacts4)
        n = tree.shape[0]
        _avgdist_matrix(adm := np.empty(_cond_n(n)), dm, tree, order, tacts)
        sides = np.empty(n, dtype=int)
        _ols_all_swaps(lens := np.empty(n), adm, tree, tacts, sides)
        heap = [(lens[i], i, sides[i]) for i in np.flatnonzero(lens)]
        heapify(heap)

        # Perform swaps at the two branches that are known to produce gains (see
        # `test_ols_all_swaps`), and check if the updated result matches the result
        # re-calculated from the entire tree.
        stack = np.full(n, 0)
        for node in np.flatnonzero(lens):
            side = sides[node]
            tree_, order_, index_, tacts_ = (
                tree.copy(), order.copy(), index.copy(), tacts.copy())
            _swap_branches(node, side, tree_, order_, index_, stack, tacts=tacts_)
            _avgdist_swap(
                index_[node], side, adm_ := adm.copy(), tree_, order_, tacts_)
            _ols_all_swaps(exp := np.empty(n), adm_, tree_, tacts_, sides)
            _ols_corner_swaps(
                node, heap, obs := lens.copy(), adm_, tree_, tacts_, sides)
            obs[node] = 0
            npt.assert_allclose(obs, exp)

    def test_bal_all_swaps(self):
        """Evaluate possible swaps at all branches of a tree."""
        # Using the same strategy as `test_ols_all_swaps`.
        dm, tree, order, index, sizes, deeps = (
            self.dm4, self.tree4, self.preodr4, self.preidx4, self.sizes4, self.deeps4
        )
        n = tree.shape[0]
        npots = np.ldexp(1.0, -np.arange((n + 1) // 2))
        _bal_avgdist_matrix(adm := np.empty(_cond_n(n)), dm, tree, order, sizes)
        _bal_lengths(lens := np.empty(n), adm, tree)
        lensum = lens.sum()

        nodes = np.flatnonzero(tree[1:, 0]) + 1
        nb = nodes.size
        gains = np.zeros(nb, dtype=float)
        sides = np.empty(nb, dtype=int)

        _bal_all_swaps(gains, sides, nodes, adm, tree)
        exp = np.array([0, 0.9407, 0.06885, 0])
        npt.assert_allclose(gains, exp)

        gains_p = np.zeros(nb, dtype=float)
        sides_p = np.empty(nb, dtype=int)
        _bal_all_swaps(gains_p, sides_p, nodes, adm, tree, True)
        npt.assert_array_equal(gains_p, gains)
        npt.assert_array_equal(sides_p[gains > 0], sides[gains > 0])

        diffs = np.empty(n, dtype=float)
        stack = np.full(n, 0)
        ancx = np.empty(n, dtype=int)
        lvls = np.empty(n, dtype=int)
        for branch in range(nb):
            if gains[branch] == 0:
                continue
            node, side = nodes[branch], sides[branch]
            tree_, order_, index_, sizes_, deeps_ = (
                tree.copy(), order.copy(), index.copy(), sizes.copy(), deeps.copy())
            _swap_branches(
                node, side, tree_, order_, index_, stack, sizes=sizes_, deeps=deeps_)
            _bal_avgdist_swap(
                adm_ := adm.copy(), node, side, tree_, order_, index_, sizes_, deeps_,
                diffs, npots, stack, ancx, lvls)
            _bal_lengths(lens_ := np.empty(n), adm_, tree_)

            # The algorithm omits factor 0.25, therefore we need to x4 here.
            self.assertAlmostEqual(gains[branch], 4 * (lensum - lens_.sum()))

    def test_spr_apply_and_search(self):
        """Test _spr_apply, _bal_spr_search, and _ols_spr_search against brute force."""
        dm, tree, order = self.dm4, self.tree4.copy(), self.preodr4.copy()
        n = tree.shape[0]
        nc = _cond_n(n)
        stack = np.empty(n, dtype=int)

        # Apply one move and reindex into preorder (verifying _reindex_preorder).
        _spr_apply(4, 0, 10, tree, order, stack)
        _check_tree(tree)
        _reindex_preorder(tree, order, np.empty_like(tree), np.empty(n, dtype=int))
        _check_tree(tree)
        npt.assert_array_equal(order, np.arange(n))

        # Enumerate all valid directed SPR moves on `tree`.
        desc = {}

        def _get_desc(u):
            if u not in desc:
                if tree[u, 0] == 0:
                    desc[u] = {u}
                else:
                    left_d = _get_desc(int(tree[u, 0]))
                    right_d = _get_desc(int(tree[u, 1]))
                    desc[u] = {u} | left_d | right_d
            return desc[u]

        for u in range(n):
            _get_desc(u)

        moves = []
        for p in range(1, n):
            forb = desc[p] | {int(tree[p, 2]), int(tree[p, 3])}
            for reg in range(n):
                if reg not in forb:
                    moves.append((p, 0, reg))
        for p in range(n):
            if tree[p, 0]:
                for reg in desc[p] - {p, int(tree[p, 0]), int(tree[p, 1])}:
                    moves.append((p, 1, reg))

        def _eval(D, tr, odr):
            tacts = np.empty(n, dtype=int)
            _calc_tacts(n, tr, odr, tacts)
            sizes = tacts * 2 - 1
            adm_b = np.empty(nc, dtype=D.dtype)
            _bal_avgdist_matrix(adm_b, D, tr, odr, sizes)
            lb = np.empty(n, dtype=D.dtype)
            lb_tot = _bal_lengths(lb, adm_b, tr)
            adm_o = np.empty(nc, dtype=D.dtype)
            _avgdist_matrix(adm_o, D, tr, odr, tacts)
            lo = np.empty(n, dtype=D.dtype)
            lo_tot = _ols_lengths(lo, adm_o, tr, tacts)
            return lb_tot, lo_tot, adm_b, adm_o, tacts

        threads = _get_num_threads()
        for dtype, atol in ((np.float64, 1e-12), (np.float32, 2e-5)):
            D = dm.astype(dtype)
            lb0, lo0, adm_b, adm_o, tacts = _eval(D, tree, order)

            bf_b = 0.0
            bf_o = 0.0
            for p, d, reg in moves:
                tr_ = tree.copy()
                od_ = order.copy()
                _spr_apply(p, d, reg, tr_, od_, stack)
                _check_tree(tr_)
                lb1, lo1, *_ = _eval(D, tr_, od_)
                bf_b = min(bf_b, lb1 - lb0)
                bf_o = min(bf_o, lo1 - lo0)

            int_nodes = np.empty(n, dtype=int)
            dv1_sub = np.empty(n, dtype=np.float64)
            dv2_sub = np.empty(n, dtype=np.float64)
            row_0 = np.empty(n, dtype=dtype)
            rows_l = np.empty((threads, n), dtype=dtype)
            rows_r = np.empty((threads, n), dtype=dtype)
            stk_n = np.empty((threads, n), dtype=int)
            stk_d = np.empty((threads, n), dtype=np.float64)
            stk_l = np.empty((threads, n), dtype=np.float64)
            stk_w = np.empty((threads, n), dtype=np.float64)
            bdls = np.empty(n, dtype=np.float64)
            bprunes = np.empty(n, dtype=int)
            bdirs = np.empty(n, dtype=int)
            bregs = np.empty(n, dtype=int)

            res_bs = _bal_spr_search(
                adm_b, tree, int_nodes, dv1_sub, dv2_sub, row_0, rows_l, rows_r,
                stk_n, stk_d, stk_l, stk_w, bdls, bprunes, bdirs, bregs, False,
            )
            res_bp = _bal_spr_search(
                adm_b, tree, int_nodes, dv1_sub, dv2_sub, row_0, rows_l, rows_r,
                stk_n, stk_d, stk_l, stk_w, bdls, bprunes, bdirs, bregs, True,
            )
            self.assertEqual(res_bs, res_bp)
            self.assertAlmostEqual(res_bs[0], bf_b, delta=atol)
            if res_bs[0] < 0:
                tr_, od_ = tree.copy(), order.copy()
                _spr_apply(res_bs[1], res_bs[2], res_bs[3], tr_, od_, stack)
                _check_tree(tr_)
                lb1, *_ = _eval(D, tr_, od_)
                self.assertAlmostEqual(lb1 - lb0, res_bs[0], delta=atol)

            dc12 = np.empty(n, dtype=np.float64)
            na_dv1 = np.empty(n, dtype=np.float64)
            na_dv2 = np.empty(n, dtype=np.float64)
            inv_den = np.empty(n, dtype=np.float64)
            res_os = _ols_spr_search(
                adm_o, tree, tacts, dc12, na_dv1, na_dv2, inv_den, rows_l,
                stk_n, stk_d, stk_l, bdls, bdirs, bregs, False,
            )
            res_op = _ols_spr_search(
                adm_o, tree, tacts, dc12, na_dv1, na_dv2, inv_den, rows_l,
                stk_n, stk_d, stk_l, bdls, bdirs, bregs, True,
            )
            self.assertEqual(res_os, res_op)
            self.assertAlmostEqual(res_os[0], bf_o, delta=atol)
            if res_os[0] < 0:
                tr_, od_ = tree.copy(), order.copy()
                _spr_apply(res_os[1], res_os[2], res_os[3], tr_, od_, stack)
                _check_tree(tr_)
                _, lo1, *_ = _eval(D, tr_, od_)
                self.assertAlmostEqual(lo1 - lo0, res_os[0], delta=atol)


if __name__ == "__main__":
    main()
