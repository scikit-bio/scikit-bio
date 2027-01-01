# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import os
import re
import io
import warnings
from unittest import TestCase, main

import numpy as np
import numpy.testing as npt
import skbio

from skbio.tree.bp import parse_newick, write_newick


def get_data_path(filename):
    return os.path.join(os.path.dirname(__file__), 'data', filename)


class NewickTests(TestCase):
    def test_parse_newick_simple_edge_numbers(self):
        in_ = '((A:.01{0}, B:.01{1})D:.01{3}, C:.01{4}) {5};'
        exp_sk = '((A:.01, B:.01)D:.01, C:.01);'
        obs = parse_newick(in_)
        obs_sk = skbio.TreeNode.from_bptree(obs)
        exp_sk = skbio.TreeNode.read([exp_sk])
        self.assertEqual(obs_sk.compare_rfd(exp_sk), 0)

        self.assertEqual(obs.edge(2), 0)
        self.assertEqual(obs.edge(4), 1)
        self.assertEqual(obs.edge(1), 3)
        self.assertEqual(obs.edge(7), 4)
        self.assertEqual(obs.edge(0), 5)
        self.assertEqual(obs.edge_from_number(0), 2)
        self.assertEqual(obs.edge_from_number(1), 4)
        self.assertEqual(obs.edge_from_number(3), 1)
        self.assertEqual(obs.edge_from_number(4), 7)
        self.assertEqual(obs.edge_from_number(5), 0)

    def test_parse_newick_without_edge_numbers(self):
        # no edge-number lookup is built for a string without edge numbers
        obs = parse_newick('((A:.01, B:.01)D:.01, C:.01)r;')
        self.assertIsNone(obs._edge_lookup)
        npt.assert_array_equal(obs.edges, np.zeros(obs.data.size, np.int32))
        self.assertEqual(obs.edge(2), 0)
        with self.assertRaisesRegex(ValueError, "no edge numbers"):
            obs.edge_from_number(0)

    def test_parse_newick_any_edge_number(self):
        # a single edge number, in any form and even 0, gives the lookup
        for in_, pos, num in (('((a{0},b)c,d)r;', 2, 0),
                              ('((a,b:1{3})c,d)r;', 4, 3),
                              ('((a,b)c,d):1{4};', 0, 4),
                              ('((a,b)c,d{5})r;', 7, 5)):
            obs = parse_newick(in_)
            self.assertIsNotNone(obs._edge_lookup, in_)
            self.assertEqual(obs.edge(pos), num, in_)
            if num:
                self.assertEqual(obs.edge_from_number(num), pos, in_)

    def _compare_newick(self, obs, exp):
        a = skbio.TreeNode.read([obs])
        b = skbio.TreeNode.read([exp])
        self.assertEqual(a.compare_rfd(b), 0)
        npt.assert_equal(a.cophenet().data, b.cophenet().data)

    def test_write_newick_cases(self):
        tests = ['((foo"bar":1,baz:2)x:3)r;',
                 "(((a:1,b:2.5)c:6,d:8,(e),(f,g,(h:1,i:2)j:1)k:1.2)l,m:2)r;",
                 "(((a)b)c,((d)e)f)r;",
                 "((a,(b,c):5)'d','e; foo':10,((f))g)r;"]

        for test in tests:
            buf = io.StringIO()
            obs = write_newick(parse_newick(test), buf, False)
            buf.seek(0)
            obs = buf.read()
            self._compare_newick(obs, test)

    def test_write_newick_edges(self):
        test_a = '((foo"bar":1{0},baz:2{1})x:3{2})r;'
        test_b = "(((a)b)c,((d)e)f)r;"

        buf = io.StringIO()
        obs = write_newick(parse_newick(test_a), buf, True)
        buf.seek(0)
        obs = skbio.TreeNode.from_bptree(parse_newick(buf.read()))
        self.assertEqual(obs.find('foo"bar"').edge_num, 0)
        self.assertEqual(obs.find('baz').edge_num, 1)
        self.assertEqual(obs.find('x').edge_num, 2)

        buf = io.StringIO()
        obs = write_newick(parse_newick(test_b), buf, True)
        buf.seek(0)
        obs = skbio.TreeNode.from_bptree(parse_newick(buf.read()))
        for o in obs.traverse():
            self.assertEqual(o.edge_num, 0)

    def test_parse_newick_convert_underscores_warning(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", DeprecationWarning)
            obs = parse_newick("(a_b:1, c_d:2)r_x;")
        self.assertEqual(obs.name(1), "a b")
        self.assertEqual(obs.name(3), "c d")
        self.assertEqual(obs.name(0), "r x")
        deps = [w for w in caught if issubclass(w.category, DeprecationWarning)]
        self.assertEqual(len(deps), 1)

        # Quoted underscores, plain labels, and explicit flags stay silent.
        for nwk, flag in [
            ("('a_b':1, c:2)r;", None),
            ("(a:1, b:2)r;", None),
            ("(a_b:1, c_d:2)r;", True),
            ("(a_b:1, c_d:2)r;", False),
        ]:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always", DeprecationWarning)
                parse_newick(nwk, convert_underscores=flag)
            deps = [w for w in caught if issubclass(w.category, DeprecationWarning)]
            self.assertEqual(len(deps), 0, f"Unexpected warning for {nwk!r}, {flag!r}")

        # Malformed Newick raises ValueError without emitting a warning.
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", DeprecationWarning)
            with self.assertRaises(ValueError):
                parse_newick("(a_b, (c);")
        deps = [w for w in caught if issubclass(w.category, DeprecationWarning)]
        self.assertEqual(len(deps), 0)

    def test_parse_newick_singlenode_bug(self):
        test = 'i:1;'
        with self.assertRaises(ValueError):
            parse_newick(test)

    def test_parse_newick_no_semicolon_bug(self):
        test = "((h:1, i:1, j:1, k:1, l: 1),(e:1,f:1),(n:1,o:1,p:1))a:1"
        with self.assertRaises(ValueError):
            parse_newick(test)

        test = "((h:1, i:1, j:1, k:1, l: 1),(e:1,f:1),(n:1,o:1,p:1))a:1;\n"
        parse_newick(test)

    def test_write_newick_underscore_bug(self):
        test = "(((a)b)'c_foo',((d)e)f)r;"
        buf = io.StringIO()
        obs = write_newick(parse_newick(test), buf, False)
        buf.seek(0)
        self.assertIn("'c_foo'", test)

    def test_parse_newick_nested_quotes(self):
        in_ = '((foo"bar":1,baz:2)x:3)r;'
        exp = skbio.TreeNode.read([in_])
        obs = skbio.TreeNode.from_bptree(parse_newick(in_))
        self.assertEqual(obs.compare_rfd(exp), 0.0)

    def test_parse_newick_with_commas(self):
        in_ = "(('foo,bar':1,baz:2)x:3)r;"
        exp = skbio.TreeNode.read([in_])
        obs = skbio.TreeNode.from_bptree(parse_newick(in_))
        self.assertEqual(obs.compare_rfd(exp), 0.0)

    def test_parse_newick_with_parens(self):
        in_ = "(('foo(b)ar':1,baz:2)x:3)r;"
        exp = skbio.TreeNode.read([in_])
        obs = skbio.TreeNode.from_bptree(parse_newick(in_))
        self.assertEqual(obs.compare_rfd(exp), 0.0)

    def test_parse_newick(self):
        in_ = "((a:2,b):1,(c:4,d)y:20,e)r;"

        exp_bp = [1, 1, 1, 0, 1, 0, 0, 1, 1, 0, 1, 0, 0, 1, 0, 0]
        exp_n = ['r', None, 'a', None, 'b', None, None, 'y', 'c', None, 'd',
                 None, None, 'e', None, None]
        exp_l = [0, 1, 2, 0, 0, 0, 0, 20, 4, 0, 0, 0, 0, 0, 0, 0]

        obs_bp = parse_newick(in_)

        npt.assert_equal(obs_bp.data, np.asarray(exp_bp, dtype=bool))

        for i, (e_n, e_l) in enumerate(zip(exp_n, exp_l)):
            self.assertEqual(obs_bp.name(i), e_n)
            self.assertEqual(obs_bp.length(i), e_l)

    def test_parse_newick_complex(self):
        in_ = "(((a:1,b:2.5)c:6,d:8,(e),(f,g,(h:1,i:2)j:1)k:1.2)l,m:2)r;"
        exp_bp = [1, 1, 1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 0, 1, 1, 0, 1, 0, 1,
                  1, 0, 1, 0, 0, 0, 0, 1, 0, 0]
        exp_n = ['r', 'l', 'c', 'a', None, 'b', None, None, 'd', None, None,
                 'e', None, None, 'k', 'f', None, 'g', None, 'j', 'h', None,
                 'i', None, None, None, None, 'm', None, None]
        exp_l = [0, 0, 6, 1, 0, 2.5, 0, 0, 8, 0, 0, 0, 0, 0, 1.2, 0, 0, 0, 0,
                 1, 1, 0, 2, 0, 0, 0, 0, 2, 0, 0]

        obs_bp = parse_newick(in_)

        npt.assert_equal(obs_bp.data, np.asarray(exp_bp, dtype=bool))

        for i, (e_n, e_l) in enumerate(zip(exp_n, exp_l)):
            self.assertEqual(obs_bp.name(i), e_n)
            self.assertEqual(obs_bp.length(i), e_l)

    def test_parse_newick_singledesc(self):
        in_ = "(((a)b)c,((d)e)f)r;"
        exp_bp = [1, 1, 1, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0]
        exp_n = ['r', 'c', 'b', 'a', None, None, None, 'f', 'e', 'd', None,
                 None, None, None]

        obs_bp = parse_newick(in_)

        npt.assert_equal(obs_bp.data, np.asarray(exp_bp, dtype=bool))

        for i, e_n in enumerate(exp_n):
            self.assertEqual(obs_bp.name(i), e_n)

    def test_parse_newick_unnamed_singledesc(self):
        in_ = "((a,b)c,d,(e))r;"

        exp_bp = [1, 1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 0, 0]
        exp_n = ['r', 'c', 'a', None, 'b', None, None, 'd', None, None, 'e',
                 None, None, None]

        obs_bp = parse_newick(in_)

        npt.assert_equal(obs_bp.data, np.asarray(exp_bp, dtype=bool))

        for i, e_n in enumerate(exp_n):
            self.assertEqual(obs_bp.name(i), e_n)

    def test_parse_newick_name_with_semicolon(self):
        in_ = "((a,(b,c):5)'d','e; foo':10,((f))g)r;"

        exp_bp = [1, 1, 1, 0, 1, 1, 0, 1, 0, 0, 0, 1, 0, 1, 1, 1, 0, 0, 0, 0]
        exp_n = ['r', 'd', 'a', None, None, 'b', None, 'c', None, None, None,
                 'e; foo', None, 'g', None, 'f', None, None, None, None]
        exp_l = [0, 0, 0, 0, 5, 0, 0, 0, 0, 0, 0, 10, 0, 0, 0, 0, 0, 0, 0, 0]

        obs_bp = parse_newick(in_)

        npt.assert_equal(obs_bp.data, np.asarray(exp_bp, dtype=bool))

        for i, (e_n, e_l) in enumerate(zip(exp_n, exp_l)):
            self.assertEqual(obs_bp.name(i), e_n)
            self.assertEqual(obs_bp.length(i), e_l)

    def test_parse_newick_linear_tree(self):
        test = '((b:3)a:2)root:1;'
        topology = parse_newick(test)
        skbio_tree = skbio.TreeNode.from_bptree(topology)
        self.assertEqual(skbio_tree.name, "root")
        self.assertEqual([n.name for n in skbio_tree.children], ["a"])
        self.assertEqual([n.name for n in skbio_tree.non_tips()], ["a"])
        self.assertEqual([n.name for n in skbio_tree.tips()], ["b"])

    def test_parse_newick_empty_name_is_none(self):
        # Whitespace before a branch-length ':' leaves an empty label once
        # unquoted; an unnamed node must be None, not "".
        obs = parse_newick("((b:1) :0.1)root;")
        names = [obs.name(i) for i in range(obs.data.size)]
        self.assertNotIn("", names)
        self.assertIn(None, names)

    def test_parse_newick_unterminated_comment_raises(self):
        with self.assertRaises(ValueError):
            parse_newick("((a,b)c,d)r[oops;")

    def test_parse_newick_quoted_brace_is_literal(self):
        # A '{' inside a single-quoted label is literal label content, not an
        # edge annotation, so it must not be split off or parsed as an int.
        obs = parse_newick("('a{3}',c)r;")
        names = {obs.name(i) for i, v in enumerate(obs.data) if v}
        self.assertIn("a{3}", names)
        self.assertTrue(all(obs.edge(i) == 0 for i, v in enumerate(obs.data) if v))
        # A non-integer inside a quoted brace must not raise (it is not an edge).
        obs = parse_newick("('a{b}',c)r;")
        self.assertIn("a{b}", {obs.name(i) for i, v in enumerate(obs.data) if v})

    def test_parse_newick_unquoted_edge_number(self):
        # An unquoted trailing '{N}' is still parsed as the edge number.
        obs = parse_newick("(a{3},b)r;")
        edges = {obs.name(i): obs.edge(i) for i, v in enumerate(obs.data) if v}
        self.assertEqual(edges["a"], 3)
        self.assertEqual(edges["b"], 0)

    def _assert_matches_treenode(self, in_):
        obs = parse_newick(in_)
        exp = skbio.TreeNode.read([in_])
        npt.assert_equal(obs.data, skbio.tree.BPTree.from_treenode(exp).data)
        self.assertEqual([obs.name(i) for i in np.flatnonzero(obs.data)],
                         [n.name for n in exp.preorder()])
        self.assertEqual([obs.length(i) or None for i in np.flatnonzero(obs.data)],
                         [n.length for n in exp.preorder()])

    def test_parse_newick_unlabelled_tips(self):
        # a tip without a label still takes its place, so the labels after it
        # go to the right nodes
        for in_ in ["(,);", "((,),(,));", "(,b);", "(a,);", "(,(,b)c);",
                    "((,)x,);", "(((,)));", "(,,,)r;", "((a,),(,b))r;",
                    "(,(a,(,b)));", "((:1,b:2),:3)r:4;"]:
            self._assert_matches_treenode(in_)

        # many tips without labels
        obs = parse_newick("(" + "," * 1000 + ");")
        self.assertEqual(obs.data.size, 2004)
        self.assertTrue(all(obs.name(i) is None for i in range(obs.data.size)))

    def test_parse_newick_whitespace(self):
        self._assert_matches_treenode("(\n  (a:1, b:2)c:3,\n  d\n) r;")
        self._assert_matches_treenode("( (a,b) ,( c ,d ) )r;")

    def test_parse_newick_double_quote_is_literal(self):
        # only single quotes quote a label, as in the TreeNode reader
        for in_ in ['(a"b,c);', "('a\"b',c);", '("a,b)c;']:
            self._assert_matches_treenode(in_)

        # and a name with one is written so that it reads back
        tree = skbio.tree.BPTree(
            np.array([1, 1, 0, 1, 0, 0], dtype=np.uint8),
            names=np.array(['r', '5"', None, 'b', None, None], dtype=object))
        buf = io.StringIO()
        write_newick(tree, buf, False)
        obs = parse_newick(buf.getvalue())
        self.assertEqual([obs.name(i) for i in np.flatnonzero(obs.data)],
                         ['r', '5"', 'b'])

    def test_parse_newick_apostrophes(self):
        # as the TreeNode reader: '' is an apostrophe anywhere in a label, each
        # other quote opens or closes a quoted part, and underscores are spaces
        # unless the label ends with a quote
        for in_ in ["(O''Brien,b)r;", "('O''Brien',b)r;", "('''A''_1',b)r;",
                    "(a_'b',c)r;", "('a_x'_b,c)r;", "('',b)r;",
                    "(a'b c'd,e)r;", "('a b':1,c_d:2)'r_s';"]:
            self._assert_matches_treenode(in_)
        self.assertEqual(parse_newick("(O''Brien,b)r;").name(1), "O'Brien")

    def test_apostrophes_round_trip(self):
        # names written by either writer read back the same by the other reader
        names = ["O'Brien", "it's a", "x_y", "'", "a'_b", "''"]
        tn = skbio.TreeNode.read(["(%s)r;" % ",".join(
            "t%d" % k for k in range(len(names)))])
        for tip, name in zip(tn.tips(), names):
            tip.name = name
        buf = io.StringIO()
        tn.write(buf)
        obs = parse_newick(buf.getvalue())
        self.assertEqual([obs.name(i) for i in np.flatnonzero(obs.data)][1:],
                         names)
        buf = io.StringIO()
        write_newick(obs, buf, False)
        back = skbio.TreeNode.read([buf.getvalue()])
        self.assertEqual([t.name for t in back.tips()], names)

    def test_parse_newick_unbalanced_quote_raises(self):
        for in_ in ["(a,b)'x;", "('a,b);", "(a,b)'x[c];"]:
            with self.assertRaisesRegex(ValueError, "quote"):
                parse_newick(in_)

    def test_parse_newick_not_a_tree_raises(self):
        for in_ in ["((a,b)c,d));", "((a,b)c,d;", "(a,b)c,d;", "(a)(b);",
                    "a(b,c);"]:
            with self.assertRaises(ValueError):
                parse_newick(in_)


if __name__ == '__main__':
    main()
