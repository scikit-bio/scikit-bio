# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import unittest

import numpy as np
import numpy.testing as npt
import pandas as pd

try:
    import matplotlib as mpl
    import matplotlib.pyplot as plt
except ImportError:
    has_matplotlib = False
else:
    has_matplotlib = True

from skbio import OrdinationResults
from skbio.util import get_package

pl = get_package("polars", raise_error=False)



class TestOrdinationResults(unittest.TestCase):
    def setUp(self):
        # Define in-memory CA results to serialize and deserialize.
        eigvals = pd.Series([0.0961330159181, 0.0409418140138], ['CA1', 'CA2'])
        features = np.array([[0.408869425742, 0.0695518116298],
                             [-0.1153860437, -0.299767683538],
                             [-0.309967102571, 0.187391917117]])
        samples = np.array([[-0.848956053187, 0.882764759014],
                            [-0.220458650578, -1.34482000302],
                            [1.66697179591, 0.470324389808]])
        features_ids = ['Species1', 'Species2', 'Species3']
        sample_ids = ['Site1', 'Site2', 'Site3']

        samples_df = pd.DataFrame(samples, index=sample_ids,
                                  columns=['CA1', 'CA2'])
        features_df = pd.DataFrame(features, index=features_ids,
                                   columns=['CA1', 'CA2'])

        self.ordination_results = OrdinationResults(
            'CA', 'Correspondence Analysis', eigvals=eigvals,
            samples=samples_df, features=features_df,
            feature_ids=features_ids, sample_ids=sample_ids)

    def test_init_invalid_sample_ids_length(self):
        samples = np.array([[1, 2], [3, 4], [5, 6]])

        with self.assertRaisesRegex(
            ValueError, "sample_ids must contain 3 IDs"
        ):
            OrdinationResults(
                "PCoA",
                "Principal Coordinate Analysis",
                eigvals=pd.Series([1.0, 0.5]),
                samples=samples,
                sample_ids=["A", "B"],
            )

    def test_init_invalid_feature_ids_length(self):
        samples = np.array([[1, 2], [3, 4]])
        features = np.array([[1, 2], [3, 4], [5, 6]])

        with self.assertRaisesRegex(
            ValueError, "feature_ids must contain 3 IDs"
        ):
            OrdinationResults(
                "PCoA",
                "Principal Coordinate Analysis",
                eigvals=pd.Series([1.0, 0.5]),
                samples=samples,
                sample_ids=["A", "B"],
                features=features,
                feature_ids=["X", "Y"],
            )

    def test_str(self):
        exp = ("Ordination results:\n"
               "\tMethod: Correspondence Analysis (CA)\n"
               "\tEigvals: 2\n"
               "\tProportion explained: N/A\n"
               "\tFeatures: 3x2\n"
               "\tSamples: 3x2\n"
               "\tBiplot Scores: N/A\n"
               "\tSample constraints: N/A\n"
               "\tFeature IDs: 'Species1', 'Species2', 'Species3'\n"
               "\tSample IDs: 'Site1', 'Site2', 'Site3'")
        obs = str(self.ordination_results)
        self.assertEqual(obs, exp)

        # all optional attributes missing
        exp = ("Ordination results:\n"
               "\tMethod: Principal Coordinate Analysis (PCoA)\n"
               "\tEigvals: 1\n"
               "\tProportion explained: N/A\n"
               "\tFeatures: N/A\n"
               "\tSamples: 2x1\n"
               "\tBiplot Scores: N/A\n"
               "\tSample constraints: N/A\n"
               "\tFeature IDs: N/A\n"
               "\tSample IDs: 0, 1")
        samples_df = pd.DataFrame(np.array([[1], [2]]))
        obs = str(OrdinationResults('PCoA', 'Principal Coordinate Analysis',
                                    pd.Series(np.array([4.2])), samples_df))
        self.assertEqual(obs.split('\n'), exp.split('\n'))

    def test_rename(self):
        ordi = self.ordination_results

        # Testing rename function when passing in a dictionary to mapper
        # `strict` is True
        # Should rename current elements to their corresponding new value
        rename_dict_samp = {'Site2': 'B', 'Site1': 'A', 'Site3': 'C'}
        rename_dict_feat = {'Species2': 'Y', 'Species1': 'X', 'Species3': 'Z'}

        ordi.rename(rename_dict_samp)
        self.assertListEqual(list(ordi.samples.index), ['A', 'B', 'C'])

        ordi.rename(rename_dict_feat, matrix='features')
        self.assertListEqual(list(ordi.features.index), ['X', 'Y', 'Z'])

        # Same test as above, except `strict` is False
        rename_dict_samp = {'A': '001', 'B': '010'}
        rename_dict_feat = {'X': 'abc', 'Y': 'def'}

        ordi.rename(rename_dict_samp, strict=False)
        self.assertEqual(list(ordi.samples.index), ['001', '010', 'C'])

        ordi.rename(rename_dict_feat, matrix='features', strict=False)
        self.assertEqual(list(ordi.features.index), ['abc', 'def', 'Z'])

        # Testing rename when `strict` is True and there are extra keys
        # Should throw a ValueError
        rename_dict_samp = {'001': 'he', '010': 'llo', 'D': 'hello'}
        rename_dict_feat = {'abc': 'go', 'def': 'od', 'W': 'bye'}

        errmsg = "The IDs in mapper do not include all IDs in the %s matrix."
        with self.assertRaisesRegex(ValueError, errmsg % "samples"):
            ordi.rename(rename_dict_samp)
        with self.assertRaisesRegex(ValueError, errmsg % "features"):
            ordi.rename(rename_dict_feat, matrix='features')

        # Testing rename when passing a lambda function into mapper
        # Should append '_0' to the previous elements in ordination_results
        lam = lambda x: x + '_0'
        ordi.rename(lam)
        self.assertEqual(list(ordi.samples.index), ['001_0', '010_0', 'C_0'])

        ordi.rename(lam, matrix='features')
        self.assertEqual(list(ordi.features.index), ['abc_0', 'def_0', 'Z_0'])

        # Testing rename when features is None
        errmsg = "`features` were not provided on the construction of this object."
        ordi.features = None
        with self.assertRaisesRegex(ValueError, errmsg):
            ordi.rename(rename_dict_feat, matrix='features')

    def test_init_invalid_sample_constraints_length(self):
        samples = np.array([[1, 2], [3, 4], [5, 6]])
        sample_constraints = np.array([[1, 2], [3, 4]])

        with self.assertRaisesRegex(
            ValueError, "sample_constraints must contain 3 rows"
        ):
            OrdinationResults(
                "PCoA",
                "Principal Coordinate Analysis",
                eigvals=pd.Series([1.0, 0.5]),
                samples=samples,
                sample_ids=["A", "B", "C"],
                sample_constraints=sample_constraints,
            )

    @unittest.skipIf(pl is None, "Polars is not installed")
    def test_init_polars_samples_with_sample_ids(self):
        samples = pl.DataFrame(
            {
                "PC1": [1, 2, 3],
                "PC2": [4, 5, 6],
            }
        )

        result = OrdinationResults(
            "PCoA",
            "Principal Coordinate Analysis",
            eigvals=pd.Series([1.0, 0.5]),
            samples=samples,
            sample_ids=["A", "B", "C"],
        )

        self.assertEqual(result.sample_ids, ["A", "B", "C"])

@unittest.skipUnless(has_matplotlib, "Matplotlib not available.")
class TestOrdinationResultsPlotting(unittest.TestCase):
    def setUp(self):
        self.addCleanup(plt.close, "all")

        # DataFrame for testing plot method. Has a categorical column with a
        # mix of numbers and strings. Has a numeric column with a mix of ints,
        # floats, and strings that can be converted to floats. Has a numeric
        # column with missing data (np.nan).
        self.df = pd.DataFrame([['foo', '42', 10],
                                [22, 0, 8],
                                [22, -4.2, np.nan],
                                ['foo', '42.19', 11]],
                               index=['A', 'B', 'C', 'D'],
                               columns=['categorical', 'numeric', 'nancolumn'])

        # Minimal ordination results for easier testing of plotting method.
        # Paired with df above.
        eigvals = np.array([0.50, 0.25, 0.25])
        samples = np.array([[0.1, 0.2, 0.3],
                            [0.2, 0.3, 0.4],
                            [0.3, 0.4, 0.5],
                            [0.4, 0.5, 0.6]])
        samples_df = pd.DataFrame(samples, ['A', 'B', 'C', 'D'],
                                  ['PC1', 'PC2', 'PC3'])

        self.min_ord_results = OrdinationResults(
            'PCoA', 'Principal Coordinate Analysis', eigvals, samples_df)
        self.min_ord_results._get_mpl_plt()

    def check_basic_figure_sanity(self, fig, exp_num_subplots, exp_title,
                                  exp_legend_exists, exp_xlabel, exp_ylabel,
                                  exp_zlabel):
        # check type
        self.assertIsInstance(fig, mpl.figure.Figure)

        # check number of subplots
        axes = fig.get_axes()
        npt.assert_equal(len(axes), exp_num_subplots)

        # check title
        ax = axes[0]
        npt.assert_equal(ax.get_title(), exp_title)

        # shouldn't have tick labels
        for tick_label in (ax.get_xticklabels() + ax.get_yticklabels() +
                           ax.get_zticklabels()):
            npt.assert_equal(tick_label.get_text(), '')

        # check if legend is present
        legend = ax.get_legend()
        if exp_legend_exists:
            self.assertTrue(legend is not None)
        else:
            self.assertTrue(legend is None)

        # check axis labels
        npt.assert_equal(ax.get_xlabel(), exp_xlabel)
        npt.assert_equal(ax.get_ylabel(), exp_ylabel)
        npt.assert_equal(ax.get_zlabel(), exp_zlabel)

    def test_plot_no_metadata(self):
        fig = self.min_ord_results.plot()
        self.check_basic_figure_sanity(fig, 1, '', False, '0', '1', '2')

    def test_plot_with_numeric_metadata_and_plot_options(self):
        fig = self.min_ord_results.plot(
            self.df, 'numeric', axes=(1, 0, 2),
            axis_labels=['PC 2', 'PC 1', 'PC 3'], title='a title', cmap='Reds')
        self.check_basic_figure_sanity(
            fig, 2, 'a title', False, 'PC 2', 'PC 1', 'PC 3')

    def test_plot_with_categorical_metadata_and_plot_options(self):
        fig = self.min_ord_results.plot(
            self.df, 'categorical', axes=[2, 0, 1], title='a title',
            cmap='Accent')
        self.check_basic_figure_sanity(fig, 1, 'a title', True, '2', '0', '1')

    def test_plot_with_centroids(self):
        fig = self.min_ord_results.plot(
            self.df, 'categorical', centroids=True, cmap='Set1')
        ax = fig.get_axes()[0]
        labels = [t.get_text() for t in ax.get_legend().get_texts()]
        self.assertTrue("'foo' centroid" in labels)
        self.assertTrue("'22' centroid" in labels)

    def test_plot_without_centroids(self):
        fig = self.min_ord_results.plot(
            self.df, 'categorical', centroids=False, cmap='Set1')
        ax = fig.get_axes()[0]
        legend = ax.get_legend()
        if legend:
            labels = [t.get_text() for t in legend.get_texts()]
            self.assertTrue("'foo' centroid" not in labels)
            self.assertTrue("'22' centroid" not in labels)

    def test_plot_with_invalid_axis_labels(self):
        with self.assertRaisesRegex(ValueError, r'axis_labels.*4'):
            self.min_ord_results.plot(axes=[2, 0, 1],
                                      axis_labels=('a', 'b', 'c', 'd'))

    def test_validate_plot_axes_valid_input(self):
        # shouldn't raise an error on valid input. nothing is returned, so
        # nothing to check here
        samples = self.min_ord_results.samples.values.T
        self.min_ord_results._validate_plot_axes(samples, (1, 2, 0))

    def test_validate_plot_axes_invalid_input(self):
        # not enough dimensions
        with self.assertRaisesRegex(ValueError, r'1 dimension\(s\)'):
            self.min_ord_results._validate_plot_axes(
                np.asarray([[0.1, 0.2, 0.3]]), (0, 1, 2))

        coord_matrix = self.min_ord_results.samples.values.T

        # wrong number of axes
        with self.assertRaisesRegex(ValueError, r'exactly two.*found 0'):
            self.min_ord_results._validate_plot_axes(coord_matrix, [])
        with self.assertRaisesRegex(ValueError, r'exactly two.*found 4'):
            self.min_ord_results._validate_plot_axes(coord_matrix,
                                                     (0, 1, 2, 3))

        # duplicate axes
        with self.assertRaisesRegex(ValueError, r'must be unique'):
            self.min_ord_results._validate_plot_axes(coord_matrix, (0, 1, 0))

        # out of range axes
        with self.assertRaisesRegex(ValueError, r'axes\[1\].*3'):
            self.min_ord_results._validate_plot_axes(coord_matrix, (0, -1, 2))
        with self.assertRaisesRegex(ValueError, r'axes\[2\].*3'):
            self.min_ord_results._validate_plot_axes(coord_matrix, (0, 2, 3))

    def test_get_plot_point_colors_invalid_input(self):
        # column provided without df
        with npt.assert_raises(ValueError):
            self.min_ord_results._get_plot_point_colors(None, 'numeric',
                                                        ['B', 'C'], 'jet')

        # df provided without column
        with npt.assert_raises(ValueError):
            self.min_ord_results._get_plot_point_colors(self.df, None,
                                                        ['B', 'C'], 'jet')

        # column not in df
        with self.assertRaisesRegex(ValueError, r'missingcol'):
            self.min_ord_results._get_plot_point_colors(self.df, 'missingcol',
                                                        ['B', 'C'], 'jet')

        # id not in df
        with self.assertRaisesRegex(ValueError, r'numeric'):
            self.min_ord_results._get_plot_point_colors(
                self.df, 'numeric', ['B', 'C', 'missingid', 'A'], 'jet')

        # missing data in df
        with self.assertRaisesRegex(ValueError, r'nancolumn'):
            self.min_ord_results._get_plot_point_colors(self.df, 'nancolumn',
                                                        ['B', 'C', 'A'], 'jet')

    def test_get_plot_point_colors_no_df_or_column(self):
        obs = self.min_ord_results._get_plot_point_colors(None, None,
                                                          ['B', 'C'], 'jet')
        npt.assert_equal(obs, (None, None))

    def test_get_plot_point_colors_numeric_column(self):
        # subset of the ids in df
        exp = [0.0, -4.2, 42.0]
        obs = self.min_ord_results._get_plot_point_colors(
            self.df, 'numeric', ['B', 'C', 'A'], 'jet')
        npt.assert_almost_equal(obs[0], exp)
        self.assertTrue(obs[1] is None)

        # all ids in df
        exp = [0.0, 42.0, 42.19, -4.2]
        obs = self.min_ord_results._get_plot_point_colors(
            self.df, 'numeric', ['B', 'A', 'D', 'C'], 'jet')
        npt.assert_almost_equal(obs[0], exp)
        self.assertTrue(obs[1] is None)

    def test_get_plot_point_colors_categorical_column(self):
        # subset of the ids in df
        exp_colors = [[0., 0., 0.5, 1.], [0., 0., 0.5, 1.], [0.5, 0., 0., 1.]]
        exp_color_dict = {
            'foo': [0.5, 0., 0., 1.],
            22: [0., 0., 0.5, 1.]
        }
        obs = self.min_ord_results._get_plot_point_colors(
            self.df, 'categorical', ['B', 'C', 'A'], 'jet')
        npt.assert_almost_equal(obs[0], exp_colors)
        npt.assert_equal(obs[1], exp_color_dict)

        # all ids in df
        exp_colors = [[0., 0., 0.5, 1.], [0.5, 0., 0., 1.], [0.5, 0., 0., 1.],
                      [0., 0., 0.5, 1.]]
        obs = self.min_ord_results._get_plot_point_colors(
            self.df, 'categorical', ['B', 'A', 'D', 'C'], 'jet')
        npt.assert_almost_equal(obs[0], exp_colors)
        # should get same color dict as before
        npt.assert_equal(obs[1], exp_color_dict)

    def test_plot_categorical_legend(self):
        fig = plt.figure()
        ax = fig.add_subplot(111, projection='3d')

        # we shouldn't have a legend yet
        self.assertTrue(ax.get_legend() is None)

        self.min_ord_results._plot_categorical_legend(
            ax, {'foo': 'red', 'bar': 'green'})

        # make sure we have a legend now
        legend = ax.get_legend()
        self.assertTrue(legend is not None)

        # do some light sanity checking to make sure our input labels and
        # colors are present
        labels = [t.get_text() for t in legend.get_texts()]
        npt.assert_equal(sorted(labels), ['bar', 'foo'])

        colors = [line.get_color() for line in legend.get_lines()]
        npt.assert_equal(sorted(colors), ['green', 'red'])


@unittest.skipUnless(has_matplotlib, "Matplotlib not available.")
class TestOrdinationResults2DPlotting(unittest.TestCase):
    def setUp(self):
        self.addCleanup(plt.close, "all")

        # DataFrame for testing plot method. Has a categorical column with a
        # mix of numbers and strings. Has a numeric column with a mix of ints,
        # floats, and strings that can be converted to floats. Has a numeric
        # column with missing data (np.nan).
        self.df = pd.DataFrame([['foo', '42'],
                                [22, 0],
                                [22, -4.2],
                                ['foo', '42.19']],
                               index=['A', 'B', 'C', 'D'],
                               columns=['categorical', 'numeric'])

        # Minimal ordination results for easier testing of plotting method.
        # Paired with df above.
        eigvals = np.array([0.50, 0.25])
        samples = np.array([[0.1, 0.2],
                            [0.2, 0.3],
                            [0.3, 0.4],
                            [0.4, 0.5]])
        samples_df = pd.DataFrame(samples, ['A', 'B', 'C', 'D'],
                                  ['PC1', 'PC2'])

        self.min_ord_results = OrdinationResults(
            'PCoA', 'Principal Coordinate Analysis', eigvals, samples_df)
        self.min_ord_results._get_mpl_plt()

    def check_basic_figure_sanity(self, fig, exp_num_subplots, exp_title,
                                  exp_legend_exists, exp_xlabel, exp_ylabel):
        # check type
        self.assertIsInstance(fig, mpl.figure.Figure)

        # check number of subplots
        axes = fig.get_axes()
        npt.assert_equal(len(axes), exp_num_subplots)

        # check title
        ax = axes[0]
        npt.assert_equal(ax.get_title(), exp_title)

        # shouldn't have tick labels
        for tick_label in (ax.get_xticklabels() + ax.get_yticklabels()):
            npt.assert_equal(tick_label.get_text(), '')

        # check if legend is present
        legend = ax.get_legend()
        if exp_legend_exists:
            self.assertTrue(legend is not None)
        else:
            self.assertTrue(legend is None)

        # check axis labels
        npt.assert_equal(ax.get_xlabel(), exp_xlabel)
        npt.assert_equal(ax.get_ylabel(), exp_ylabel)

    def test_plot_no_metadata(self):
        # Test 2D plot without metadata - axes should default to [0, 1]
        fig = self.min_ord_results.plot()
        self.check_basic_figure_sanity(fig, 1, '', False, '0', '1')
    
    def test_plot_explicit_2d_axes(self):
        # Test explicitly passing 2D axes
        fig = self.min_ord_results.plot(axes=[0, 1])
        self.check_basic_figure_sanity(fig, 1, '', False, '0', '1')

    def test_plot_with_numeric_metadata_and_plot_options(self):
        fig = self.min_ord_results.plot(
            self.df, 'numeric', axes=(1, 0),
            axis_labels=['PC 2', 'PC 1'], title='a title', cmap='Reds')
        self.check_basic_figure_sanity(
            fig, 2, 'a title', False, 'PC 2', 'PC 1')

    def test_plot_with_categorical_metadata_and_plot_options(self):
        fig = self.min_ord_results.plot(
            self.df, 'categorical', axes=[0, 1], title='a title',
            cmap='Accent')
        self.check_basic_figure_sanity(fig, 1, 'a title', True, '0', '1')
    
    def test_plot_with_centroids(self):
        fig = self.min_ord_results.plot(
            self.df, 'categorical', centroids=True, cmap='Set1', axes=[0, 1])
        ax = fig.get_axes()[0]
        labels = [t.get_text() for t in ax.get_legend().get_texts()]
        self.assertTrue("'foo' centroid" in labels)
        self.assertTrue("'22' centroid" in labels)

    def test_plot_without_centroids(self):
        fig = self.min_ord_results.plot(
            self.df, 'categorical', centroids=False, cmap='Set1', axes=[0, 1])
        ax = fig.get_axes()[0]
        legend = ax.get_legend()
        if legend:
            labels = [t.get_text() for t in legend.get_texts()]
            self.assertTrue("'foo' centroid" not in labels)
            self.assertTrue("'22' centroid" not in labels)
            
    def test_plot_centroids_without_metadata(self):
        # Test that plotting centroids without metadata raises ValueError.
        with self.assertRaisesRegex(ValueError, r'Metadata must be provided to plot centroids.'):
            self.min_ord_results.plot(centroids=True)
    
    def test_plot_with_confidence_ellipses(self):
        fig = self.min_ord_results.plot(
            self.df, 'categorical', confidence_ellipses=True, cmap='Set1', axes=[0, 1])
        ax = fig.get_axes()[0]
        labels = [t.get_text() for t in ax.get_legend().get_texts()]
        self.assertTrue("'foo' ellipse" in labels)
        self.assertTrue("'22' ellipse" in labels)

    def test_plot_without_confidence_ellipse(self):
        fig = self.min_ord_results.plot(
            self.df, 'categorical', confidence_ellipses=False, cmap='Set1', axes=[0, 1])
        ax = fig.get_axes()[0]
        legend = ax.get_legend()
        if legend:
            labels = [t.get_text() for t in legend.get_texts()]
            self.assertTrue("'foo' ellipse" not in labels)
            self.assertTrue("'22' ellipse" not in labels)
    
    def test_plot_confidence_ellipses_without_metadata(self):
        # Test that plotting confidence ellipses without metadata raises ValueError.
        with self.assertRaisesRegex(ValueError, r'Metadata must be provided to plot confidence ellipses.'):
            self.min_ord_results.plot(confidence_ellipses=True, axes=[0, 1])

    def test_plot_confidence_ellipses_in_3d(self):
        # Test that plotting confidence ellipses in 3D raises ValueError.
        # Need to create a 3D ordination result first
        eigvals_3d = np.array([0.50, 0.25, 0.10])
        samples_3d = np.array([[0.1, 0.2, 0.3],
                               [0.2, 0.3, 0.4],
                               [0.3, 0.4, 0.5],
                               [0.4, 0.5, 0.6]])
        samples_df_3d = pd.DataFrame(samples_3d, ['A', 'B', 'C', 'D'],
                                     ['PC1', 'PC2', 'PC3'])
        ord_results_3d = OrdinationResults(
            'PCoA', 'Principal Coordinate Analysis', eigvals_3d, samples_df_3d)
        ord_results_3d._get_mpl_plt()
        
        with self.assertRaisesRegex(ValueError, r'Confidence ellipses can only be plotted in 2D.'):
            ord_results_3d.plot(
                self.df, 'categorical', confidence_ellipses=True, axes=[0, 1, 2]
            )

    def test_plot_with_invalid_axis_labels(self):
        with self.assertRaisesRegex(ValueError, r'axis_labels.*3'):
            self.min_ord_results.plot(axes=[0, 1],
                                      axis_labels=('a', 'b', 'c'))

    def test_validate_plot_axes_valid_input(self):
        # shouldn't raise an error on valid input. nothing is returned, so
        # nothing to check here
        samples = self.min_ord_results.samples.values.T
        self.min_ord_results._validate_plot_axes(samples, (0, 1))

    def test_validate_plot_axes_invalid_input(self):
        # not enough dimensions
        with self.assertRaisesRegex(ValueError, r'`axes\[2\]` must be >= 0 and < 2.'):
            self.min_ord_results._validate_plot_axes(
                np.asarray([[0.1, 0.2], [0.2, 0.3]]), (0, 1, 2))

        coord_matrix = self.min_ord_results.samples.values.T

        # wrong number of axes
        with self.assertRaisesRegex(ValueError, r'exactly two.*found 0'):
            self.min_ord_results._validate_plot_axes(coord_matrix, [])
        with self.assertRaisesRegex(ValueError, r'exactly two.*found 4'):
            self.min_ord_results._validate_plot_axes(coord_matrix,
                                                     (0, 1, 2, 3))

        # duplicate axes
        with self.assertRaisesRegex(ValueError, r'must be unique'):
            self.min_ord_results._validate_plot_axes(coord_matrix, (0, 0))

        # out of range axes
        with self.assertRaisesRegex(ValueError, r'axes\[1\].*2'):
            self.min_ord_results._validate_plot_axes(coord_matrix, (0, -1))
        with self.assertRaisesRegex(ValueError, r'axes\[1\].*2'):
            self.min_ord_results._validate_plot_axes(coord_matrix, (0, 3))

    def test_get_plot_point_colors_invalid_input(self):
        # column provided without df
        with npt.assert_raises(ValueError):
            self.min_ord_results._get_plot_point_colors(None, 'numeric',
                                                        ['B', 'C'], 'jet')

        # df provided without column
        with npt.assert_raises(ValueError):
            self.min_ord_results._get_plot_point_colors(self.df, None,
                                                        ['B', 'C'], 'jet')

        # column not in df
        with self.assertRaisesRegex(ValueError, r'missingcol'):
            self.min_ord_results._get_plot_point_colors(self.df, 'missingcol',
                                                        ['B', 'C'], 'jet')

        # id not in df
        with self.assertRaisesRegex(ValueError, r'numeric'):
            self.min_ord_results._get_plot_point_colors(
                self.df, 'numeric', ['B', 'missingid'], 'jet')

        # missing data in df
        with self.assertRaisesRegex(ValueError, r'nancolumn'):
            self.min_ord_results._get_plot_point_colors(self.df, 'nancolumn',
                                                        ['B', 'C'], 'jet')

    def test_get_plot_point_colors_no_df_or_column(self):
        obs = self.min_ord_results._get_plot_point_colors(None, None,
                                                          ['B', 'C'], 'jet')
        npt.assert_equal(obs, (None, None))

    def test_get_plot_point_colors_numeric_column(self):
        # subset of the ids in df
        exp = [0.0, -4.2]
        obs = self.min_ord_results._get_plot_point_colors(
            self.df, 'numeric', ['B', 'C'], 'jet')
        npt.assert_almost_equal(obs[0], exp)
        self.assertTrue(obs[1] is None)

        # all ids in df
        exp = [0.0, 42.0]
        obs = self.min_ord_results._get_plot_point_colors(
            self.df, 'numeric', ['B', 'A'], 'jet')
        npt.assert_almost_equal(obs[0], exp)
        self.assertTrue(obs[1] is None)

    def test_get_plot_point_colors_categorical_column(self):
        # subset of the ids in df
        exp_colors = [[0., 0., 0.5, 1.], [0.5, 0., 0., 1.]]
        exp_color_dict = {
            'foo': [0.5, 0., 0., 1.],
            22: [0., 0., 0.5, 1.]
        }
        obs = self.min_ord_results._get_plot_point_colors(
            self.df, 'categorical', ['B', 'A'], 'jet')
        npt.assert_almost_equal(obs[0], exp_colors)
        npt.assert_equal(obs[1], exp_color_dict)

        # all ids in df
        exp_colors = [[0., 0., 0.5, 1.], [0.5, 0., 0., 1.], 
                      [0.5, 0., 0., 1.], [0., 0., 0.5, 1.]]
        obs = self.min_ord_results._get_plot_point_colors(
            self.df, 'categorical', ['B', 'A', 'D', 'C'], 'jet')
        npt.assert_almost_equal(obs[0], exp_colors)
        # should get same color dict as before
        npt.assert_equal(obs[1], exp_color_dict)

    def test_plot_categorical_legend(self):
        fig = plt.figure()
        ax = fig.add_subplot(111)

        # we shouldn't have a legend yet
        self.assertTrue(ax.get_legend() is None)

        self.min_ord_results._plot_categorical_legend(
            ax, {'foo': 'red', 'bar': 'green'})

        # make sure we have a legend now
        legend = ax.get_legend()
        self.assertTrue(legend is not None)

        # do some light sanity checking to make sure our input labels and
        # colors are present
        labels = [t.get_text() for t in legend.get_texts()]
        npt.assert_equal(sorted(labels), ['bar', 'foo'])

        colors = [line.get_color() for line in legend.get_lines()]
        npt.assert_equal(sorted(colors), ['green', 'red'])

    def test_plot_confidence_ellipses_helper(self):
        # Test the _plot_confidence_ellipses helper function directly
        # Create a simple dataframe with enough points per category
        df_sufficient = pd.DataFrame([['foo', '42'],
                                      ['foo', '43'],
                                      ['foo', '44'],
                                      [22, 0],
                                      [22, -4.2],
                                      [22, 5.1]],
                                     index=['A', 'B', 'C', 'D', 'E', 'F'],
                                     columns=['categorical', 'numeric'])
        
        # Create samples with good spread
        samples_sufficient = np.array([[0.1, 0.3],
                                       [0.3, 0.15],
                                       [0.2, 0.4],
                                       [0.5, 0.6],
                                       [0.4, 0.45],
                                       [0.6, 0.7]])
        samples_df_sufficient = pd.DataFrame(samples_sufficient, 
                                             ['A', 'B', 'C', 'D', 'E', 'F'],
                                             ['PC1', 'PC2'])
        
        ord_results = OrdinationResults(
            'PCoA', 'Principal Coordinate Analysis', 
            np.array([0.50, 0.25]), samples_df_sufficient)
        ord_results._get_mpl_plt()
        
        fig, ax = plt.subplots()
        
        category_to_color = {
            'foo': [0.5, 0., 0., 1.],
            22: [0., 0., 0.5, 1.]
        }
        
        # Call the helper function
        ord_results._plot_confidence_ellipses(
            ax, df_sufficient, 'categorical', category_to_color, [0, 1])
        
        # Check that ellipses were added as patches
        patches = ax.patches
        self.assertEqual(len(patches), 2)
        
        # Check that all patches are Ellipse objects
        for patch in patches:
            self.assertIsInstance(patch, mpl.patches.Ellipse)
        
        plt.close(fig)
    
    def test_plot_confidence_ellipses_insufficient_points(self):
        # Test that ellipses are not plotted for categories with < 3 points
        df_sparse = pd.DataFrame([['foo', '42'],
                                  [22, 0]],
                                 index=['A', 'B'],
                                 columns=['categorical', 'numeric'])
        
        samples_sparse = np.array([[0.1, 0.2],
                                   [0.2, 0.3]])
        samples_df_sparse = pd.DataFrame(samples_sparse, ['A', 'B'],
                                         ['PC1', 'PC2'])
        
        ord_results = OrdinationResults(
            'PCoA', 'Principal Coordinate Analysis', 
            np.array([0.50, 0.25]), samples_df_sparse)
        ord_results._get_mpl_plt()
        
        fig, ax = plt.subplots()
        
        category_to_color = {
            'foo': [0.5, 0., 0., 1.],
            22: [0., 0., 0.5, 1.]
        }
        
        ord_results._plot_confidence_ellipses(
            ax, df_sparse, 'categorical', category_to_color, [0, 1])
        
        # Should have 0 ellipses since no category has 3+ points
        patches = ax.patches
        self.assertEqual(len(patches), 0)
        
        plt.close(fig)
        

if __name__ == '__main__':
    unittest.main()
