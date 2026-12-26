import numpy as np

from skbio.diversity.alpha import dominance


def test_finite_dominance():
    counts = np.array([20, 10], dtype=np.uint8)
    np.testing.assert_allclose(dominance(counts, finite=True), 470 / 870)
    assert dominance(np.array([50000], dtype=np.int32), finite=True) == 1
