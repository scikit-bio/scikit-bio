import cProfile
import pstats
import io
from skbio.stats.ordination._mmvec import random_multimodal, mmvec

X, Y, *_ = random_multimodal(
    n_features_x=200, n_features_y=2000, n_samples=200, n_components=3,
    x_total=1000, y_total=100000, seed=42,
)

pr = cProfile.Profile()
pr.enable()
mmvec(X, Y, dimensions=3, optimizer="adam", max_iter=100, batch_size=50, seed=0, engine="cython")
pr.disable()

s = io.StringIO()
ps = pstats.Stats(pr, stream=s).sort_stats("cumulative")
ps.print_stats(25)
print("=== ADAM (cumulative) ===")
print(s.getvalue())

s2 = io.StringIO()
ps2 = pstats.Stats(pr, stream=s2).sort_stats("tottime")
ps2.print_stats(25)
print("=== ADAM (tottime / self time) ===")
print(s2.getvalue())
