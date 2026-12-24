"""The harder test with small and clustered samples: no promise may know the rain at the places of use, and the samples are what they are called."""
import os
import sys
import numpy as np
import pandas as pd
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/clustered"]
import maps
from geometry import xyz


def network(n=700, seed=3):
    rng = np.random.default_rng(seed); lat, lon = 20 + 12 * rng.random(n), 70 + 14 * rng.random(n); X = xyz(lat, lon); D = np.linalg.norm(X[:, None] - X[None], axis=2); y = 6 + 0.4 * np.linalg.cholesky(np.exp(-D / 300) + 0.05 * np.eye(n)) @ rng.standard_normal(n); return X, lat, lon, 500 * rng.random(n), y


def test_no_promise_sees_the_truth():
    X, lat, lon, z, y = network(); G = maps.groups(X); first = 1850 + np.argsort(np.argsort(lat)) // 7
    for d, design in enumerate(maps.DESIGNS + maps.OLD):
        rng = np.random.default_rng(d); s = maps.oldest(first, rng) if design in maps.OLD else maps.draw(design, X, G, rng); free = np.setdiff1d(np.arange(len(X)), s); u, cells = maps.places_of_use(lat, lon, free, rng); other = y.copy(); other[free] += np.random.default_rng(9).normal(0, 5, len(free)); a, b = (maps.one_map(X, lat, lon, z, v, s, u, 1e6, np.random.default_rng(5)) for v in (y, other))
        assert a.pop("real") != b.pop("real") and all(np.isclose(a[k], b[k], rtol=1e-12, equal_nan=True) for k in a), design


def test_samples():
    X, lat, lon, z, y = network(3000); G = maps.groups(X); rng = np.random.default_rng(1)
    for design in maps.DESIGNS:
        s = maps.draw(design, X, G, rng); assert len(s) == len(set(s)) == maps.N
        most = np.sort(np.bincount(G[s], minlength=100))[::-1]; assert {"random": most[:10].sum() < 60, "moderate": most[:20].sum() >= 50, "strong": most[:10].sum() >= 90, "half": True}[design]
    s = maps.draw("half", X, G, rng); d = np.linalg.norm(X - X[s].mean(0), axis=1); assert np.quantile(d, 0.95) > 1.2 * d[s].max()                 # a good part of the network lies beyond every station of the map


def test_oldest():
    first = np.r_[np.full(80, 1900), np.full(60, 1890), np.full(300, 1950)]; a, b = (maps.oldest(first, np.random.default_rng(k)) for k in (0, 1))
    assert len(set(a)) == maps.N and set(range(80, 140)) <= set(a) and first[a].max() == 1900 and set(a) != set(b)                      # all of 1890, then some of 1900 at random


def test_every_part_of_the_area_counts_alike():
    lat, lon = np.r_[np.full(900, 10.5), 11.5] + 0, np.r_[np.linspace(20.01, 20.99, 900), 20.5]; u, cells = maps.places_of_use(lat, lon, np.arange(901), np.random.default_rng(0)); assert cells == 2 and abs((u == 900).mean() - 0.5) < 0.05


def test_verdicts():
    import compare
    def table(shift, spread, n=12):
        rng = np.random.default_rng(2); rows = [dict(country=f"C{c}", year=t, real=1.0, way=np.exp(shift + spread * e + 0.02 * rng.standard_normal())) for c, e in enumerate(np.linspace(-1, 1, n)) for t in range(6)]; return compare.average(pd.DataFrame(rows), "way")["verdict"]
    assert table(0, 0.05) == "right within 10%" and table(-0.3, 0.05) == "too hopeful" and table(0.3, 0.05) == "too gloomy" and table(-0.08, 0.3) == "unclear"


def test_the_words_for_the_oldest_stations():
    import unread
    def words(ratio, loo, n=18):
        rng = np.random.default_rng(4); rows = [dict(country="US" if c == 0 else f"C{c}", year=t, design="oldest", real=1.0, ratio=np.exp(ratio + 0.1 * e + 0.02 * rng.standard_normal()), **{"leave one out": np.exp(loo + 0.1 * e)}) for c, e in enumerate(np.linspace(-1, 1, n)) for t in range(6)]; return list(unread.verdicts_old(pd.DataFrame(rows)).outcome)
    assert words(0, -0.3) == ["holds", "holds", "holds"] and words(-0.5, -0.3) == ["fails", "fails", "fails"] and words(-0.17, -0.19) == ["unclear", "unclear", "holds"] and words(0, -0.02)[2] == "unclear"


def test_the_guard_knows_every_file():
    """The reader refuses to start unless all of these are public. A module of this repository that it uses and that is missing here would slip through."""
    import unread
    used = {os.path.relpath(f, unread.ROOT) for f in (os.path.abspath(getattr(m, "__file__", None) or "/") for m in list(sys.modules.values())) if f.startswith(unread.ROOT + os.sep)}
    assert {"clustered/maps.py", "clustered/compare.py", "clustered/unread.py", "environment/forest.py", "explore/three_uses.py", "src/gap.py", "src/geometry.py", "src/maptests.py", "src/totals.py", "src/common.py", "src/opened.py"} <= used
