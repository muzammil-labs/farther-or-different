"""A harder test: maps made from small and clustered samples, checked all over the area at stations that were not drawn.

A network has hundreds or thousands of rain stations in one year. A map is made from 100 of them. The error is known at all the others. It is averaged over
the gauged area: a 1-degree cell with stations, drawn by its area, then a random station in it, 1,500 times.
The first three samples follow de Bruin et al. (2022). The network is first cut into 100 groups of neighbouring stations (k-means):
  random      100 stations at random
  moderate    50 from 20 of the groups, 50 from the others
  strong      90 from 10 of the groups, 10 from the others. In small networks from as many groups as are needed to hold them
  half        100 at random from the half of the stations nearest to one of them. The other half holds none, so the map must reach far out
  oldest      the 100 that opened first, ties at random: the network as it once grew. In networks with at least 150 stations
The map is that of the main study: kriging from the 16 nearest stations, variogram chosen by leaving out one station.
Every promise uses the rain of the 100 stations only, and the places of the others.
python clustered/maps.py YEAR [YEAR ...]      The first four samples. Writes clustered/results/maps_FIRST_LAST.csv, one row for each map"""
import os
import sys
from multiprocessing import Pool
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")                    # many small matrices: one thread each is ten times as fast
import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.optimize import isotonic_regression
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/.."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore", f"{ROOT}/environment"]
import common
from forest import krige, matched_folds
from gap import VARIOGRAMS, weights
from geometry import NK, first_of_each_place
from maptests import block_of, match_distances, nearest_outside, rake
from three_uses import NEAR, NUGGETS, RANGES, stated
N, DRAWS, LEAST, PLACES, DESIGNS = 100, 4, 300, 1500, ("random", "moderate", "strong", "half"); OLD, LEAST_OLD = ("oldest",), 150; HIDDEN = (1, 2, 3, 4, 6, 8, 12, 20, 40); FIT = HIDDEN[:8]


def some(at, k, rng):
    return rng.choice(at, min(k, len(at)), replace=False)


def draw(design, X, group, rng, n=N):
    """Which stations make the map. group: the group of each station, 0 to 99."""
    if design == "random":
        return some(np.arange(len(X)), n, rng)
    if design == "half":
        c = rng.integers(len(X)); return some(np.argsort(np.linalg.norm(X - X[c], axis=1))[:len(X) // 2], n, rng)
    dense, share = {"moderate": (20, 0.5), "strong": (10, 0.9)}[design]; g = rng.permutation(group.max() + 1); held = np.cumsum(np.bincount(group)[g]); inside = np.isin(group, g[:max(dense, int(np.searchsorted(held, share * n)) + 1)]); s = some(np.where(inside)[0], round(share * n), rng); return np.r_[s, some(np.where(~inside)[0], n - len(s), rng)]


def oldest(first, rng, n=N):
    """The n stations that opened first; those that opened in the same year are in random order."""
    return np.lexsort((rng.random(len(first)), first))[:n]


def places_of_use(lat, lon, free, rng, k=PLACES):
    """Stations that were not drawn, so that every part of the gauged area counts alike: a 1-degree cell by its area, then a station in it."""
    cell = np.floor(lat[free]).astype(int) * 1000 + np.floor(lon[free]).astype(int); u, ix, n = np.unique(cell, return_inverse=True, return_counts=True); p = np.cos(np.radians(np.floor(lat[free]) + 0.5)) / n[ix]; return rng.choice(free, k, p=p / p.sum()), len(u)


def second(tests):
    """The variogram for the uncertainty: best log score for the errors when 1 to 20 stations are hidden together (explore/three_uses.py)."""
    T = [tests[m] for m in FIT if m in tests]; e = np.concatenate([t["e"] for t in T]); score = {}
    for v in ((r, g) for r in RANGES for g in NUGGETS):
        u = np.concatenate([stated(t, v) for t in T]); score[v] = np.log((e / u).mean()) + np.log(u).mean()
    return min(score, key=score.get)


def rising(x, e, to):
    """Isotonic fit of the errors e on x, read at `to`, flat beyond the ends."""
    ux, ix, n = np.unique(x, return_inverse=True, return_counts=True); f = isotonic_regression(np.bincount(ix, e) / n, weights=n).x; return np.interp(to, ux, f)


def intensity(A, B, area):
    """Stations of the sample A for each square km, at A and at the places B. Gaussian kernel; its width by Cronie and van Lieshout (2018): the sum of
    1 / intensity over the sample should give the area."""
    D, E = (np.linalg.norm(P[:, None] - A[None], axis=2) for P in (A, B)); f = lambda Q, h: np.exp(-(Q / h) ** 2 / 2).sum(1) / (2 * np.pi * h ** 2); H = np.geomspace(5, 2000, 60); h = H[int(np.argmin([abs((1 / f(D, h)).sum() - area) for h in H]))]; return f(D, h), np.maximum(f(E, h), f(D, h).min() * 1e-6)


def uneven(A, B, r, la, lb):
    """The model with uneven variance of de Bruin et al. (2022): residuals r of the ten random folds, their size a smooth function of the sampling intensity
    (la at the sample, lb at the places of use), their standardised values kriged. The mean absolute error follows directly, without simulated fields."""
    mu = r.mean(); x, q = np.log(la), np.log(lb); o = np.argsort(x); k = max(len(r) // 2, 5)

    def size(t):
        d = np.abs(x[None] - t[:, None]); w = np.clip(1 - (d / np.maximum(np.partition(d, k - 1, axis=1)[:, k - 1:k], 1e-9)) ** 3, 0, None) ** 3; return np.sqrt((w * (r - mu) ** 2).sum(1) / w.sum(1))
    z = (r - mu) / size(x); D = np.linalg.norm(A[:, None] - A[None], axis=2); best = None
    for a in RANGES:
        for g in (0.05, 0.2, 0.4, 0.6, 0.8, 0.95):
            C = (1 - g) * np.exp(-D / a) + g * np.eye(len(A)); s, ld = np.linalg.slogdet(C); v = z @ np.linalg.solve(C, z) / len(z); score = len(z) * np.log(v) + ld
            if best is None or score < best[0]:
                best = (score, a, g, v, np.linalg.inv(C))
    _, a, g, v, I = best; c = (1 - g) * np.exp(-np.linalg.norm(B[:, None] - A[None], axis=2) / a); one = np.ones(len(A)); W = c @ I; m = one @ I @ z / (one @ I @ one); lack = 1 - W @ one; mean = m + W @ (z - m); sd = np.sqrt(np.maximum(v * (1 - (W * c).sum(1) + lack ** 2 / (one @ I @ one)), 1e-12)); b = size(q); M, S = mu + b * mean, b * sd
    return (S * np.sqrt(2 / np.pi) * np.exp(-(M / S) ** 2 / 2) + M * (1 - 2 * st.norm.cdf(-M / S))).mean()


def one_map(X, lat, lon, z, y, s, u, area, rng):
    """All promises for the map made from the stations s, at the places u, and the error really found there."""
    A = X[s]; tree = cKDTree(A); D, J = tree.query(A, k=len(s)); D, near = D[:, 1:], s[J[:, 1:]]; field = np.full(len(X), np.nan); field[s] = y[s]
    v = VARIOGRAMS[int(np.argmin([np.mean(((weights(X, s, near[:, :NK], [q])[0] * field[near[:, :NK]]).sum(1) - field[s]) ** 2) for q in VARIOGRAMS]))]

    def look(target, nbr, true):
        q = krige(X, field, target, nbr, v); q["r"] = q.pop("value") - true; q["e"] = np.abs(q["r"]); return q
    T = {m: look(s, near[:, m - 1:m - 1 + NK], field[s]) for m in HIDDEN if len(s) - 1 >= m - 1 + NK}; L = T[1]; U = look(u, s[tree.query(X[u], k=NK)[1]], y[u]); w = second(T)
    for q in (*T.values(), U):
        q["u"], q["s"] = stated(q, w), stated(q, v)
    e, d1, r = L["e"], U["d1"].astype(float), {}; r["leave one out"] = e.mean(); fold, F, G = rng.permutation(len(s)) % 10, np.empty(len(s)), np.empty(len(s))
    for f, out in ((fold, F), (matched_folds(A, d1, rng), G)):
        for k in np.unique(f):
            tr, h = s[f != k], s[f == k]; out[f == k] = look(h, tr[cKDTree(X[tr]).query(X[h], k=NK)[1]], field[h])["r"] if len(tr) >= NK else np.nan
    r["ten random folds"], r["matched folds"] = np.abs(F).mean(), np.nanmean(np.abs(G)); b = nearest_outside(tree, A, block_of(lat[s], lon[s]), block_of(lat[s], lon[s])); ok = b[:, 0] >= 0
    r["200 km blocks"] = look(s[ok], s[b[ok]], field[s][ok])["e"].mean() if ok.sum() >= 20 else np.nan; cut = match_distances(D, d1, min(D.shape[1] - NK, len(s) // 2)); r["distance matching"] = look(s, np.take_along_axis(near, cut[:, None] + np.arange(NK), 1), field[s])["e"].mean()
    r["target weighting"] = rake([D[:, 0], z[s]], [d1, z[u]]) @ e; many = list(T.values()); E, D1, H = np.concatenate([t["e"] for t in many]), np.concatenate([t["d1"] for t in many]).astype(float), np.tile(z[s], len(many)); r["target weighting, nine ways of hiding"] = rake([D1, H], [d1, z[u]]) @ E
    i, j = intensity(A, X[u], area); r["weighting by sampling intensity"] = (np.abs(F) / i).sum() / (1 / i).sum(); r["model with uneven variance"] = uneven(A, X[u], F, i, j); r["profile over distance"] = rising(D1, E, d1).mean()
    q = e / L["u"]; r["ratio"] = q.mean() * U["u"].mean(); c = tree.query(X[u], k=min(NEAR, len(s)))[1]; r["combined"] = (q[c].mean(1) * U["u"]).mean(); r["ratio, variogram of the map"] = (e / L["s"]).mean() * U["s"].mean()
    m = min(T, key=lambda k: abs(np.log(T[k]["u"].mean() / U["u"].mean()))); r["ratio, aimed"] = (T[m]["e"] / T[m]["u"]).mean() * U["u"].mean(); r["hidden for that"] = m
    return dict(real=U["e"].mean(), foretold=np.log(L["u"].mean() / U["u"].mean()), range_km=w[0], nugget=w[1], km_hidden=np.median(D[:, 0]), km_used=np.median(d1), **r)


def rain_of(year):
    """ln(mm + 10) of every station with a full year, for a year that is already open. Years nobody has read need their own reader."""
    import opened
    assert (year - 1900) % 3 == 0 and year <= 2023, "this year has not been read"; return lambda g: opened.rain(g, year - 4), lambda g: common.has_total(g, year - 4)


def groups(X, k=100):
    from sklearn.cluster import KMeans
    return KMeans(k, n_init=1, max_iter=50, random_state=0).fit(X).labels_


def one_year(year, rain_of=rain_of, designs=DESIGNS):
    """All maps of one year. designs: DESIGNS, four draws of each in networks with at least 300 stations, or OLD, one map in those with at least 150."""
    rows = []; rain, full = rain_of(year); least = LEAST if designs == DESIGNS else LEAST_OLD
    for net, (i, g, X) in common.networks().items():
        y = rain(g); at = np.where(full(g) & np.isfinite(y))[0]
        if len(at) >= least:
            at = first_of_each_place(X, g["first"].values, at)
        if len(at) >= least:
            z = g.elev.fillna(g.elev.iloc[at].median()).values[at]; P, lat, lon = X[at], g.lat.values[at], g.lon.values[at]; G = groups(P) if designs == DESIGNS else None; c = np.unique(np.c_[np.floor(lat), np.floor(lon)], axis=0); area = (111.2 ** 2 * np.cos(np.radians(c[:, 0] + 0.5))).sum()
            for design in designs:
                d = (DESIGNS + OLD).index(design)
                for k in range(DRAWS if designs == DESIGNS else 1):
                    rng = np.random.default_rng([common.SEED, 5, i, year, d, k]); s = draw(design, P, G, rng) if G is not None else oldest(g["first"].values[at], rng); u, cells = places_of_use(lat, lon, np.setdiff1d(np.arange(len(at)), s), rng); rows.append(dict(country=net[:2], net=net, year=year, design=design, draw=k, stations=len(at), cells=cells, places=len(np.unique(u)), **one_map(P, lat, lon, z, y[at], s, u, area, rng)))
    return rows


if __name__ == "__main__":
    years = [int(v) for v in sys.argv[1:]]; os.makedirs(f"{HERE}/results", exist_ok=True)
    with Pool(2) as pool:
        R = pd.DataFrame([r for q in pool.imap(one_year, years) for r in q])
    path = f"{HERE}/results/maps_{years[0]}_{years[-1]}.csv"; R.to_csv(path, index=False, float_format="%.6g"); print(len(R), "maps,", R.net.nunique(), "networks,", R.country.nunique(), "countries ->", path)
