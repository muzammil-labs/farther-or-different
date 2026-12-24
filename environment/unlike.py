"""How unlike the stations are the places of use in their predictors, and how unlike are the hidden stations of each fold test? No rain is read.
Distance to the nearest station that the map may use, over all 25 predictors, each divided by its standard deviation at the old stations.
python environment/unlike.py      (after environment/forest.py)   Writes environment/results/unlike.csv and unlike_by_wave.csv.
Averages over countries with at least 20 such stations, plain means with 99% intervals"""
import os
import pickle
import sys
from multiprocessing import Pool
import numpy as np
import pandas as pd
from scipy import stats as st
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/.."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore", HERE]
import common
from forest import K, PLACES, balanced, matched_folds, predictors
from geometry import split_wave
from maptests import block_of


def nearest(A, B, same=False):
    """Distance from each row of B to the nearest row of A; if the tables are the same, to the nearest other row."""
    out = np.empty(len(B)); a = (A ** 2).sum(1)
    for i in range(0, len(B), 1000):
        d = a + (B[i:i + 1000] ** 2).sum(1)[:, None] - 2 * B[i:i + 1000] @ A.T
        if same:
            d[np.arange(len(d)), i + np.arange(len(d))] = np.inf
        out[i:i + 1000] = np.sqrt(np.maximum(d.min(1), 0))
    return out


def again(net, T):
    """The folds of forest.py again, from the same random numbers. The saved km to the nearest station show that they are the same."""
    from scipy.spatial import cKDTree
    from sklearn.cluster import KMeans
    e = pickle.load(open(f"{PLACES}/waves/{net}_{T}.pkl", "rb")); i, g, X = common.networks()[net]; old = split_wave(g, X, T, "new", None, common.has_total(g, T))[0]; new, far = e["new"]["st"], e["far"]
    P = predictors(g.id.values[np.r_[old, new]], T + 4).astype(float); m, s = P[:len(old)].mean(0), np.maximum(P[:len(old)].std(0), 1e-9); O, N = np.split((P - m) / s, [len(old)]); rng = np.random.default_rng([common.SEED, i, T, 11]); rng.integers(2 ** 31); rng.permutation(old); rng.permutation(old)
    to = cKDTree(X[old]).query(X[new])[0]; F = dict(random=rng.permutation(len(old)) % K, blocks=balanced(block_of(g.lat.values[old], g.lon.values[old]), rng), environment=KMeans(K, n_init=3, random_state=0).fit(O).labels_, matching=matched_folds(X[old], to, rng))
    if far.any():
        F["matching, remote"] = matched_folds(X[old], to[far], rng)
    for name, f in F.items():
        km = np.full(len(old), np.nan)
        for k in np.unique(f):
            if (f != k).sum() >= 40:
                km[f == k] = cKDTree(X[old[f != k]]).query(X[old[f == k]])[0]
        ok, q = np.isfinite(km), e["folds"][name]; assert (old[ok] == q["st"]).all() and np.allclose(km[ok], q["d1"], rtol=1e-3, atol=1e-2), (net, T, name, "not the folds of forest.py"); F[name] = np.where(ok, f, -1)
    return e, g, X, old, O, N, F


def one(job):
    """Mean distances in predictors in one wave, as logarithms."""
    net, T = job; e, g, X, old, O, N, F = again(net, T); far = e["far"]; r = dict(net=net, T=T, n=len(N), remote=int(far.sum())); d = nearest(O, N); r |= {"new": np.log(d.mean()), "new, remote": np.log(d[far].mean()) if far.any() else np.nan, "old": np.log(nearest(O, O, True).mean())}
    for name, f in F.items():
        z = np.full(len(old), np.nan)
        for k in np.unique(f[f >= 0]):
            z[f == k] = nearest(O[f != k], O[f == k])
        r[name] = np.log(np.nanmean(z))
    return r


if __name__ == "__main__":
    J = sorted((f[:-4].rsplit("_", 1)[0], int(f[:-4].rsplit("_", 1)[1])) for f in os.listdir(f"{PLACES}/waves") if f.endswith(".pkl"))
    with Pool(2) as pool:
        D = pd.DataFrame(pool.map(one, J, chunksize=1))
    D["country"] = D.net.str[:2]; os.makedirs(f"{HERE}/results", exist_ok=True); D.to_csv(f"{HERE}/results/unlike_by_wave.csv", index=False, float_format="%.5g"); rows = []
    for use, w in (("new", "n"), ("new, remote", "remote")):
        for name in ("old", "random", "matching" if use == "new" else "matching, remote", "blocks", "environment"):
            q = D[D[w] > 0]; c = q.groupby("country")[[use, name, w]].apply(lambda z: np.average(z[name] - z[use], weights=z[w])); c = c[q.groupby("country")[w].sum() >= 20]; h = st.t.ppf(0.995, len(c) - 1) * c.std() / np.sqrt(len(c)); rows.append(dict(places=use, hidden=name, countries=len(c), ratio=np.exp(c.mean()), low=np.exp(c.mean() - h), high=np.exp(c.mean() + h)))
    R = pd.DataFrame(rows); R.to_csv(f"{HERE}/results/unlike.csv", index=False, float_format="%.4g"); print(len(D), "waves. Mean distance in predictors at hidden stations against that at the places of use, averaged over countries"); print(R.round(2).to_string(index=False))
