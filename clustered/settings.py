"""Were the other ways tried fairly? The harder test again on the 14 open years, with other settings of three of them:
  profile over distance      from leave-one-out errors alone, from one to four hidden stations, or from all nine ways of hiding, each drawn as a rising
                             curve, as the means of ten equal groups, or as a power of distance
  model with uneven variance with the tails of the errors allowed for, instead of normal errors
  matched folds              the best of 24 numbers of clusters, from 10 to 98, instead of three
Same samples, same truth, same variogram as in clustered/maps.py.
python clustered/settings.py      Writes clustered/results/settings.csv"""
import os
import sys
from multiprocessing import Pool
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import compare
import maps
from forest import krige, nearest_outside
from gap import VARIOGRAMS, weights
from geometry import NK
from maps import HIDDEN, intensity, one_map, rising, uneven
WAYS = {"nine ways of hiding": HIDDEN, "one to four hidden": (1, 2, 3, 4), "leave one out only": (1,)}


def bins(x, e, to, k=10):
    a = np.searchsorted(np.quantile(x, np.linspace(0, 1, k + 1)[1:-1]), x); n = np.bincount(a); return np.interp(to, np.bincount(a, x) / n, np.bincount(a, e) / n)


def power(x, e, to):
    """Mean error as a power of distance, fitted like a quasi-Poisson model."""
    c = np.log(x).mean(); M = np.c_[np.ones(len(x)), np.log(x) - c]; b = np.r_[np.log(e.mean()), 0.0]
    for _ in range(50):
        m = np.exp(M @ b); b = b + np.linalg.solve((M * m[:, None]).T @ M, M.T @ (e - m))
    return np.exp(b[0] + b[1] * (np.log(to) - c))


def finer(P, to, rng, k=10):
    """Folds as in environment/forest.py, matched_folds, with many more numbers of clusters to choose from."""
    from sklearn.cluster import KMeans
    grid = np.linspace(0, 1, 200); goal = np.quantile(to, grid); best = rng.permutation(len(P)) % k; miss = np.abs(np.quantile(nearest_outside(P, best), grid) - goal).mean(); axis = np.linalg.svd(P - P.mean(0), full_matrices=False)[2][0]
    for q in np.unique(np.round(np.geomspace(k, len(P) - 2, 24)).astype(int)):
        c = KMeans(q, n_init=1, max_iter=20, random_state=int(rng.integers(2 ** 31))).fit(P); order = np.empty(q, int); order[np.argsort(c.cluster_centers_ @ axis)] = np.arange(q); fold = order[c.labels_] % k
        if np.bincount(fold, minlength=k).max() <= len(P) / 2 and len(np.unique(fold)) > 1:
            m = np.abs(np.quantile(nearest_outside(P, fold), grid) - goal).mean(); best, miss = (fold, m) if m < miss else (best, miss)
    return best


def other_settings(X, lat, lon, z, y, s, u, area, rng):
    A = X[s]; tree = cKDTree(A); J = tree.query(A, k=len(s))[1]; near = s[J[:, 1:]]; field = np.full(len(X), np.nan); field[s] = y[s]; d1 = tree.query(X[u])[0]; r = one_map(X, lat, lon, z, y, s, u, area, rng); keep = {k: r[k] for k in ("real", "ratio", "profile over distance", "model with uneven variance", "matched folds")}
    v = VARIOGRAMS[int(np.argmin([np.mean(((weights(X, s, near[:, :NK], [q])[0] * field[near[:, :NK]]).sum(1) - field[s]) ** 2) for q in VARIOGRAMS]))]; T = {m: krige(X, field, s, near[:, m - 1:m - 1 + NK], v) for m in HIDDEN}
    for name, ways in WAYS.items():
        x, e = np.concatenate([T[m]["d1"] for m in ways]).astype(float), np.concatenate([np.abs(T[m]["value"] - field[s]) for m in ways]); keep |= {f"profile, {how}, {name}": f(x, e, d1).mean() for how, f in (("rising curve", rising), ("ten groups", bins), ("power of distance", power))}
    F = np.empty(len(s)); G = np.empty(len(s)); random = rng.permutation(len(s)) % 10
    for fold, out in ((random, F), (finer(A, d1, rng), G)):
        for k in np.unique(fold):
            tr, h = s[fold != k], s[fold == k]; out[fold == k] = krige(X, field, h, tr[cKDTree(X[tr]).query(X[h], k=NK)[1]], v)["value"] - field[h]
    i, j = intensity(A, X[u], area); keep["model with uneven variance, tails allowed for"] = uneven(A, X[u], F, i, j) * np.abs(F - F.mean()).mean() / F.std() / np.sqrt(2 / np.pi); keep["matched folds, finer search"] = np.abs(G).mean(); return keep


def one_year(year):
    maps.one_map = other_settings; return maps.one_year(year)


if __name__ == "__main__":
    with Pool(2) as pool:
        R = pd.DataFrame([r for q in pool.imap(one_year, range(1906, 2024, 9)) for r in q])
    A = pd.read_csv(f"{HERE}/results/maps_1906_2023.csv"); assert all(np.allclose(R[c], A[c], rtol=1e-4) for c in ("real", "ratio", "profile over distance", "model with uneven variance", "matched folds"))
    W = [c for c in R.columns if c not in ("country", "net", "year", "design", "draw", "stations", "cells", "places", "real")]; T = pd.DataFrame([dict(way=w, **{d: compare.average(R[R.design == d], w)["gap"] for d in maps.DESIGNS}) for w in W]); T["largest_factor"] = np.exp(np.abs(np.log1p(T[list(maps.DESIGNS)] / 100)).max(axis=1)); T.sort_values("largest_factor").to_csv(f"{HERE}/results/settings.csv", index=False, float_format="%.4g"); print(len(R), "maps"); print(T.sort_values("largest_factor").round(3).to_string(index=False))
