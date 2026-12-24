"""Maps made from environmental predictors, the kind that much of the dispute about map validation is about. For every wave two maps of ln(rain):
  forest            a random forest on the 25 predictors of predictors.py: height, terrain, sea, climate, greenness, weather of the year. It is
                    given no coordinates and no rain of a neighbour
  forest + kriging  the same, with its out-of-bag residuals kriged from the 16 nearest stations as in src/gap.py
Both are tested on old stations in five ways, each with ten folds and everything fitted again without the fold:
  random            stations drawn at random
  blocks            whole squares of 200 km (Roberts et al. 2017)
  environment       ten clusters of similar predictors (Roberts et al. 2017)
  matching          clusters of stations, as large as needed to give the nearest distances of the places of use (kNNDM, Linnenbrink et al. 2024)
  weighting         errors of the random folds, weighted towards the places of use (Brenning and Suesse 2026); worked out in uses.py
and by the errors that come for free: out of the bag (forest) and leave one out on the residuals (forest + kriging).
python environment/forest.py          all waves since 1956 that are already open. One file for each wave in environment/data/waves"""
import os
import pickle
import sys
from multiprocessing import Pool
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/.."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore"]
import common
import opened
from gap import VARIOGRAMS, weights
from geometry import NK, split_wave
from maptests import block_of
RANGES, HIDDEN, FIRST, K = (50.0, 150.0, 450.0, 1350.0, 4050.0), (1, 2, 3, 4, 6, 8, 12, 20), 1956, 10; PLACES = f"{HERE}/data"


def predictors(ids, year, cache={}):
    if not cache:
        cache["S"], cache["Y"] = (pickle.load(open(f"{PLACES}/{f}.pkl", "rb")) for f in ("static", "yearly"))
    return np.c_[cache["S"].loc[ids].values, cache["Y"][year].loc[ids].values]


def fit(P, y, train, target, seed):
    """Random forest with the settings of the main study. Its values at the target, and the out-of-bag residuals of the training stations."""
    from sklearn.ensemble import RandomForestRegressor
    m = RandomForestRegressor(200, min_samples_leaf=5, max_features=1 / 3, max_samples=min(3000, len(train)), oob_score=True, random_state=seed, n_jobs=1).fit(P[train], y[train]); return m.predict(P[target]), y[train] - m.oob_prediction_


def krige(X, field, target, nbr, v):
    """Kriging of a field from the given neighbours: its value, distance to the 1st and 8th, and the parts of the stated variance (see explore/targets.py)."""
    n = len(target); out = dict(value=np.empty(n), d1=np.empty(n, np.float32), d8=np.empty(n, np.float32), q=np.empty(n, np.float32), a=np.empty((n, len(RANGES)), np.float32))
    for i in range(0, n, 2000):
        t, b, h = target[i:i + 2000], nbr[i:i + 2000], slice(i, i + 2000); w = weights(X, t, b, [v])[0].astype(float); B = X[b]; d = np.linalg.norm(B - X[t][:, None], axis=2); E = np.linalg.norm(B[:, :, None] - B[:, None], axis=3); out["value"][h] = (w * field[b]).sum(1); out["d1"][h], out["d8"][h], out["q"][h] = d[:, 0], d[:, 7], (w ** 2).sum(1)
        for k, r in enumerate(RANGES):
            out["a"][h, k] = 2 * (w * np.exp(-d / r)).sum(1) - np.einsum("ni,nij,nj->n", w, np.exp(-E / r), w)
    return out


def balanced(group, rng, k=K):
    """Whole groups into k folds, in random order, each to the smallest fold so far."""
    size, fold = np.zeros(k), np.empty(len(group), int)
    for u in rng.permutation(np.unique(group)):
        f = int(size.argmin()); fold[group == u] = f; size[f] += (group == u).sum()
    return fold


def nearest_outside(P, fold):
    d = np.empty(len(P))
    for k in np.unique(fold):
        d[fold == k] = cKDTree(P[fold != k]).query(P[fold == k])[0]
    return d


def matched_folds(P, to, rng, k=K):
    """kNNDM: from random folds to ever larger clusters, the folds whose nearest distances come closest to those of the places of use. Clusters go
    to the folds in the order of their first principal component."""
    from sklearn.cluster import KMeans
    grid = np.linspace(0, 1, 200); goal = np.quantile(to, grid); best = rng.permutation(len(P)) % k; miss = np.abs(np.quantile(nearest_outside(P, best), grid) - goal).mean(); axis = np.linalg.svd(P - P.mean(0), full_matrices=False)[2][0]
    for q in [q for q in (10, 20, 40, 80, 160, 320, 640, 1280, 2560) if q <= len(P) // 2]:
        c = KMeans(q, n_init=1, max_iter=20, random_state=int(rng.integers(2 ** 31))).fit(P); order = np.empty(q, int); order[np.argsort(c.cluster_centers_ @ axis)] = np.arange(q); fold = order[c.labels_] % k; share = np.bincount(fold, minlength=k) / len(P)
        if share.max() > 0.5 or len(np.unique(fold)) < 2:
            continue
        m = np.abs(np.quantile(nearest_outside(P, fold), grid) - goal).mean()
        if m < miss:
            best, miss = fold, m
    return best


def wave(net, T, rain=None):
    """Errors of both maps at new stations and at hidden old ones. rain: ln(rain) of all stations, by default the opened values."""
    path = f"{PLACES}/waves/{net}_{T}.pkl"
    if os.path.exists(path):
        return path
    from sklearn.cluster import KMeans
    i, g, X = common.networks()[net]; r = common.saved("new", net, T); old = split_wave(g, X, T, "new", None, common.has_total(g, T))[0]; new, far = r["new"]["st"], r["far"]; y = (rain or opened.rain)(g, T); ids = g.id.values; need = np.r_[old, new]; Q = predictors(ids[need], T + 4); P = np.full((len(g), Q.shape[1]), np.nan); P[need] = Q; rng = np.random.default_rng([common.SEED, i, T, 11]); near = lambda train, t, own=0: train[cKDTree(X[train]).query(X[t], k=NK + own)[1][:, own:]]
    f, res = fit(P, y, old, new, int(rng.integers(2 ** 31))); field = np.full(len(g), np.nan); field[old] = res; some = rng.permutation(old)[:200]; n0 = near(old, some, 1); v = VARIOGRAMS[int(np.argmin([np.mean(((weights(X, some, n0, [q])[0] * field[n0]).sum(1) - field[some]) ** 2) for q in VARIOGRAMS]))]
    N = krige(X, field, new, near(old, new), v); out = dict(net=net, T=T, v=v, old=len(old), new=dict(st=new, forest=np.abs(f - y[new]), kriged=np.abs(f + N.pop("value") - y[new]), **N), far=far, folds={}); L = rng.permutation(old)[:3000]; D = cKDTree(X[old]); reach = np.minimum(max(HIDDEN) + NK, len(old)); all_near = old[D.query(X[L], k=reach)[1][:, 1:]]; out["free"] = dict(st=L, forest=np.abs(field[L]), left_out={})
    for m in HIDDEN:
        if all_near.shape[1] >= m - 1 + NK:
            q = krige(X, field, L, all_near[:, m - 1:m - 1 + NK], v); out["free"]["left_out"][m] = dict(e=np.abs(q.pop("value") - field[L]), **q)
    S = P[old]; S = (S - S.mean(0)) / np.maximum(S.std(0), 1e-9); to = np.linalg.norm(X[near(old, new)[:, 0]] - X[new], axis=1); folds = dict(random=rng.permutation(len(old)) % K, blocks=balanced(block_of(g.lat.values[old], g.lon.values[old]), rng), environment=KMeans(K, n_init=3, random_state=0).fit(S).labels_, matching=matched_folds(X[old], to, rng))
    if far.any():
        folds["matching, remote"] = matched_folds(X[old], to[far], rng)
    for name, fold in folds.items():
        e = dict(st=old, forest=np.full(len(old), np.nan), kriged=np.full(len(old), np.nan), **{k: np.full((len(old), *s), np.nan, np.float32) for k, s in (("d1", ()), ("d8", ()), ("q", ()), ("a", (len(RANGES),)))})
        for k in np.unique(fold):
            h, train = fold == k, old[fold != k]
            if len(train) >= 40:
                p, o = fit(P, y, train, old[h], int(rng.integers(2 ** 31))); z = np.full(len(g), np.nan); z[train] = o; q = krige(X, z, old[h], near(train, old[h]), v); e["forest"][h] = np.abs(p - y[old[h]]); e["kriged"][h] = np.abs(p + q.pop("value") - y[old[h]])
                for c in q:
                    e[c][h] = q[c]
        ok = np.isfinite(e["forest"]); out["folds"][name] = {k: (x[ok].astype(np.float32) if k != "st" else x[ok]) for k, x in e.items()}
    os.makedirs(f"{PLACES}/waves", exist_ok=True); pickle.dump(out, open(path + ".part", "wb")); os.replace(path + ".part", path); return path


def job(a):
    import time
    t = time.time(); wave(*a); return a, time.time() - t


if __name__ == "__main__":
    import pandas as pd
    C = pd.read_csv(f"{ROOT}/results/countries_new.csv").query("tests").country.values; J = [tuple(f[:-4].rsplit("_", 1)) for f in os.listdir(f"{ROOT}/data/waves/new")]; J = sorted([(n, int(T)) for n, T in J if int(T) >= FIRST and n[:2] in C], key=lambda a: (a[1], a[0]))
    if len(sys.argv) > 1:
        J = [a for a in J if f"{a[0]}_{a[1]}" in sys.argv[1:]]
    print(len(J), "waves", flush=True)
    with Pool(2) as pool:
        for k, (a, t) in enumerate(pool.imap_unordered(job, J)):
            print(k + 1, *a, f"{t:.0f} s", flush=True) if k % 10 == 0 or t > 100 or len(J) < 9 else None
