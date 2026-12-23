"""EXPLORATORY, written after the true errors were opened. For every wave of the main analysis: the error at each new and each hidden
station, how far its nearest used gauge is, and how uncertain the map itself says it is, for many settings of each test.
Saves data/explore/stations.pkl.   python explore/stations.py"""
import os
import pickle
import sys
from multiprocessing import Pool
import numpy as np
from scipy.spatial import cKDTree
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, f"{ROOT}/src")
from common import has_total, networks, saved, waves_of
from gap import VARIOGRAMS, bundle, weights
from geometry import NK, split_wave
from maptests import block_of, nearest_outside
from opened import rain

LEAVE, BLOCKS = (1, 2, 3, 4, 6, 8, 12, 20, 40), (50, 100, 200, 400)


def look(X, y, st, nbr, c):
    """Signed error, distance to the nearest used gauge, and the kriging standard deviation (sill = 1)."""
    r, g = VARIOGRAMS[c]; e, s = np.empty(len(st)), np.empty(len(st))
    for a in range(0, len(st), 4000):
        q, n = st[a:a + 4000], nbr[a:a + 4000]; P = X[n]; w = weights(X, q, n, [VARIOGRAMS[c]])[0].astype(float); d0 = np.linalg.norm(P - X[q][:, None], axis=2)
        C = (1 - g) * np.exp(-np.linalg.norm(P[:, :, None] - P[:, None], axis=3) / r) + g * np.eye(NK); c0 = (1 - g) * np.exp(-d0 / r)
        e[a:a + 4000] = (w * y[n]).sum(1) - y[q]; s[a:a + 4000] = np.sqrt(np.maximum(1 - 2 * (w * c0).sum(1) + np.einsum("ni,nij,nj->n", w, C, w), 1e-9))
    return dict(e=e.astype(np.float32), d=np.linalg.norm(X[nbr[:, 0]] - X[st], axis=1).astype(np.float32), s=s.astype(np.float32))


def one(job):
    net, T = job; _, g, X = networks()[net]; r = saved("new", net, T); y = rain(g, T); old = split_wave(g, X, T, "new", None, has_total(g, T))[0]; t = r["tests"]; L = t["leave one out"]; S = L["st"]
    mse = [np.mean(((weights(X, S[:200], L["nbr"][:200], [v])[0] * y[L["nbr"][:200]]).sum(1) - y[S[:200]]) ** 2) for v in VARIOGRAMS]; c = int(np.argmin(mse))
    tree = cKDTree(X[old]); near = old[tree.query(X[S], k=min(len(old), max(LEAVE) + NK))[1]][:, 1:]; lat, lon = g.lat.values, g.lon.values; out = {}
    for m in LEAVE:
        if near.shape[1] >= m - 1 + NK:
            out[f"leave {m} out"] = dict(look(X, y, S, near[:, m - 1:m - 1 + NK], c), w=np.ones(len(S)) / len(S), st=S)
    for km in BLOCKS:
        n = nearest_outside(tree, X[S], block_of(lat[S], lon[S], km), block_of(lat[old], lon[old], km)); ok = n[:, 0] >= 0
        if ok.any():
            out[f"{km} km blocks"] = dict(look(X, y, S[ok], old[n[ok]], c), w=np.ones(ok.sum()) / ok.sum(), st=S[ok])
    q = t["distance matching"]; out["distance matching"] = dict(look(X, y, q["st"], q["nbr"], c), w=q["w"], st=q["st"]); out["target weighting"] = dict(out["leave 1 out"], w=t["target weighting"]["w"])
    new = dict(look(X, y, r["new"]["st"], r["new"]["nbr"], c), st=r["new"]["st"]); twins = {k: dict(look(X, y, r[k]["st"], r[k]["nbr"], c), ix=r[k]["ix"], st=r[k]["st"]) if r[k] else None for k in ("remote", "hidden")}
    cell = {int(s): v for q in [L, r["new"], r["remote"], r["hidden"]] if q for s, v in zip(q["st"], q["cell"])}
    return dict(net=net, T=T, c=c, new=new, tests=out, twins=twins, matched=r["matched"], far=r["far"], cell=cell)


if __name__ == "__main__":
    os.makedirs(f"{ROOT}/data/explore", exist_ok=True)
    with Pool(2) as pool:
        W = pool.map(one, waves_of("new"), chunksize=1)
    pickle.dump(W, open(f"{ROOT}/data/explore/stations.pkl", "wb")); print(len(W), "waves", round(os.path.getsize(f"{ROOT}/data/explore/stations.pkl") / 1e6), "MB")
