"""EXPLORATORY, written after the true errors were opened and after an independent review. The study aims at places where stations opened
later. This adds a second use of a map: the whole gauged area, meaning random points in all 1-degree cells that ever held a gauge of
the network, as far as they are no more isolated than the farthest new station of the wave. For every wave: error, distance to the 1st and 8th gauge used, and what the uncertainty that the map states is made of, at new stations, at random points, and for
every way of hiding stations. The map is always the registered one. For its weights w and an exponential variogram with sill 1, range r
and nugget share g, the stated variance is 1 - (1 - g) a(r) + g q, with q = sum of w^2 and a(r) = 2 w'c - w'Cw for a nugget of zero.
So any variogram can be tried later without another map.
Saves data/explore/targets.pkl.   python explore/targets.py"""
import os
import pickle
import sys
from multiprocessing import Pool
import numpy as np
from scipy.spatial import cKDTree
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore"]
from common import SEED, has_total, networks, saved
from gap import VARIOGRAMS, weights
from geometry import NK, split_wave, xyz
from maptests import REACH, block_of, match_distances, nearest_outside, rake
from opened import rain
LEAVE, BLOCKS, POINTS, RANGES = (1, 2, 3, 4, 6, 8, 12, 20, 40), (25, 50, 100, 200, 400), 1500, (50.0, 150.0, 450.0, 1350.0, 4050.0)


def gauged_area(g, rng):
    """Random points, even over the area of the 1-degree cells that ever held a gauge."""
    c = np.unique(np.floor(np.c_[g.lat, g.lon]), axis=0); p = np.cos(np.radians(c[:, 0] + 0.5)); q = c[rng.choice(len(c), POINTS, p=p / p.sum())] + rng.random((POINTS, 2)); return xyz(q[:, 0], q[:, 1])


def one(job):
    net, T, c = job; i, g, X = networks()[net]; r = saved("new", net, T); y = rain(g, T); rng = np.random.default_rng([SEED, i, T, 7]); old = split_wave(g, X, T, "new", None, has_total(g, T))[0]; new, S = r["new"]["st"], r["tests"]["leave one out"]["st"]; lat, lon, z = g.lat.values, g.lon.values, g.elev.values
    tree = cKDTree(X[old]); k = min(len(old), REACH + NK + 1); D, j = tree.query(X[S], k=k); D, near = D[:, 1:], old[j[:, 1:]]; L = gauged_area(g, rng); A = np.r_[X, L]; at = len(X) + np.arange(POINTS)

    def look(st, nbr, w=None):
        """e: signed error; d1, d8: distance to the 1st and 8th gauge used; a (one column a range) and q: parts of the stated variance."""
        e, d1, d8, q = np.empty((4, len(st)), np.float32); a = np.empty((len(st), len(RANGES)), np.float32)
        for i in range(0, len(st), 2000):
            t, n = st[i:i + 2000], nbr[i:i + 2000]; h = slice(i, i + 2000); w0 = weights(A, t, n, [VARIOGRAMS[c]])[0].astype(float); B = A[n]; d0 = np.linalg.norm(B - A[t][:, None], axis=2); E = np.linalg.norm(B[:, :, None] - B[:, None], axis=3)
            e[h] = (w0 * y[n]).sum(1) - (y[t] if st[0] < len(X) else 0); d1[h], d8[h] = d0[:, 0], d0[:, 7]; q[h] = (w0 ** 2).sum(1)
            for k, r in enumerate(RANGES):
                a[h, k] = 2 * (w0 * np.exp(-d0 / r)).sum(1) - np.einsum("ni,nij,nj->n", w0, np.exp(-E / r), w0)
        return dict(e=e, a=a, q=q, d1=d1, d8=d8, st=st, w=np.ones(len(st)) / len(st) if w is None else w)

    N, P = look(new, r["new"]["nbr"]), look(at, old[tree.query(L, k=NK)[1]]); tests = {f"leave {m} out": look(S, near[:, m - 1:m - 1 + NK]) for m in LEAVE if near.shape[1] >= m - 1 + NK}
    for km in BLOCKS:
        n = nearest_outside(tree, X[S], block_of(lat[S], lon[S], float(km)), block_of(lat[old], lon[old], float(km))); ok = n[:, 0] >= 0
        if ok.any():
            tests[f"{km} km blocks"] = look(S[ok], old[n[ok]])
    reach = (P["d1"] <= N["d1"].max()) & (P["d8"] <= N["d8"].max()); aim, one_out = {}, tests["leave 1 out"]; limit = min(D.shape[1] - NK, len(old) // 2)
    for name, d, h in (("all", N["d1"], z[new]), ("remote", N["d1"][r["far"]], z[new][r["far"]]), ("area", P["d1"][reach], None)):
        if len(d):
            cut = match_distances(D, d.astype(float), limit); w = rake([D[:, 0]] + ([z[S]] if h is not None else []), [d.astype(float)] + ([h] if h is not None else []))
            aim[name] = {"distance matching": look(S, np.take_along_axis(near, cut[:, None] + np.arange(NK), 1)), "target weighting": dict(one_out, w=w)}
    both = np.r_[S, new]; cell = {int(s): f"{int(a // 3)}_{int(b // 3)}" for s, a, b in zip(both, lat[both], lon[both])}
    return dict(net=net, T=T, c=c, new=N, area=P, reach=reach, places=(X[new], L), tests=tests, aim=aim, far=r["far"], matched=r["matched"], cell=cell, old=len(old))


if __name__ == "__main__":
    W = pickle.load(open(f"{ROOT}/data/explore/stations.pkl", "rb"))
    with Pool(2) as pool:
        R = pool.map(one, [(w["net"], w["T"], w["c"]) for w in W], chunksize=1)
    pickle.dump(R, open(f"{ROOT}/data/explore/targets.pkl", "wb")); print(len(R), "waves", round(os.path.getsize(f"{ROOT}/data/explore/targets.pkl") / 1e6), "MB")
    a = {w["net"] + str(w["T"]): w for w in W}; print("largest difference to explore/stations.py, error at new stations:", max(np.abs(np.abs(r["new"]["e"]) - np.abs(a[r["net"] + str(r["T"])]["new"]["e"])).max() for r in R))
