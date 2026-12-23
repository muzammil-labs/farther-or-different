"""For every wave: errors, distances to the 1st and 8th station used, and what the uncertainty that the map states is made of, at new stations,
at random points of the gauged area, and for every way of hiding stations. The gauged area means random points in all 1-degree cells that ever
held a thermometer of the network, as far as they are no more isolated than the farthest new station of the wave. For weights w and an
exponential variogram with sill 1, range r and nugget share g, the stated variance is 1 - (1 - g) a(r) + g q, with q = sum of w^2 and
a(r) = 2 w'c - w'Cw for a nugget of zero. So any variogram can be tried later without another map.

Works before the opening, when errors at new stations come out as missing, and after it.

Every error is a fixed weighted sum of readings. The kriged part uses the 16 neighbours, and the trend is fitted without the hidden stations:
its slopes are M times the sum of (drivers - their mean) x reading over the old stations that are left. So for all places of one kind there is a
sparse matrix K and a thin matrix U with   errors = K y + U (Z'y over all old stations).   They depend on places only and serve one real year or
hundreds of made-up ones.
python temperature/explore/targets.py            before the opening: data/explore/before.pkl
python temperature/explore/targets.py --opened   after the opening:  data/explore/targets.pkl"""
import os
import pickle
import sys
from multiprocessing import Pool
import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore"]
from common import SEED, networks, saved, temperature_of_old, waves_of
from gap import VARIOGRAMS, weights
from geometry import NK, xyz
from maptests import REACH, block_of, match_distances, nearest_outside, rake
from opened import temperature
from trend import chosen, drivers, inverse, of_nearest, products, slopes
LEAVE, BLOCKS, POINTS, RANGES = (1, 2, 3, 4, 6, 8, 12, 20, 40), (25, 50, 100, 200, 400), 1500, (50.0, 150.0, 450.0, 1350.0, 4050.0)


def gauged_area(g, rng):
    """Random points, even over the area of the 1-degree cells that ever held a gauge."""
    c = np.unique(np.floor(np.c_[g.lat, g.lon]), axis=0); p = np.cos(np.radians(c[:, 0] + 0.5)); q = c[rng.choice(len(c), POINTS, p=p / p.sum())] + rng.random((POINTS, 2)); return xyz(q[:, 0], q[:, 1])


def map_variogram(r, y, X, g):
    """Number of the map's variogram, as trend.errors chooses it."""
    old, one = r["old"], r["tests"]["leave one out"]; Z = drivers(g); P = products(Z, np.where(np.isin(np.arange(len(g)), old), y, 0.0)); return chosen(Z, y, X, one, slopes(P[old].sum(0) - of_nearest(P, X, old, cKDTree(X[old]), one["st"], 1)))


def nearest_hidden(near, m, size):
    """One row a place, ones at the first m stations of `near`. m: one number, or one for each place."""
    m = np.broadcast_to(m, len(near)); row = np.repeat(np.arange(len(near)), m); return sparse.csr_matrix((np.ones(len(row)), (row, near[np.arange(near.shape[1])[None] < m[:, None]])), shape=(len(near), size))


def block_hidden(old, block, st, size):
    """One row a place, ones at the old stations in its own block."""
    order = old[np.argsort(block[old], kind="stable")]; b = block[order]; lo, hi = np.searchsorted(b, block[st], "left"), np.searchsorted(b, block[st], "right"); n = hi - lo; row = np.repeat(np.arange(len(st)), n)
    return sparse.csr_matrix((np.ones(len(row)), (row, order[np.arange(len(row)) - np.repeat(np.cumsum(n) - n, n) + np.repeat(lo, n)])), shape=(len(st), size))


def fixed(Z, old, st, nbr, w, hidden):
    """K and U for the places `st`, with weights w on the neighbours nbr. hidden: which old stations the trend must not see, for each place."""
    P = products(Z, np.zeros(len(Z)))[:, :10]; mean, M = inverse(P[old].sum(0) - hidden @ P); n, h = np.arange(len(st)), hidden.tocoo(); d = (w[:, :, None] * Z[nbr][:, :, 1:]).sum(1) - Z[st, 1:]; s = np.einsum("nij,nj->ni", M, d); m = (mean * s).sum(1)
    K = sparse.csr_matrix((np.r_[w.ravel(), -np.ones(len(st)), (Z[h.col, 1:] * s[h.row]).sum(1) - m[h.row]], (np.r_[np.repeat(n, NK), n, h.row], np.r_[nbr.ravel(), st, h.col])), shape=(len(st), len(Z))); return K, np.c_[m, -s]


def places(net, T, r, c):
    """Everything about one wave that does not depend on readings. r: its stations, from prepare_wave. c: number of the map's variogram."""
    i, g, X = networks()[net]; rng = np.random.default_rng([SEED, i, T, 7]); old, new, S = r["old"], r["new"]["st"], r["tests"]["leave one out"]["st"]; lat, lon, z = g.lat.values, g.lon.values, g.elev.values; Z = drivers(g)
    tree = cKDTree(X[old]); k = min(len(old), REACH + NK + 1); D, j = tree.query(X[S], k=k); every = old[j]; D, near = D[:, 1:], every[:, 1:]; L = gauged_area(g, rng); A = np.r_[X, L]; at = len(X) + np.arange(POINTS); none = lambda n: sparse.csr_matrix((n, len(X)))

    def look(st, nbr, hidden=None, w=None):
        """d1, d8: distance to the 1st and 8th station used; a (one column a range) and q: parts of the stated variance; K and U: see above."""
        d1, d8, q = np.empty((3, len(st)), np.float32); a = np.empty((len(st), len(RANGES)), np.float32); W = np.empty((len(st), NK))
        for i in range(0, len(st), 2000):
            t, n = st[i:i + 2000], nbr[i:i + 2000]; h = slice(i, i + 2000); w0 = W[h] = weights(A, t, n, [VARIOGRAMS[c]])[0].astype(float); B = A[n]; d0 = np.linalg.norm(B - A[t][:, None], axis=2); E = np.linalg.norm(B[:, :, None] - B[:, None], axis=3)
            d1[h], d8[h] = d0[:, 0], d0[:, 7]; q[h] = (w0 ** 2).sum(1)
            for k, r in enumerate(RANGES):
                a[h, k] = 2 * (w0 * np.exp(-d0 / r)).sum(1) - np.einsum("ni,nij,nj->n", w0, np.exp(-E / r), w0)
        K, U = fixed(Z, old, st, nbr, W, hidden) if hidden is not None else (None, None); return dict(K=K, U=U, a=a, q=q, d1=d1, d8=d8, st=st, w=np.ones(len(st)) / len(st) if w is None else w)

    N, P = look(new, r["new"]["nbr"], none(len(new))), look(at, old[tree.query(L, k=NK)[1]]); tests = {f"leave {m} out": look(S, near[:, m - 1:m - 1 + NK], nearest_hidden(every, m, len(X))) for m in LEAVE if near.shape[1] >= m - 1 + NK}
    for km in BLOCKS:
        b = block_of(lat, lon, float(km)); n = nearest_outside(tree, X[S], b[S], b[old]); ok = n[:, 0] >= 0
        if ok.any():
            tests[f"{km} km blocks"] = look(S[ok], old[n[ok]], block_hidden(old, b, S[ok], len(X)))
    reach = (P["d1"] <= N["d1"].max()) & (P["d8"] <= N["d8"].max()); aim, one_out = {}, tests["leave 1 out"]; limit = min(D.shape[1] - NK, len(old) // 2)
    for name, d, h in (("all", N["d1"], z[new]), ("remote", N["d1"][r["far"]], z[new][r["far"]]), ("area", P["d1"][reach], None)):
        if len(d):
            cut = match_distances(D, d.astype(float), limit); w = rake([D[:, 0]] + ([z[S]] if h is not None else []), [d.astype(float)] + ([h] if h is not None else []))
            aim[name] = {"distance matching": look(S, np.take_along_axis(near, cut[:, None] + np.arange(NK), 1), nearest_hidden(every, cut + 1, len(X))), "target weighting": dict(one_out, w=w)}
    both = np.r_[S, new]; cell = {int(s): f"{int(a // 3)}_{int(b // 3)}" for s, a, b in zip(both, lat[both], lon[both])}
    return dict(net=net, T=T, c=c, new=N, area=P, reach=reach, places=(X[new], L), tests=tests, aim=aim, far=r["far"], matched=r["matched"], cell=cell, old=len(old))


def kinds(w):
    """Every set of places of a wave at which errors are known or will be."""
    return [w["new"], *w["tests"].values(), *(q for a in w["aim"].values() for q in a.values())]


def one(job):
    net, T, after = job; _, g, X = networks()[net]; r = saved("new", net, T); y = temperature(g, T) if after else temperature_of_old(g, T); w = places(net, T, r, map_variogram(r, y, X, g)); old = r["old"]; t = drivers(g)[old].T @ y[old]
    for q in kinds(w):
        if q["K"] is not None:
            q["e"] = (q["K"] @ y + q["U"] @ t).astype(np.float32); q["K"] = q["U"] = None
    for a in w["aim"].values():                                                 # target weighting shares the errors of leave one out
        a["target weighting"]["e"] = w["tests"]["leave 1 out"]["e"]; a["target weighting"]["K"] = a["target weighting"]["U"] = None
    w["area"]["e"] = np.full(POINTS, np.nan, np.float32); assert all(np.isfinite(q["e"]).all() for q in kinds(w)[1:]) and (np.isfinite(w["new"]["e"]) if after else np.isnan(w["new"]["e"])).all(); return w


if __name__ == "__main__":
    after = "--opened" in sys.argv[1:]; path = f"{ROOT}/data/explore/{'targets' if after else 'before'}.pkl"; os.makedirs(os.path.dirname(path), exist_ok=True)
    with Pool(2) as pool:
        R = pool.map(one, [(n, T, after) for n, T in waves_of("new")], chunksize=1)
    pickle.dump(R, open(path, "wb")); print(len(R), "waves", round(os.path.getsize(path) / 1e6), "MB")
