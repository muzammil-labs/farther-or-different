"""EXPLORATORY, 24 December 2026, after a strict reader of draft 13. Does the correction need two variograms, one for the map and one for its uncertainty?
Every map is made again with the second variogram, the one under which the stated uncertainty best follows the errors of old stations when 1 to 20 of them are
hidden. Then the uncertainty behind the ratio is the kriging standard error of the map itself. Two things are compared with the registered map: its real error at
the places of use, and what leave one out promises, as it is and divided by its ratio. No other number is chosen, and no new station has a part in the choice.
python explore/one_variogram.py rain           the main study, three uses of the map
python explore/one_variogram.py samples        maps from 100 stations, rain (the maps of the third trial)
python explore/one_variogram.py warm           maps from 100 stations, temperature (the maps of the fourth trial)
Writes results/one_variogram_rain.csv, results/one_variogram_samples.csv and results/one_variogram_warm.csv"""
import os
import sys
from multiprocessing import Pool
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
ROOT = os.path.abspath(f"{os.path.dirname(os.path.abspath(__file__))}/.."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore", f"{ROOT}/clustered"]
WAYS = ("leave one out", "leave one out, divided")


def own(X, target, nbr, v, y=None):
    """The map's value at each target with the variogram v = (range, nugget share), and its kriging standard error for a sill of 1."""
    from gap import weights
    r, g = v; z, u = np.empty(len(target)), np.empty(len(target))
    for i in range(0, len(target), 2000):
        h = slice(i, i + 2000); w = weights(X, target[h], nbr[h], [v])[0].astype(float); P = X[nbr[h]]; d = np.linalg.norm(P - X[target[h]][:, None], axis=2); D = np.linalg.norm(P[:, :, None] - P[:, None], axis=3)
        a = 2 * (w * np.exp(-d / r)).sum(1) - np.einsum("ni,nij,nj->n", w, np.exp(-D / r), w); u[h] = np.sqrt(np.maximum(1 - (1 - g) * a + g * (w ** 2).sum(1), 1e-9)); z[h] = (w * y[nbr[h]]).sum(1)
    return z, u


def again(w):
    """One wave of the main study with its map made from the second variogram."""
    from common import has_total, networks, saved
    from geometry import NK, split_wave
    from opened import rain
    _, g, X = networks()[w["net"]]; T = w["T"]; y = rain(g, T); old = split_wave(g, X, T, "new", None, has_total(g, T))[0]; new = saved("new", w["net"], T)["new"]; L = w["tests"]["leave 1 out"]; tree = cKDTree(X[old]); A = np.r_[X, w["places"][1]]; at = len(X) + np.arange(len(w["places"][1]))
    q = lambda t, n: (lambda z, u: dict(e=np.abs(z - y[t]) if t[0] < len(X) else None, u=u))(*own(A, t, n, w["v"], y)); assert (new["st"] == w["new"]["st"]).all(); d, i = tree.query(X[L["st"]], k=NK + 1); assert (old[i[:, 0]] == L["st"]).all()
    return dict(w, new=dict(w["new"], **q(new["st"], new["nbr"])), area=dict(w["area"], u=q(at, old[tree.query(w["places"][1], k=NK)[1]])["u"]), tests={"leave 1 out": dict(L, **q(L["st"], old[i[:, 1:]]))})


def rain_uses():
    from three_uses import USES, average, by_country, load, parts, use
    W = load()
    with Pool(2) as pool:
        V = pool.map(again, W, chunksize=2)
    rows = []
    for name in USES:
        change = []
        for w, z in zip(W, V):
            g = use(w, name)
            if g is not None:
                v, m = g[:2]; n = z["new"]; k = v > 0; change.append((w["net"][:2], parts(n["e"], v, n["cell"], m), parts(w["new"]["e"], v, n["cell"], m), int(k.sum()), n["cell"][k]))
        a = average(by_country(change), 0.95, "var2"); rows.append(dict(use=name, map="second variogram", way="error of this map against that of the registered one", **a))
        for label, S in (("registered", W), ("second variogram", V)):
            for way in WAYS:
                items = []
                for w in S:
                    g = use(w, name)
                    if g is not None:
                        v, m, u = g[:3]; n, L = w["new"], w["tests"]["leave 1 out"]; k = v > 0; items.append((w["net"][:2], parts(L["e"] * (u / L["u"].mean() if way == WAYS[1] else 1), L["w"], L["cell"], m), parts(n["e"], v, n["cell"], m), int(k.sum()), n["cell"][k]))
                rows.append(dict(use=name, map=label, way=way, **average(by_country(items), v="var2")))
    R = pd.DataFrame(rows); R.to_csv(f"{ROOT}/results/one_variogram_rain.csv", index=False, float_format="%.5g"); print(R[["use", "map", "way", "countries", "gap", "low", "high", "low90", "high90"]].round(1).to_string(index=False))


def rain_map(X, lat, lon, z, y, s, u, area, rng):
    """One map from 100 rain stations: real error, leave one out and its division, for the registered map and for that with one variogram."""
    import maps
    from forest import krige
    from gap import VARIOGRAMS, weights
    from geometry import NK
    A = X[s]; tree = cKDTree(A); near = s[tree.query(A, k=len(s))[1][:, 1:]]; field = np.full(len(X), np.nan); field[s] = y[s]; use = s[tree.query(X[u], k=NK)[1]]
    v = VARIOGRAMS[int(np.argmin([np.mean(((weights(X, s, near[:, :NK], [q])[0] * field[near[:, :NK]]).sum(1) - field[s]) ** 2) for q in VARIOGRAMS]))]

    def look(target, nbr, true, how):
        q = krige(X, field, target, nbr, how); q["e"] = np.abs(q.pop("value") - true); return q
    w = maps.second({m: look(s, near[:, m - 1:m - 1 + NK], field[s], v) for m in maps.FIT}); out = {}
    for name, how in (("", v), (", one variogram", w)):
        L, U = look(s, near[:, :NK], field[s], how), look(u, use, y[u], how); out["real" + name], out[WAYS[0] + name] = U["e"].mean(), L["e"].mean(); out[WAYS[1] + name] = L["e"].mean() / maps.stated(L, w).mean() * maps.stated(U, w).mean()
    return out


def warm_map(X, lat, lon, z, y, s, u, area, rng):
    """The same for one map from 100 thermometers."""
    import maps
    import warm
    from gap import VARIOGRAMS
    from geometry import NK
    Z = warm.trend.drivers(pd.DataFrame(dict(lat=lat, lon=lon, elev=z))); A, n = X[s], len(s); order = np.argsort(np.linalg.norm(A[:, None] - A[None], axis=2), 1, kind="stable")

    def nearest(m):
        H = np.zeros((n, n), bool); np.put_along_axis(H, order, np.broadcast_to(np.arange(n) < m, (n, n)), 1); return H
    one = nearest(1); v = VARIOGRAMS[int(np.argmin([np.mean(warm.predict(X, Z, s, y, s, one, q)["r"] ** 2) for q in VARIOGRAMS]))]; w = maps.second({m: warm.predict(X, Z, s, y, s, nearest(m), v) for m in maps.FIT}); out = {}
    for name, how in (("", v), (", one variogram", w)):
        L, U = warm.predict(X, Z, s, y, s, one, how), warm.predict(X, Z, s, y, u, None, how); out["real" + name], out[WAYS[0] + name] = U["e"].mean(), L["e"].mean(); out[WAYS[1] + name] = L["e"].mean() / maps.stated(L, w).mean() * maps.stated(U, w).mean()
    return out


def one(job):
    import maps
    what, year, designs = job
    if what == "samples":
        import unread; keep = maps.one_map; maps.one_map = rain_map
        try:
            return maps.one_year(year, unread.rain_of if year in unread.YEARS else maps.rain_of, designs)
        finally:
            maps.one_map = keep
    import warm; keep = maps.one_map, maps.common; maps.one_map, maps.common = warm_map, type("lists", (), dict(networks=staticmethod(warm.networks), SEED=warm.common.SEED))
    try:
        return maps.one_year(year, warm.temperature_of, designs)
    finally:
        maps.one_map, maps.common = keep


def samples(what):
    import compare
    import maps
    if what == "samples":
        import unread; jobs = [(what, y, maps.DESIGNS) for y in unread.YEARS] + [(what, y, maps.OLD) for y in sorted(unread.YEARS + unread.OPEN)]
    else:
        import warm; jobs = [(what, y, d) for y in warm.YEARS for d in (maps.DESIGNS, maps.OLD)]
    with Pool(2) as pool:
        R = pd.DataFrame([r for q in pool.imap(one, jobs) for r in q])
    known = pd.concat([pd.read_csv(f"{ROOT}/clustered/results/{f}.csv") for f in (("unread_maps", "oldest_maps") if what == "samples" else ("warm_maps",))], ignore_index=True); same = all(np.allclose(R[c], known[c], rtol=1e-3) for c in ("real", WAYS[0])); assert len(R) == len(known) and same, "not the maps of the trial"
    rows = []
    for d, q in R.groupby("design", sort=False):
        a = compare.average(q.assign(real=q.real, x=q["real, one variogram"]), "x"); rows.append(dict(design=d, map="second variogram", way="error of this map against that of the registered one", **a))
        for label, tag in (("registered", ""), ("second variogram", ", one variogram")):
            for w in WAYS:
                rows.append(dict(design=d, map=label, way=w, **compare.average(q.assign(real=q["real" + tag]), w + tag)))
    T = pd.DataFrame(rows); T.to_csv(f"{ROOT}/results/one_variogram_{what}.csv", index=False, float_format="%.5g"); print(len(R), "maps, the same as in the trial"); print(T[["design", "map", "way", "countries", "gap", "low90", "high90", "off_for_one_map"]].round(1).to_string(index=False))


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else sys.exit(__doc__); rain_uses() if what == "rain" else samples(what)
