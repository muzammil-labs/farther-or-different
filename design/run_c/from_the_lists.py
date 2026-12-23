"""What the station lists alone say about a temperature study: how many places, how far apart, how high, how many were already new in the rain
study, and what the ratio foretells for five tests and three uses of a map under 16 variograms. No temperature is read.
python design/run_c/from_the_lists.py      Writes design/run_c/from_the_lists.csv and design/run_c/foretold_from_places.csv"""
import os
import sys
from multiprocessing import Pool
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore"]
from gap import weights
from geometry import NK, WAVES, load_networks, split_wave, xyz
from maptests import REACH, block_of, match_distances, nearest_outside, rake
from targets import gauged_area
META, MOST = f"{ROOT}/data_meta", 600                                                # stations of a kind looked at in each wave
VARIOGRAMS = [(r, g) for r in (150.0, 450.0, 1350.0, 4050.0) for g in (0.01, 0.05, 0.1, 0.3)]; MAP = (450.0, 0.1)
TESTS, USES = ("leave one out", "leave three out", "200 km blocks", "distance matching", "target weighting"), ("opened later", "most remote", "gauged area")


def load_thermometers(folder):
    """Networks of stations with both TMAX and TMIN and a known elevation. A station opens when the later of the two begins."""
    inv = pd.read_fwf(f"{folder}/ghcnd-inventory.txt", colspecs=[(0, 11), (12, 20), (21, 30), (31, 35), (36, 40), (41, 45)], names=["id", "lat", "lon", "el", "first", "last"], keep_default_na=False, dtype={"id": str, "el": str})
    g = inv[inv.el.isin(["TMAX", "TMIN"])].astype({"lat": float, "lon": float, "first": int, "last": int}).groupby("id"); B = pd.DataFrame(dict(lat=g.lat.first(), lon=g.lon.first(), first=g["first"].max(), last=g["last"].min(), n=g.size())); B = B[(B.n == 2) & (B["first"] <= B["last"])].drop(columns="n").reset_index()
    z = pd.read_fwf(f"{folder}/ghcnd-stations.txt", colspecs=[(0, 11), (31, 37)], names=["id", "elev"], dtype={"id": str}).set_index("id").elev.astype(float); B["elev"] = B.id.map(z.where(z > -900)); known = B.elev.notna(); c = B.id.str[:2]; B["net"] = c + np.where(c.isin(["US", "CA"]), B.id.str[2], "")
    return {k: q.reset_index(drop=True) for k, q in B[known].groupby("net")}, int((~known).sum())


NETS, WITHOUT = load_thermometers(META); RAIN = load_networks(META)


def stated(X, at, st, nbr):
    """Uncertainty of the map's weights at places `at` under every variogram, with a sill of 1."""
    A = np.r_[X, at]; i = np.arange(len(at)) + len(X); w = weights(A, i, nbr, [MAP])[0].astype(float); P = X[nbr]; d = np.linalg.norm(P - at[:, None], axis=2); E = np.linalg.norm(P[:, :, None] - P[:, None], axis=3); q = (w ** 2).sum(1)
    return np.stack([np.sqrt(np.maximum(1 - (1 - g) * (2 * (w * np.exp(-d / r)).sum(1) - np.einsum("ni,nij,nj->n", w, np.exp(-E / r), w)) + g * q, 1e-9)) for r, g in VARIOGRAMS])


def one(job):
    net, T = job; g = NETS[net]; X = xyz(g.lat, g.lon); s = split_wave(g, X, T)
    if s is None:
        return None
    old, new = s; rng = np.random.default_rng([9, T, len(g)]); lat, lon, z = g.lat.values, g.lon.values, g.elev.values; tree = cKDTree(X[old]); some = lambda v: v if len(v) <= MOST else rng.choice(v, MOST, replace=False)
    S = some(old); D, j = tree.query(X[S], k=min(len(old), REACH + NK + 1)); D, near = D[:, 1:], old[j[:, 1:]]; dn, i = tree.query(X[new], k=NK); L = gauged_area(g, rng)[:MOST]; dl, il = tree.query(L, k=NK); own = tree.query(X[old], k=2)[0][:, 1]; far = dn[:, 0] > np.quantile(own, 0.9); reach = (dl[:, 0] <= dn[:, 0].max()) & (dl[:, 7] <= dn[:, 7].max())
    un, ua = stated(X, X[new], new, old[i]), stated(X, L, None, old[il]); hidden = lambda n, st=S: stated(X, X[st], st, n); loo = hidden(near[:, :NK]); b = nearest_outside(tree, X[S], block_of(lat[S], lon[S], 200.0), block_of(lat[old], lon[old], 200.0)); ok = b[:, 0] >= 0
    H = {"leave one out": loo.mean(1), "leave three out": hidden(near[:, 2:2 + NK]).mean(1)} | ({"200 km blocks": hidden(old[b[ok]], S[ok]).mean(1)} if ok.any() else {}); out = {}; limit = min(D.shape[1] - NK, len(old) // 2)
    for use, u, d, h in (("opened later", un, dn[:, 0], z[new]), ("most remote", un[:, far], dn[far, 0], z[new][far]), ("gauged area", ua[:, reach], dl[reach, 0], None)):
        if not len(d):
            continue
        cut = match_distances(D, d, limit); w = rake([D[:, 0]] + ([z[S]] if h is not None else []), [d] + ([h] if h is not None else []))
        for t, m in (H | {"distance matching": hidden(np.take_along_axis(near, cut[:, None] + np.arange(NK), 1)).mean(1), "target weighting": loo @ w}).items():
            out[use, t] = np.log(m / u.mean(1))
    rise = lambda st, n: z[st] - z[n[:, :8]].mean(1); r = RAIN.get(net); again = None
    if r is not None and len(r) >= 52:
        q = split_wave(r, xyz(r.lat, r.lon), T); again = int(np.isin(g.id.values[new], r.id.values[q[1]]).sum()) if q is not None else 0
    cells = {f"{int(a // 3)}_{int(o // 3)}" for a, o in zip(lat[new], lon[new])}
    return dict(country=net[:2], net=net, T=T, old=len(old), new=len(new), far=int(far.sum()), cells=cells, km=dn[:, 0], old_km=np.median(own), area_km=np.median(dl[:, 0]), climb=np.abs(rise(new, old[i])), old_climb=np.median(np.abs(rise(S, near))), again=again or 0, out=out)


def main():
    with Pool(2) as p:
        R = [r for r in p.map(one, [(k, T) for k, g in NETS.items() if len(g) >= 52 for T in WAVES], chunksize=4) if r]
    n = np.array([r["new"] for r in R]); C = []
    for c in sorted({r["country"] for r in R}):
        q = [r for r in R if r["country"] == c]; m = np.array([r["new"] for r in q]); km = np.concatenate([r["km"] for r in q]); C.append(dict(country=c, waves=len(q), new=int(m.sum()), cells=len(set().union(*(r["cells"] for r in q))), most_remote=sum(r["far"] for r in q), km_new=np.median(km), km_old=np.average([r["old_km"] for r in q], weights=m), climb_new=np.median(np.concatenate([r["climb"] for r in q])), climb_old=np.average([r["old_climb"] for r in q], weights=m), new_in_rain_study=sum(r["again"] for r in q) / m.sum()))
    C = pd.DataFrame(C).sort_values("new", ascending=False); C.to_csv(f"{HERE}/from_the_lists.csv", index=False, float_format="%.3g"); print(f"{sum(map(len, NETS.values())):,} stations with both, {WITHOUT} more without an elevation; {len(R)} waves, {n.sum():,} new stations, {100 * sum(r['again'] for r in R) / n.sum():.0f}% of them new in the rain study in the same wave"); print(C.round(2).to_string(index=False))
    print(f"median km to the nearest old station: new {np.median(np.concatenate([r['km'] for r in R])):.0f}; averages of wave medians: new {np.average([np.median(r['km']) for r in R], weights=n):.0f}, old {np.average([r['old_km'] for r in R], weights=n):.0f}, gauged area {np.average([r['area_km'] for r in R], weights=n):.0f}")
    keep = C[(C.new >= 20) & (C.cells >= 5)].country; rows = []
    for use in USES:
        for t in TESTS:
            for v, (rg, ng) in enumerate(VARIOGRAMS):
                q = pd.DataFrame([(r["country"], r["far"] if use == "most remote" else r["new"], r["out"][use, t][v]) for r in R if (use, t) in r["out"] and np.isfinite(r["out"][use, t][v])], columns=["c", "m", "x"]); q = q[q.c.isin(keep) & (q.m > 0)]; per = q.groupby("c")[["m", "x"]].apply(lambda a: np.average(a.x, weights=a.m)); per = per[q.groupby("c").m.sum() >= 20]; rows.append(dict(use=use, test=t, range_km=rg, nugget=ng, countries=len(per), foretold=100 * np.expm1(per.mean())))
    T = pd.DataFrame(rows); T.to_csv(f"{HERE}/foretold_from_places.csv", index=False, float_format="%.3g"); print("\nForetold gap in percent, average over countries: lowest, median and highest over 16 variograms"); print(T.groupby(["use", "test"]).foretold.agg(["min", "median", "max"]).round(0).unstack("use").swaplevel(axis=1).sort_index(axis=1).loc[list(TESTS)].to_string()); print("\nWith a range of 1,350 km and a nugget share of 0.05:"); print(T[(T.range_km == 1350) & (T.nugget == 0.05)].pivot(index="test", columns="use", values="foretold").loc[list(TESTS), list(USES)].round(0).to_string())


if __name__ == "__main__":
    main()
