"""EXPLORATORY, written on 24 December 2026 after the opening of the third test. Does the ratio say beforehand which test fits?
Every way of testing a map estimates the mean error at the places of use from the errors at hidden stations. Here each way does the same with the
uncertainty that the map states. That one is known at the hidden stations and at the places of use, so it shows beforehand how far the way is off.
For comparison the same is done with the uncertainty under the variogram of the map itself, and with the distance to the nearest station.
Same maps, draws and settings as in clustered/maps.py. The model with uneven variance is left out, because it does not average errors.
python clustered/foretell.py      Writes clustered/results/foretold_maps.csv (one row for each map) and clustered/results/foretold.csv"""
import os
import sys
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import unread
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import compare
import maps
from forest import krige, matched_folds
from gap import VARIOGRAMS, weights
from geometry import NK
from maps import HIDDEN, block_of, intensity, match_distances, nearest_outside, rake, rising, second, stated
WAYS = ["leave one out", "ten random folds", "200 km blocks", "distance matching", "matched folds", "target weighting", "target weighting, nine ways of hiding", "weighting by sampling intensity", "profile over distance"]


def rehearse(X, lat, lon, z, y, s, u, area, rng):
    """For every way: its promise from the errors, and the same sum from the stated uncertainties, divided by their mean at the places of use."""
    A = X[s]; tree = cKDTree(A); D, J = tree.query(A, k=len(s)); D, near = D[:, 1:], s[J[:, 1:]]; field = np.full(len(X), np.nan); field[s] = y[s]
    v = VARIOGRAMS[int(np.argmin([np.mean(((weights(X, s, near[:, :NK], [q])[0] * field[near[:, :NK]]).sum(1) - field[s]) ** 2) for q in VARIOGRAMS]))]

    def look(target, nbr, true):
        q = krige(X, field, target, nbr, v); q["e"] = np.abs(q.pop("value") - true); return q
    T = {m: look(s, near[:, m - 1:m - 1 + NK], field[s]) for m in HIDDEN}; U = look(u, s[tree.query(X[u], k=NK)[1]], y[u]); w = second(T); L = T[1]; d1 = U["d1"].astype(float); seen = lambda q: {"foretold": stated(q, w), "variogram of the map": stated(q, v), "distance": q["d1"].astype(float)}; goal = {k: x.mean() for k, x in seen(U).items()}; out = dict(real=U["e"].mean())

    def add(way, share, e, h):
        out[way] = share(e); out.update({f"{way}: {k}": share(x) / goal[k] for k, x in h.items()})
    add("leave one out", np.mean, L["e"], seen(L)); fold = rng.permutation(len(s)) % 10; folds = {}
    for name, f in (("ten random folds", fold), ("matched folds", matched_folds(A, d1, rng))):
        e = np.full(len(s), np.nan); h = {k: e.copy() for k in goal}
        for k in np.unique(f):
            tr, te = s[f != k], s[f == k]
            if len(tr) >= NK:
                q = look(te, tr[cKDTree(X[tr]).query(X[te], k=NK)[1]], field[te]); e[f == k] = q["e"]
                for name_, x in seen(q).items():
                    h[name_][f == k] = x
        folds[name] = e, h; add(name, np.nanmean, e, h)
    b = nearest_outside(tree, A, block_of(lat[s], lon[s]), block_of(lat[s], lon[s])); ok = b[:, 0] >= 0
    if ok.sum() >= 20:
        q = look(s[ok], s[b[ok]], field[s][ok]); add("200 km blocks", np.mean, q["e"], seen(q))
    else:
        out.update({k: np.nan for k in ("200 km blocks", *(f"200 km blocks: {k}" for k in goal))})
    cut = match_distances(D, d1, min(D.shape[1] - NK, len(s) // 2)); q = look(s, np.take_along_axis(near, cut[:, None] + np.arange(NK), 1), field[s]); add("distance matching", np.mean, q["e"], seen(q)); g = rake([D[:, 0], z[s]], [d1, z[u]]); add("target weighting", lambda x: g @ x, L["e"], seen(L))
    E, D1 = (np.concatenate([f(t) for t in T.values()]) for f in (lambda t: t["e"], lambda t: t["d1"].astype(float))); H = {k: np.concatenate([seen(t)[k] for t in T.values()]) for k in goal}; g9 = rake([D1, np.tile(z[s], len(T))], [d1, z[u]]); add("target weighting, nine ways of hiding", lambda x: g9 @ x, E, H)
    i = intensity(A, X[u], area)[0]; add("weighting by sampling intensity", lambda x: (x / i).sum() / (1 / i).sum(), *folds["ten random folds"]); add("profile over distance", lambda x: rising(D1, x, d1).mean(), E, H); return out


def one(job):
    year, designs = job; keep = maps.one_map; maps.one_map = rehearse; R = maps.one_year(year, unread.rain_of if year in unread.YEARS else maps.rain_of, designs); maps.one_map = keep; return R


if __name__ == "__main__":
    with Pool(2) as pool:
        R = pd.DataFrame([r for q in pool.imap(one, [(y, maps.DESIGNS) for y in unread.YEARS] + [(y, maps.OLD) for y in sorted(unread.YEARS + unread.OPEN)]) for r in q])
    A = pd.concat([pd.read_csv(f"{HERE}/results/{f}_maps.csv") for f in ("unread", "oldest")], ignore_index=True); assert (R[["net", "year", "design", "draw"]].values == A[["net", "year", "design", "draw"]].values).all() and all(np.allclose(R[w], A[w], rtol=1e-4, equal_nan=True) for w in ["real", *WAYS]) and np.allclose(np.log(R["leave one out: foretold"]), A.foretold, atol=2e-4); print(len(R), "maps, all promises as in the test")
    R.to_csv(f"{HERE}/results/foretold_maps.csv", index=False, float_format="%.6g"); rows = []
    for d in R.design.unique():
        for w in WAYS:
            q = R[R.design == d].dropna(subset=[w]); q = q.assign(left=q[w] / q[w + ": foretold"]); found, left = compare.average(q, w), compare.average(q, "left"); C = q.groupby("country")[[w, "left", "real"]].sum()[q.groupby("country").year.nunique() >= compare.YEARS]; f, g = np.log(C[w] / C.left), np.log(C[w] / C.real)
            rows.append(dict(design=d, way=w, countries=found["countries"], found=found["gap"], low90=found["low90"], high90=found["high90"], verdict=found["verdict"], foretold=100 * np.expm1(f.mean()), left=left["gap"], left_low90=left["low90"], left_high90=left["high90"], left_verdict=left["verdict"], correlation_over_countries=np.corrcoef(f, g)[0, 1]))
    F = pd.DataFrame(rows); F.to_csv(f"{HERE}/results/foretold.csv", index=False, float_format="%.5g"); print(F.round(1).to_string(index=False)); a, b = np.log1p(F.found / 100), np.log1p(F.foretold / 100); print(f"found against foretold over {len(F)} pairs: correlation {np.corrcoef(a, b)[0, 1]:.3f}, typical miss {100 * np.sqrt(((a - b) ** 2).mean()):.1f}, largest {100 * np.abs(a - b).max():.1f} (log points)")
