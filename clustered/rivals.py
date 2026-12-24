"""EXPLORATORY, written on 24 December 2026 after a strict reader of the seventh draft. The closest rivals of the correction, on the same maps from 100 stations.
1. The plain error of the model, without any hidden station: the mean kriging standard deviation at the places of use, times the scale of a variogram that is
   fitted to the 100 values by restricted maximum likelihood (REML), the textbook way.
2. The weighted leave one out of Pronzato and Rendas (2024, SIAM/ASA JUQ 12, 1213-1239, doi 10.1137/23M1615917): the best linear prediction of the squared
   error at the places of use from the squared leave-one-out errors, for a Gaussian process. Their method is about squares, so it is judged on root mean squares.
3. Leave one out corrected with the uncertainty under the REML variogram, in place of the second variogram. "Divided" means by the ratio of the mean uncertainties,
   as the paper defines the correction. "Corrected" uses the mean of error over uncertainty, as the rules of the third trial say.
Same maps, draws, places of use and grid of variograms as in the third trial (ranges of 50 to 4,050 km, nugget shares of 0.001 to 0.8).
python clustered/rivals.py      Writes clustered/results/rivals_maps.csv (one row for each map) and clustered/results/rivals.csv"""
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
from gap import VARIOGRAMS, weights
from geometry import NK
from maps import FIT, second, stated
from forest import krige
from three_uses import NUGGETS, RANGES
HALF = np.sqrt(2 / np.pi)                                              # mean absolute error of a normal error with standard deviation 1


def reml(D, z, Z=None):
    """Range, nugget share and sill of the exponential variogram that restricted maximum likelihood gives to the values z at distances D. Z: what the trend
    uses, one row for each station; without it the trend is one level, as in ordinary kriging."""
    Z = np.ones((len(z), 1)) if Z is None else Z; n, p, best = *Z.shape, None
    for r in RANGES:
        E = np.exp(-D / r)
        for g in NUGGETS:
            L = np.linalg.cholesky((1 - g) * E + g * np.eye(n)); a, b = np.linalg.solve(L, Z), np.linalg.solve(L, z); s = a.T @ a; c = a.T @ b; v = (b @ b - c @ np.linalg.solve(s, c)) / (n - p); score = (n - p) * np.log(v) + 2 * np.log(np.diag(L)).sum() + np.linalg.slogdet(s)[1]
            if best is None or score < best[0]:
                best = score, (r, g), v
    return best[1:]


def pronzato_rendas(D, d, W, w, e2, v):
    """Their estimate of the mean squared error at the places of use. D: distances between the stations; d: from the places (rows) to the stations; W: weights of
    leave one out (row i: the prediction of station i); w: weights at the places; e2: squared leave-one-out errors; v: range and nugget share."""
    r, g = v; n = len(D); K = (1 - g) * np.exp(-D / r) + g * np.eye(n); k = (1 - g) * np.exp(-d / r); R = np.eye(n) - W; A = R @ K @ R.T; u = np.diag(A).copy(); S = np.outer(u, u) + 2 * A ** 2
    rho = 1 - 2 * (w * k).sum(1) + ((w @ K) * w).sum(1); t = k - w @ K; b = rho.mean() * u + 2 * ((t @ R.T) ** 2).mean(0); return np.linalg.solve(S, b) @ e2


def rivals(X, lat, lon, z, y, s, u, area, rng):
    A = X[s]; n = len(s); tree = cKDTree(A); dist, J = tree.query(A, k=n); near = s[J[:, 1:]]; field = np.full(len(X), np.nan); field[s] = y[s]; at = np.full(len(X), -1); at[s] = np.arange(n)
    v = VARIOGRAMS[int(np.argmin([np.mean(((weights(X, s, near[:, :NK], [q])[0] * field[near[:, :NK]]).sum(1) - field[s]) ** 2) for q in VARIOGRAMS]))]

    def look(target, nbr, true):
        q = krige(X, field, target, nbr, v); q["e"] = np.abs(q.pop("value") - true); return q
    T = {m: look(s, near[:, m - 1:m - 1 + NK], field[s]) for m in FIT}; L = T[1]; use = s[tree.query(X[u], k=NK)[1]]; U = look(u, use, y[u]); w2 = second(T); D = np.linalg.norm(A[:, None] - A[None], axis=2); fit, sill = reml(D, y[s])
    full = lambda target, nbr: (lambda M: (np.put_along_axis(M, at[nbr], weights(X, target, nbr, [v])[0].astype(float), 1), M)[1])(np.zeros((len(target), n))); W, w = full(s, near[:, :NK]), full(u, use); d = np.linalg.norm(X[u][:, None] - A[None], axis=2); e, out = L["e"], dict(real=U["e"].mean(), real_square=np.sqrt((U["e"] ** 2).mean()))
    out["leave one out"], out["leave one out, squares"] = e.mean(), np.sqrt((e ** 2).mean())
    for name, q in (("", w2), (", REML", fit), (", variogram of the map", v)):
        a, b = stated(L, q), stated(U, q); out["divided" + name], out["divided" + name + ", squares"] = e.mean() / a.mean() * b.mean(), np.sqrt((e ** 2).mean() / (a ** 2).mean() * (b ** 2).mean()); out["corrected" + name] = (e / a).mean() * b.mean(); out["corrected" + name + ", squares"] = np.sqrt((e ** 2 / a ** 2).mean() * (b ** 2).mean()); out["Pronzato and Rendas" + name + ", squares"] = np.sqrt(max(pronzato_rendas(D, d, W, w, e ** 2, q), 0))
    b = stated(U, fit); out["plain error of the model, REML"] = HALF * np.sqrt(sill) * b.mean(); out["plain error of the model, REML, squares"] = np.sqrt(sill * (b ** 2).mean()); return dict(out, reml_range=fit[0], reml_nugget=fit[1], second_range=w2[0], second_nugget=w2[1])


def one(job):
    year, designs = job; keep = maps.one_map; maps.one_map = rivals
    try:
        return maps.one_year(year, unread.rain_of if year in unread.YEARS else maps.rain_of, designs)
    finally:
        maps.one_map = keep


if __name__ == "__main__":
    with Pool(2) as pool:
        R = pd.DataFrame([r for q in pool.imap(one, [(y, maps.DESIGNS) for y in unread.YEARS] + [(y, maps.OLD) for y in sorted(unread.YEARS + unread.OPEN)]) for r in q])
    A = pd.concat([pd.read_csv(f"{HERE}/results/{f}_maps.csv") for f in ("unread", "oldest")], ignore_index=True); assert (R[["net", "year", "design", "draw"]].values == A[["net", "year", "design", "draw"]].values).all() and all(np.allclose(R[a], A[b], rtol=1e-4) for a, b in (("real", "real"), ("leave one out", "leave one out"), ("corrected", "ratio"), ("corrected, variogram of the map", "ratio, variogram of the map"))); print(len(R), "maps, the same as in the test")
    R.to_csv(f"{HERE}/results/rivals_maps.csv", index=False, float_format="%.6g"); rows = []; names = [c for c in R if c.split(",")[0] in ("leave one out", "divided", "corrected", "Pronzato and Rendas", "plain error of the model")]
    for k in R.design.unique():
        q = R[R.design == k]
        for c in names:
            square = c.endswith("squares"); rows.append(dict(design=k, way=c.replace(", squares", ""), judged_on="root mean square" if square else "mean absolute error", failed=int((q[c] <= 0).sum()), **compare.average(q.assign(real=q.real_square if square else q.real)[q[c] > 0], c)))
    F = pd.DataFrame(rows); F.to_csv(f"{HERE}/results/rivals.csv", index=False, float_format="%.5g")
    for j, q in F.groupby("judged_on", sort=False):
        t = q.assign(text=[f"{a:+.1f} ({b:+.0f}, {c:+.0f})" for a, b, c in zip(q.gap, q.low90, q.high90)], miss=[f"{a:.0f} / {b:.0f}" for a, b in zip(q.off_in_a_country, q.off_for_one_map)])
        for what in ("text", "miss"):
            print(f"\n{j}: " + ("gap in percent with 90% interval" if what == "text" else "off in a typical country / for one map")); print(t.pivot(index="way", columns="design", values=what)[list(R.design.unique())].to_string())
    print("maps in which an estimate is not positive:", F.failed.sum())
