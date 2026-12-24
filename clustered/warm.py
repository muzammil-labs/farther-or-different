"""The fourth trial: does the uncertainty ratio also correct a test for another quantity? Maps of yearly mean temperature from 100 stations.
Samples, places of use, seeds, the nine ways of testing and the second variogram are those of the third trial (clustered/maps.py, clustered/foretell.py). What
differs is the map, which is that of the temperature study: a plane in latitude and longitude and a line on elevation, fitted by least squares to the
stations of the map, and kriging of what is left. For every hidden station the trend is fitted again without the stations that its test hides.
With 100 stations the fitted trend is itself uncertain. Its share belongs to the stated uncertainty, which is, as before, the standard deviation of the
error for the weights that the map really gives to its stations: here those of the kriging and those of the trend together.
The closest rivals (clustered/rivals.py) are worked out beside it: the plain error of the model, and the weights of Pronzato and Rendas.
The rules are in clustered/PREREGISTRATION-G.md.
python clustered/warm.py made-up [N]     everything on made-up temperature at the listed stations, for N worlds. Shows that the code runs and how often the verdicts come out
python clustered/warm.py open            the maps from the temperatures of the 42 years, every promise against the real error, and the verdicts, once"""
import functools
import importlib.util
import os
import sys
import time
from multiprocessing import Pool
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/.."); sys.path[:0] = [f"{ROOT}/src", HERE]
import common
import compare
import maps
from agree import CHOSEN, RIVALS, add
from foretell import WAYS
from gap import VARIOGRAMS, weights
from geometry import NK, xyz
from rivals import HALF, pronzato_rendas, reml
from maps import HIDDEN, intensity, rising, second, stated
from maptests import block_of, match_distances, rake
from forest import matched_folds
from three_uses import RANGES


def borrowed(name):
    """A module of the temperature study. Its folder has files with the same names as src/, so it is loaded by its path. It is put on
    the list of modules, so that the guard compares it with the public one too."""
    spec = importlib.util.spec_from_file_location(f"temperature_{name}", f"{ROOT}/temperature/src/{name}.py"); m = sys.modules[spec.name] = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


trend, thermometers, YEARS, DATA = borrowed("trend"), borrowed("geometry"), tuple(range(1900, 2024, 3)), f"{ROOT}/temperature/data"; FIVE = maps.DESIGNS + maps.OLD


@functools.lru_cache(None)
def networks():
    return {k: (i, g, xyz(g.lat, g.lon)) for i, (k, g) in enumerate(sorted(thermometers.load_networks(f"{ROOT}/data_meta").items()))}


def temperature_of(year):
    """Mean temperature of a year at every station with twelve complete months, in degrees Celsius: old stations from the open file, new ones from the opened one.
    Stations that opened in the year itself have no value there and do not count."""
    O, S = (pd.read_csv(f"{DATA}/{d}/{year}.csv", index_col="id") for d in ("totals", "opened")); y = O["mean"].astype(float).fillna(S["mean"].astype(float)); full = (O.months == 12) & y.notna(); return lambda g: y.reindex(g.id).values, lambda g: full.reindex(g.id, fill_value=False).values


def predict(X, Z, s, y, target, hide, v):
    """The map made from the stations s, at the stations `target`, if it may not use those of its stations that are marked in `hide` (one row for each target;
    None: it may use all). y: the values, looked at in s for the map and in `target` for the error only. v: the variogram of the map."""
    A, n, t = X[s], len(s), len(target); far = np.linalg.norm(X[target][:, None] - A[None], axis=2); open_ = far if hide is None else np.where(hide, np.inf, far); near = np.argsort(open_, 1, kind="stable")[:, :NK]; w = weights(X, target, s[near], [v])[0].astype(float)
    P = trend.products(Z[s], y[s]); left = P.sum(0)[None] if hide is None else P.sum(0) - hide @ P; mean, M = (np.broadcast_to(q, (t, *q.shape[1:])) for q in trend.inverse(left)); r = trend.miss(Z, y, target, s[near], w, trend.slopes(left))
    lack = Z[target][:, 1:] - (w[:, :, None] * Z[s[near]][:, :, 1:]).sum(1); L = np.einsum("ti,tij,tnj->tn", lack, M, Z[s][None, :, 1:] - mean[:, None]); L = L if hide is None else np.where(hide, 0, L); np.put_along_axis(L, near, np.take_along_axis(L, near, 1) + w, 1)       # weight of every station: trend and kriging
    between = np.linalg.norm(A[:, None] - A[None], axis=2); a = np.stack([2 * (L * np.exp(-far / k)).sum(1) - ((L @ np.exp(-between / k)) * L).sum(1) for k in RANGES], 1); return dict(r=r, e=np.abs(r), a=a, q=(L ** 2).sum(1), d1=np.take_along_axis(open_, near[:, :1], 1)[:, 0], weight=L)


def warm_map(X, lat, lon, z, y, s, u, area, rng, Z=None):
    """For the map made from the stations s: the promise of every way, its rehearsal, and the error really found at the places u. Z: what the trend uses."""
    Z = trend.drivers(pd.DataFrame(dict(lat=lat, lon=lon, elev=z))) if Z is None else Z; A, n = X[s], len(s); between = np.linalg.norm(A[:, None] - A[None], axis=2); order = np.argsort(between, 1, kind="stable"); D = np.take_along_axis(between, order, 1)[:, 1:]

    def nearest(m):
        """Hides each station with the ones around it. m: how many in all, one number or one for each station."""
        H = np.zeros((n, n), bool); np.put_along_axis(H, order, np.arange(n)[None] < np.broadcast_to(m, n)[:, None], 1); return H
    look = lambda hide, ok=slice(None): predict(X, Z, s, y, s[ok], hide[ok], v); one = nearest(1); v = VARIOGRAMS[int(np.argmin([np.mean(predict(X, Z, s, y, s, one, q)["r"] ** 2) for q in VARIOGRAMS]))]
    T = {m: look(nearest(m)) for m in HIDDEN}; U = predict(X, Z, s, y, u, None, v); w = second(T); L, d1 = T[1], U["d1"]; seen = lambda q: {"foretold": stated(q, w), "variogram of the map": stated(q, v), "distance": q["d1"]}; goal = {k: x.mean() for k, x in seen(U).items()}; out = dict(real=U["e"].mean())

    def note(way, share, e, h):
        out[way] = share(e); out.update({f"{way}: {k}": share(x) / goal[k] for k, x in h.items()})
    note("leave one out", np.mean, L["e"], seen(L)); D0 = between; fit, sill = reml(D0, y[s], Z[s] if np.ptp(Z[s][:, 1]) > 0 else None); squares = lambda x: np.sqrt((x ** 2).mean()); out.update(real_square=squares(U["e"])); out["leave one out, squares"] = squares(L["e"])
    for name, q in (("", w), (", REML", fit)):
        a, b = stated(L, q), stated(U, q); out["divided" + name], out["divided" + name + ", squares"] = L["e"].mean() / a.mean() * b.mean(), squares(L["e"]) / squares(a) * squares(b); out["corrected" + name] = (L["e"] / a).mean() * b.mean(); out["corrected" + name + ", squares"] = squares(L["e"] / a) * squares(b)
    b = stated(U, fit); out["plain error of the model, REML"] = HALF * np.sqrt(sill) * b.mean(); out["plain error of the model, REML, squares"] = np.sqrt(sill) * squares(b); out["Pronzato and Rendas, squares"] = np.sqrt(max(pronzato_rendas(D0, np.linalg.norm(X[u][:, None] - A[None], axis=2), L["weight"], U["weight"], L["e"] ** 2, w), 0)); fold = rng.permutation(n) % 10; F = {}
    for name, f in (("ten random folds", fold), ("matched folds", matched_folds(A, d1, rng))):
        H = f[:, None] == f[None]; ok = (~H).sum(1) >= NK; q = look(H, ok); e, *h = (np.full(n, np.nan) for _ in range(1 + len(goal))); e[ok] = q["e"]; h = dict(zip(goal, h)); [np.put(h[k], np.where(ok)[0], x) for k, x in seen(q).items()]; F[name] = e, h; note(name, np.nanmean, e, h)
    b = block_of(lat[s], lon[s]); H = b[:, None] == b[None]; ok = (~H).sum(1) >= NK
    if ok.sum() >= 20:
        q = look(H, ok); note("200 km blocks", np.mean, q["e"], seen(q))
    else:
        out.update({k: np.nan for k in ("200 km blocks", *(f"200 km blocks: {k}" for k in goal))})
    q = look(nearest(1 + match_distances(D, d1, min(D.shape[1] - NK, n // 2)))); note("distance matching", np.mean, q["e"], seen(q)); g = rake([D[:, 0], z[s]], [d1, z[u]]); note("target weighting", lambda x: g @ x, L["e"], seen(L))
    E, D1 = (np.concatenate([t[k] for t in T.values()]) for k in ("e", "d1")); V = {k: np.concatenate([seen(t)[k] for t in T.values()]) for k in goal}; g9 = rake([D1, np.tile(z[s], len(T))], [d1, z[u]]); note("target weighting, nine ways of hiding", lambda x: g9 @ x, E, V)
    i = intensity(A, X[u], area)[0]; note("weighting by sampling intensity", lambda x: (x / i).sum() / (1 / i).sum(), *F["ten random folds"]); note("profile over distance", lambda x: rising(D1, x, d1).mean(), E, V); return dict(out, range_km=w[0], nugget=w[1])


def one(job):
    """All maps of one year: the four samples, or the oldest stations. world: None for the real temperatures, or the number of a made-up world."""
    year, designs, world = job; keep = maps.one_map, maps.common; maps.one_map, maps.common = warm_map, type("lists", (), dict(networks=staticmethod(networks), SEED=common.SEED))
    try:
        return maps.one_year(year, temperature_of if world is None else functools.partial(made_up, world=world), designs)
    finally:
        maps.one_map, maps.common = keep


def made_up(year, world):
    """Made-up yearly means at the stations that have a full year: a trend, two random fields and the oddities of single stations. Ranges, sizes and the
    share of the oddities differ from country to country and from world to world."""
    full = temperature_of(year)[1]

    def y(g):
        c = np.random.default_rng([common.SEED, 9, world, *map(ord, g.id.iloc[0][:2])]); rng = np.random.default_rng([common.SEED, 9, world, year, *map(ord, g.id.iloc[0][:3])]); X = xyz(g.lat, g.lon); a, b = c.uniform(60, 250), c.uniform(400, 1500); s1, s2, s0 = c.uniform(0.3, 0.8), c.uniform(0.3, 1.2), c.uniform(0.15, 0.5)
        return 25 - 0.6 * np.abs(g.lat.values) - 6 * np.nan_to_num(g.elev.values) / 1000 + s1 * waves(X, rng, a) + s2 * waves(X, rng, b) + s0 * rng.standard_normal(len(g))
    return y, full


def waves(X, rng, km, m=600):
    """A random field with standard deviation 1 and correlation exp(-d / km): the sum of m random waves."""
    k = rng.normal(size=(m, 3)) / np.sqrt(rng.chisquare(1, (m, 1))) / km; turn = rng.uniform(0, 2 * np.pi, m); return np.sqrt(2 / m) * np.concatenate([np.cos(X[i:i + 2000] @ k.T + turn).sum(1) for i in range(0, len(X), 2000)])


def run(world=None, years=YEARS):
    with Pool(2) as pool:
        return pd.DataFrame([r for q in pool.imap(one, [(t, d, world) for t in years for d in (maps.DESIGNS, maps.OLD)]) for r in q])


SQUARES = ["leave one out, squares", "divided, squares", "divided, REML, squares", "corrected, squares", "corrected, REML, squares", "Pronzato and Rendas, squares", "plain error of the model, REML, squares"]; AIMED = "target weighting, nine ways of hiding, corrected"


def table(R):
    """Every average by sample, those of the predictions and those that are only reported. Root mean squares are judged on root mean squares."""
    ways = [*WAYS, *(w + ", corrected" for w in WAYS), "divided, REML", "corrected", "corrected, REML", "plain error of the model, REML", CHOSEN, *RIVALS.values(), *SQUARES]; return pd.DataFrame([dict(design=d, way=w, **compare.average(R[R.design == d].assign(real=lambda q: q.real_square if w in SQUARES else q.real), w)) for d in FIVE for w in ways])


def one_map_miss(R, way):
    """How far a promise is off for one map (root mean square of its log), each of the five samples counting alike."""
    q = np.log(R[way] / R.real) ** 2; return float(np.sqrt(q.groupby(R.design).mean().loc[list(FIVE)].mean()))


def verdicts(R):
    """Predictions G1 to G3 of PREREGISTRATION-G.md, and the check of the setting."""
    from unread import band, say
    R = add(R); T = table(R); q = T.set_index(["design", "way"]); rows = []; where = dict(random="random samples", moderate="moderate samples", strong="strong samples", half="half of the network empty", oldest="the 100 oldest stations")
    for g, way, name in (("G1", "leave one out, corrected", "leave one out, corrected"), ("G2", AIMED, "target weighting from nine ways of hiding, corrected")):
        for d in FIVE[:3]:
            r = q.loc[(d, way)]; rows.append((g, f"{name}: right within 10%, {where[d]}", {"right within 10%": "holds", "unclear": "unclear"}.get(r.verdict, "fails"), say(r)))
        for d in FIVE[3:]:
            r = q.loc[(d, way)]; rows.append((g, f"{name}: within a factor of 1.2, {where[d]}", band(r), say(r)))
    better = [w for w in WAYS if one_map_miss(R, w + ", corrected") < one_map_miss(R, w)]; eight = [w for w in WAYS if w != "profile over distance"]; k = sum(w in better for w in eight); rows.append(("G3", "corrected by its ratio, each of eight tests is nearer to the truth for one map", "holds" if k == 8 else "fails" if k <= 4 else "unclear", f"{k} of 8" + ("" if k == 8 else "; not for " + ", ".join(w for w in eight if w not in better)) + ("; the error profile too" if len(better) > k else "; not the error profile")))
    for d in ("strong", "half"):
        r = q.loc[(d, "leave one out")]; rows.append(("setting", f"leave one out is too hopeful, {where[d]}", {"too hopeful": "as expected", "unclear": "unclear"}.get(r.verdict, "not as expected"), say(r)))
    return pd.DataFrame(rows, columns=["prediction", "says", "outcome", "found"]), T


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else ""; t = time.time()
    if what == "made-up":
        V = []
        for k in range(int(sys.argv[2]) if len(sys.argv) > 2 else 1):
            v, T = verdicts(run(k)); V.append(v.assign(world=k)); print(f"world {k}, {time.time() - t:.0f} s"); print(v.to_string(index=False), flush=True)
        pd.concat(V).to_csv(f"{HERE}/results/warm_on_made_up_temperature.csv", index=False)
    elif what == "open":
        path = f"{HERE}/results/warm_maps.csv"; assert not os.path.exists(path), "the test has been opened already"; from unread import git, public; public(); f = "clustered/PREREGISTRATION-G.md"; assert git("show", f"origin/main:{f}") == open(f"{ROOT}/{f}").read(), "the rules are not public as they are here"; R = run(); R.to_csv(path, index=False, float_format="%.6g"); v, T = verdicts(R); v.to_csv(f"{HERE}/results/warm_verdicts.csv", index=False); T.to_csv(f"{HERE}/results/warm_gaps.csv", index=False, float_format="%.5g"); print(time.strftime("%Y-%m-%d %H:%M:%S %z"), "| public commit", git("rev-parse", "origin/main").strip()); print(len(R), "maps,", R.country.nunique(), "countries"); print(v.to_string(index=False)); print(T.assign(text=[f"{a:+.0f} ({b:+.0f}, {c:+.0f})" for a, b, c in zip(T.gap, T.low90, T.high90)]).pivot(index="way", columns="design", values="text").loc[T.way.unique(), list(FIVE)].to_string())
    else:
        sys.exit(__doc__)
