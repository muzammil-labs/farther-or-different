"""Rehearsal: how often would each prediction hold, fail or stay unclear? Made-up temperature on the real station places. No reading is opened.
It settles two things before any temperature is read: which measures can give an answer at all, and how wide their bands must be.

Measures  C1, C2, C3   those of verdicts.py, with all waves taken together
          by country   the measures of an earlier draft, averaged over countries: the power, the foretold gap of five tests in two uses, look-alikes

Fields  A  exponential, range between 100 and 1,000 km
        C  smoother (Matern, 3/2), so the map's family of variograms is wrong
        D  as A, but the effect of height differs across a network
Truths  true     new places have the error of old ones that are equally isolated, and errors grow as the ratio says
        harder   errors at new places are 15% larger (world B): the level is wrong
        useless  errors at new places do not depend on the stated uncertainty (world E): the ratio is of no use
        half     errors grow only half as strongly, with the ratio to the power 0.5 (world F)
Countries differ as they did on rain: their level by 7%, and the power by 0.22 (spread between countries of the gaps, and of the powers, found there).

Every error is a fixed weighted sum of readings (explore/targets.py). So each wave is worked out once and serves all its worlds, and then the
verdicts are drawn world by world with the functions of the real run. As many station-years are dropped at random as had no full year of rain:
new stations keep 56%, old ones 75%. Four such draws share the worlds.
python temperature/rehearse.py waves    about 7 minutes, can be restarted; saves data/rehearsal/
python temperature/rehearse.py judge    about 10 minutes; writes design/run_c/rehearsal.csv and rehearsal_worlds.csv.gz
python temperature/rehearse.py readings how often each reading of section 7 comes out in these worlds; writes design/run_c/rehearsal_readings.csv"""
import functools
import os
import pickle
import sys
import time
from multiprocessing import Pool
import numpy as np
import pandas as pd
from scipy import sparse, stats as st
from scipy.spatial import cKDTree
ROOT = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [ROOT, f"{ROOT}/src", f"{ROOT}/explore"]
from common import SEED, networks
from gap import CELLS, LEAST, LEVEL_PAIRS, PAIRS, VARIOGRAMS, overall, prepare_wave, ratio, weights
from geometry import WAVES
from maptests import rake
from opened import made_up
from targets import fixed, map_variogram, nearest_hidden, places
from three_uses import HIDDEN, NUGGETS, RANGES, by_country, stated, two_way
from trend import drivers
from foretold import FIVE
from variograms import growth, one_slope
from verdicts import BANDS, VALUE, cases, reading, verdict
TWO, FOLDER, DRAWS, MAP, KEEP_OLD, KEEP_NEW, LEVEL_SPREAD, POWER_SPREAD = ("all", "area"), f"{ROOT}/data/rehearsal", 4, VARIOGRAMS.index((450.0, 0.1)), 0.75, 0.56, 0.07, 0.22
WORLDS = [(w, k) for w, n in (("A", 200), ("C", 50), ("D", 50)) for k in range(n)]
TRUTHS = {"true": (1.0, 1.0), "harder": (1.0, 1.15), "useless": (0.0, 1.0), "half": (0.5, 1.0)}      # power of the ratio, factor for all new places
GAPS, SHARES = [np.log(1 + p / 100) for p in (10, 12.5, 15, 20)], [0.3, 0.4, 0.5, 0.6, 0.75]
CHOICES = {"C1": SHARES, "C2": SHARES, "C3": GAPS, "by country: power": SHARES, "by country: five tests, two uses": GAPS, "by country: look-alikes": GAPS}      # bands to choose from, smallest first
CANDIDATES = [(r, g) for r in RANGES for g in NUGGETS]
of_draw = lambda d: [w for w in WORLDS if w[1] % DRAWS == d]


def full_years(net, T, draw):
    """Stations that have a full year in T + 4 in this draw. Same rule as design/run_c/look_alikes.py."""
    i, g, _ = networks()[net]; rng = np.random.default_rng([5, draw + 1, i, T]); return (g["last"].values >= T + 4) & (rng.random(len(g)) < np.where(g["first"].values <= T, KEEP_OLD, KEEP_NEW))


@functools.lru_cache(1)
def fields(net, worlds):
    return np.stack([made_up(net, k, w) for w, k in worlds], 1)


def by_cell(E, w, cell):
    """Sums of w x error by cell for every world, sums of w, and the cells."""
    names, ix = np.unique(cell, return_inverse=True); return sparse.csr_matrix((w, (ix, np.arange(len(w)))), shape=(len(names), len(w))) @ E, np.bincount(ix, w), names


def wave(net, T, valid, worlds, real_map=False):
    """What the verdicts need from one wave, for all its worlds at once. real_map: choose the map's variogram as the real run does (one world)."""
    i, g, X = networks()[net]; r = prepare_wave(g, X, T, np.random.default_rng([SEED, i, T]), "new", valid=valid, cap_test=3000, lean=True)
    if r is None:
        return None
    Y = fields(net, worlds); w = places(net, T, r, map_variogram(r, Y[:, 0], X, g) if real_map else MAP); old, Z = r["old"], drivers(g); t = Z[old].T @ Y[old]; E = lambda q: np.abs(q["K"] @ Y + q["U"] @ t); n, L, reach = w["new"], w["tests"]["leave 1 out"], w["reach"]; k = len(n["st"]); cell = lambda q: np.array([w["cell"][int(s)] for s in q["st"]])
    # the variogram of the stated uncertainty: best log score on old stations, for every world, as chosen_on_old_stations() has it
    H = [w["tests"][a] for a in HIDDEN if a in w["tests"]]; e = {id(q): E(q) for q in H}; U = np.stack([np.concatenate([stated(q, v) for q in H]) for v in CANDIDATES]); pick = (np.log((1 / U) @ np.concatenate([e[id(q)] for q in H]) / U.shape[1]) + np.log(U).mean(1)[:, None]).argmin(0); one = e[id(L)]
    use = {"all": np.full(k, 1 / k)} | ({"area": rake([n[c].astype(float) for c in ("d1", "d8")], [w["area"][c][reach].astype(float) for c in ("d1", "d8")], 5 if k >= 50 else 3)} if reach.any() else {})
    out = dict(country=net[:2], net=net, T=T, new=k, e=E(n).astype(np.float32), u=np.empty((k, len(worlds)), np.float32), cell=cell(n), base=one.mean(0), hidden=np.empty(len(worlds)), pick=pick, use=use, promise={}, rule={}, far=w["far"], matched=w["matched"]); tests = {}
    for a in use:
        for name in FIVE:
            q = w["aim"][a][name] if name in w["aim"][a] else w["tests"].get(name)
            if q is not None and np.isfinite(q["w"]).all():
                tests[a, name] = q; out["promise"][a, name] = by_cell(one if name == "target weighting" else e[id(q)] if id(q) in e else E(q), q["w"], cell(q)); out["rule"][a, name] = np.empty(len(worlds))
    for p in np.unique(pick):
        at = np.where(pick == p)[0]; s = lambda q: stated(q, CANDIDATES[p]); to = {"all": s(n)} | ({"area": s(w["area"])[reach]} if reach.any() else {}); out["u"][:, at] = to["all"][:, None]; out["hidden"][at] = s(L).mean()
        for (a, name), q in tests.items():
            out["rule"][a, name][at] = np.log(q["w"] @ s(q) / to[a].mean())
    out["twins"] = None                                                         # look-alikes
    if r["matched"].any():
        oldest = cKDTree(X[old]); out["twins"] = {}
        for a in ("remote", "hidden"):
            q = r[a]; h = nearest_hidden(old[oldest.query(X[q["st"]], k=range(1, int(q["m"].max()) + 1))[1]], q["m"], len(X)); W = weights(X, q["st"], q["nbr"], [VARIOGRAMS[w["c"]]])[0].astype(float); K, B = fixed(Z, old, q["st"], q["nbr"], W, h)
            out["twins"][a] = by_cell(np.abs(K @ Y + B @ t), np.bincount(q["ix"].ravel(), minlength=len(q["st"])) / q["ix"].shape[1], q["cell"])
    return out


def job(a):
    draw, net, T = a; path = f"{FOLDER}/{draw}_{net}_{T}.pkl"
    if not os.path.exists(path):
        w = wave(net, T, full_years(net, T, draw), tuple(of_draw(draw))); pickle.dump(w, open(path + ".part", "wb")); os.replace(path + ".part", path)


def that_count(W):
    """Waves of the countries that count, as load() in three_uses.py takes them."""
    D = pd.concat([pd.DataFrame(dict(c=w["country"], cell=w["cell"])) for w in W]).groupby("c").cell.agg(["size", "nunique"]); ok = set(D.index[(D["size"] >= LEAST) & (D["nunique"] >= CELLS)]); return [w for w in W if w["country"] in ok]


def errors_in(W, j, power, factor):
    """Errors at the new stations of world j, if real errors grow with the ratio to the given power (by country) and are `factor` (by country) times
    larger at new places."""
    return [w["e"][:, j].astype(float) * (w["u"][:, j].astype(float) / w["hidden"][j]) ** (power[w["country"]] - 1) * factor[w["country"]] for w in W]


def world(W, j, power, factor):
    """What verdicts.of_waves() gives in the real run."""
    E = errors_in(W, j, power, factor); found = []
    for remote in (True, False):
        P, up, down, stations = [], 0.0, 0.0, 0
        for w, e in zip(W, E):
            f = w["far"] if remote else np.ones(w["new"], bool); m = int(f.sum())
            if m:
                p, share, names = w["promise"]["all", "leave 1 out"]; P.append((m * p[:, j], names, e[f], w["cell"][f], share, np.full(m, 1 / m))); stations += m; up += m * w["base"][j]; down += m * w["base"][j] * w["u"][f, j].mean() / w["hidden"][j]
        g, _, v = two_way(P); found.append(dict(gap=g, var=v, foretold=np.log(up / down), stations=stations))
    D = pd.concat([pd.DataFrame(dict(c=w["country"], wave=f"{w['net']}{w['T']}", cell=w["cell"], e=e, base=w["base"][j], x=np.log(w["u"][:, j].astype(float) / w["hidden"][j]))) for w, e in zip(W, E)], ignore_index=True); return cases((*one_slope(D), len(D)), *found), D, E


def word_by_country(value, band, found):
    """The same rule for averages over countries: all intervals inside the band, or one estimate outside with a wide interval that excludes the value."""
    return "no verdict" if any(c["countries"] < 6 for c in found) else "holds" if all(value - band < c["low90"] and c["high90"] < value + band for c in found) else "fails" if any(abs(c["value"] - value) > band and not c["low"] <= value <= c["high"] for c in found) else "unclear"


def by_countries(W, j, D, E):
    """The measures of an earlier draft: one number a country, then the average over countries with its t interval."""
    def interval(y, v, level):
        if len(y) < 2:
            return dict(countries=len(y))
        mu, se, _, k = overall(np.asarray(y, float), np.asarray(v, float)); a, b = (st.t.ppf((1 + q) / 2, k - 1) * se for q in (0.9, level)); return dict(countries=k, value=mu, low90=mu - a, high90=mu + a, low=mu - b, high=mu + b)
    enough = lambda q: q[(q.n >= LEAST) & (q.cells >= CELLS)]; rows = growth(D)[1]; out = {"by country: power": [interval([b[1] for b, _ in rows], [v[1] for _, v in rows], 0.975)], "by country: five tests, two uses": [], "by country: look-alikes": []}; pairs = []
    for a in TWO:
        for name in FIVE:
            items, I = [], {}
            for w, e in zip(W, E):
                if (a, name) in w["promise"]:
                    p, share, names = w["promise"][a, name]; v = w["use"][a]; items.append((w["country"], (w["new"] * p[:, j], names, share), (w["new"] * v * e, w["cell"], v), int((v > 0).sum()), w["cell"][v > 0])); I.setdefault(w["country"], []).append((w["new"], w["rule"][a, name][j]))
            q = by_country(items); q["gap"] -= [np.average([r for _, r in I[c]], weights=[m for m, _ in I[c]]) for c in q.country]; q = enough(q); out["by country: five tests, two uses"].append(interval(q.gap, q.var2, 0.995))
    for c in sorted({w["country"] for w in W}):
        T = [(w, e) for w, e in zip(W, E) if w["country"] == c and w["twins"]]
        if T:
            n = sum(int(w["matched"].sum()) for w, _ in T); p = {"new": (np.concatenate([e[w["matched"]] for w, e in T]), np.ones(n), np.concatenate([w["cell"][w["matched"]] for w, _ in T]))} | {a: tuple(np.concatenate([w["twins"][a][q][:, j] if q == 0 else w["twins"][a][q] for w, _ in T]) for q in range(3)) for a in ("remote", "hidden")}
            p = {a: (e, s * e.sum() / n, cells) for a, (e, s, cells) in p.items()}; pairs += [dict(country=c, name=k, gap=g, var=v, n=n, cells=len(np.unique(p["new"][2]))) for k, (a, b) in PAIRS.items() for g, v in [ratio(p[a], p[b])]]
    out["by country: look-alikes"] = [interval(q.gap, q["var"], LEVEL_PAIRS) for _, q in enough(pd.DataFrame(pairs)).groupby("name")]; return out


def judge_part(part):
    draw, half = part; W = that_count([w for f in sorted(os.listdir(FOLDER)) if f.startswith(f"{draw}_") and f.endswith(".pkl") for w in [pickle.load(open(f"{FOLDER}/{f}", "rb"))] if w]); res = []; countries = sorted({w["country"] for w in W})
    for j, (field, number) in enumerate(of_draw(draw)):
        if j % 2 != half:
            continue
        rng = np.random.default_rng([78, "ACD".index(field), number]); a, b = rng.normal(size=(2, len(countries)))
        for spread in (1, 0):
            for truth, (power, factor) in TRUTHS.items():
                if field != "A" and truth != "true" or truth == "half" and not spread:
                    continue
                key = dict(field=field, number=number, draw=draw, countries_differ=bool(spread), truth=truth); N, D, E = world(W, j, {c: power + spread * POWER_SPREAD * z for c, z in zip(countries, b)}, {c: factor * np.exp(spread * LEVEL_SPREAD * z) for c, z in zip(countries, a)})
                res += [dict(key, measure=name, band=i, verdict=verdict(name, c, d), value=c["value"], low90=c["low90"], high90=c["high90"]) for name, c in N.items() for i, d in enumerate(CHOICES[name])]
                if spread:
                    res += [dict(key, measure=name, band=i, verdict=word_by_country(1 if name.endswith("power") else 0, d, found)) for name, found in by_countries(W, j, D, E).items() for i, d in enumerate(CHOICES[name])]
    return pd.DataFrame(res)


def readings():
    """Percent of the worlds, countries as different as on rain, in which each reading of the pre-registration comes out."""
    D = pd.read_csv(f"{ROOT}/../design/run_c/rehearsal_worlds.csv.gz", dtype=dict(band=str)); D = D[D.countries_differ]; band = {n: f"{100 * np.expm1(b):.3g}%" if n == "C3" else f"{b:g}" for n, b in BANDS.items()}
    V = pd.concat([D[(D.measure == n) & (D.band == b)].set_index(["field", "truth", "number"]).verdict.rename(n) for n, b in band.items()], axis=1); assert V.notna().all().all() and V.index.is_unique
    V["reading"] = [reading(*v) for v in V[["C1", "C2", "C3"]].values]; R = V.groupby(["field", "truth"], sort=False).reading.value_counts(normalize=True).mul(100).unstack(fill_value=0)[["carries over", "supported", "does not carry over", "no answer"]]; R.insert(0, "worlds", V.groupby(["field", "truth"], sort=False).size()); return R.round(1)


def main():
    t0 = time.time(); os.makedirs(FOLDER, exist_ok=True)
    if "waves" in sys.argv[1:]:
        jobs = [(d, n, T) for d in range(DRAWS) for n, (_, g, _) in networks().items() if len(g) >= 52 for T in WAVES]
        with Pool(2) as pool:
            for k, _ in enumerate(pool.imap(job, jobs, chunksize=len(WAVES)), 1):
                if k % 1000 == 0:
                    print(f"{k} of {len(jobs)}, {time.time() - t0:.0f} s", flush=True)
        print(f"waves done, {time.time() - t0:.0f} s", flush=True)
    if "judge" in sys.argv[1:]:
        with Pool(2) as pool:
            D = pd.concat(pool.map(judge_part, [(d, h) for d in range(DRAWS) for h in (0, 1)], chunksize=1), ignore_index=True)
        out = f"{ROOT}/../design/run_c"; label = {n: [f"{100 * np.expm1(b):.3g}%" if v is GAPS else f"{b:g}" for b in v] for n, v in CHOICES.items()}; D["band"] = [label[n][i] for n, i in zip(D.measure, D.band)]; D.to_csv(f"{out}/rehearsal_worlds.csv.gz", index=False, float_format="%.4g")
        R = D.groupby(["countries_differ", "field", "truth", "measure", "band"], sort=False).verdict.agg([("worlds", "size"), *((w, lambda q, w=w: 100 * (q == w).mean()) for w in ("holds", "unclear", "fails", "no verdict"))]).reset_index(); R.to_csv(f"{out}/rehearsal.csv", index=False, float_format="%.3g")
        print(R[R.countries_differ].round(0).to_string(index=False)); print(f"{time.time() - t0:.0f} s")
    if {"judge", "readings"} & set(sys.argv[1:]):
        R = readings(); R.to_csv(f"{ROOT}/../design/run_c/rehearsal_readings.csv"); print(R.to_string())


if __name__ == "__main__":
    main()
