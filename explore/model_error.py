"""EXPLORATORY, written on 24 December 2026 after a strict reader of the seventh draft. Is a test needed at all? A map can also promise its error from its model
alone: the mean kriging standard deviation at the places of use, times the scale of a variogram that is fitted to the values of the old stations by restricted
maximum likelihood (REML), the textbook way. No station is hidden for it. Here it is judged where stations opened later, beside leave one out as it is and
corrected. Fixed before the first run: at most 1,000 old stations of a wave take part in the fit, drawn at random; ranges of 50 to 4,050 km and nugget shares of
0.001 to 0.8, as for the second variogram; errors are normal, so that their mean size is 0.80 times their standard deviation. The maps, their weights and the
places of use are those of explore/targets.py. Leave one out is corrected in two ways: "divided" by the ratio of the mean uncertainties, as the paper defines it and
as the rules of the first two trials say, and "corrected" with the mean of error over uncertainty, as the rules of the third trial say. Root mean squares, which need no such factor, were added after the first run on the rain of 2024 and 2025.
python explore/model_error.py rain           the 278 waves of the main study          (after explore/targets.py)
python explore/model_error.py next           the rain of 2024 and 2025                 (after design/run_d/next_year.py)
python explore/model_error.py temperature    the 42 years of the second trial          (after temperature/explore/targets.py --opened)
Writes results/model_error_fits_*.csv, results/model_error_*.csv, results/model_error_maps_*.csv,
results/model_error_growth_*.csv (the power with which real errors grow with this uncertainty) and results/model_error_tails_*.csv: the mean size of a standardised error over its root mean square, which is 0.80 for a normal distribution and smaller for one with long tails."""
import os
import sys
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = f"{HERE}/.."; WHAT = sys.argv[1] if len(sys.argv) > 1 else "rain"; sys.path[:0] = {"rain": [HERE], "next": [f"{ROOT}/design/run_d", HERE], "temperature": [f"{ROOT}/temperature/explore"]}[WHAT]
import numpy as np
import pandas as pd
from scipy.linalg import cholesky, solve_triangular
import three_uses as t3                                               # the one of this study: sets the path to its src/
import common
from gap import CELLS, LEAST, VARIOGRAMS
from geometry import split_wave
from three_uses import NUGGETS, RANGES, USES, by_country, average, parts, stated, two_way, use
HALF, MOST, JUDGED = np.sqrt(2 / np.pi), 1000, ("mean absolute error", "root mean square")


def reml(X, z, Z):
    """Range, nugget share and sill of the exponential variogram that restricted maximum likelihood gives to the values z at the places X. Z: the trend, one row a station."""
    n, p, best = *Z.shape, None; D = np.linalg.norm(X[:, None] - X[None], axis=2)
    for r in RANGES:
        E = np.exp(-D / r)
        for g in NUGGETS:
            L = cholesky((1 - g) * E + g * np.eye(n), lower=True, check_finite=False); q = solve_triangular(L, np.c_[Z, z], lower=True, check_finite=False); a, b = q[:, :p], q[:, p]; s = a.T @ a; c = a.T @ b; v = (b @ b - c @ np.linalg.solve(s, c)) / (n - p); score = (n - p) * np.log(v) + 2 * np.log(np.diag(L)).sum() + np.linalg.slogdet(s)[1]
            if best is None or score < best[0]:
                best = score, r, g, v
    return best[1:]


def fit(job):
    net, T = job; i, g, X = common.networks()[net]
    if WHAT == "temperature":
        from trend import drivers
        old, y, Z = common.saved("new", net, T)["old"], common.temperature_of_old(g, T), drivers(g)
    else:
        old, y, Z = split_wave(g, X, T, "new", None, common.has_total(g, T))[0], common.rain_of_old(g, T), np.ones((len(g), 1))
    s = np.random.default_rng([common.SEED, i, T, 8]).choice(old, min(MOST, len(old)), replace=False); s = s[np.isfinite(y[s])]; r, n, v = reml(X[s], y[s], Z[s]); return dict(net=net, T=T, stations=len(s), range_km=r, nugget=n, sill=v)


def waves():
    if WHAT == "next":
        import next_year as n
        n.here(); W = [w for T in n.ROUNDS["now"] for w in n.state(T, True)]
        for w in W:
            w["tests"]["leave 1 out"].setdefault("w", np.ones(len(w["tests"]["leave 1 out"]["e"])) / len(w["tests"]["leave 1 out"]["e"]))
        return W
    return t3.load()


def promises(w, name, squares=False):
    """The promises for one map and one use, and the weights of its new stations. squares: mean squared errors instead of mean absolute ones."""
    L, n = w["tests"]["leave 1 out"], w["new"]; r, g, v = w["reml"]
    if name == "area":
        k = use(w, name)
        if k is None:
            return None
        a = w["area"]; b = lambda q: a[q][w["reach"]].mean(); share, m = k[:2]
    else:
        f = w["far"] if name == "remote" else np.ones(len(n["e"]), bool)
        if not f.any():
            return None
        b = lambda q: n[q][f].mean(); share, m = f / f.sum(), int(f.sum())
    if squares:
        c = (lambda q: (a[q][w["reach"]] ** 2).mean()) if name == "area" else (lambda q: (n[q][f] ** 2).mean()); e2 = L["e"] ** 2; return share, m, {"leave one out": e2, "leave one out, divided": e2 / (L["w"] @ L["u"] ** 2) * c("u"), "leave one out, divided, REML": e2 / (L["w"] @ L["ur"] ** 2) * c("ur"), "leave one out, divided, variogram of the map": e2 / (L["w"] @ L["um"] ** 2) * c("um"), "leave one out, corrected": e2 / L["u"] ** 2 * c("u"), "leave one out, corrected, REML": e2 / L["ur"] ** 2 * c("ur"), "plain error of the model": v * c("ur")}
    return share, m, {"leave one out": L["e"], "leave one out, divided": L["e"] / (L["w"] @ L["u"]) * b("u"), "leave one out, divided, REML": L["e"] / (L["w"] @ L["ur"]) * b("ur"), "leave one out, divided, variogram of the map": L["e"] / (L["w"] @ L["um"]) * b("um"), "leave one out, corrected": L["e"] / L["u"] * b("u"), "leave one out, corrected, REML": L["e"] / L["ur"] * b("ur"), "plain error of the model": HALF * np.sqrt(v) * b("ur")}


if __name__ == "__main__":
    out, W = f"{ROOT}/results", waves(); path = f"{out}/model_error_fits_{WHAT}.csv"
    if not os.path.exists(path):                                                                # the fits take minutes and are kept
        with Pool(2) as pool:
            pd.DataFrame(pool.map(fit, [(w["net"], w["T"]) for w in W], chunksize=1)).to_csv(path, index=False, float_format="%.6g")
    F = pd.read_csv(path); assert [tuple(k) for k in F[["net", "T"]].values] == [(w["net"], w["T"]) for w in W]
    print(len(F), "waves; range:", F.range_km.value_counts(normalize=True).sort_index().round(2).to_dict(), "nugget share:", F.nugget.value_counts(normalize=True).sort_index().round(2).to_dict()); F = F.set_index(["net", "T"]); rows, maps = [], []
    for w in W:
        q = F.loc[(w["net"], w["T"])]; w["reml"] = (float(q.range_km), float(q.nugget), float(q.sill))
        for k in (w["new"], w["area"], w["tests"]["leave 1 out"]):
            k["ur"], k["um"] = stated(k, w["reml"][:2]), stated(k, VARIOGRAMS[w["c"]])
    for name, squares in [(u, q) for q in (False, True) for u in (USES if WHAT != "next" else ("all", "remote"))]:
        items, k = {}, 2 if squares else 1                              # half of the logarithm of a ratio of mean squares is that of root mean squares
        for w in W:
            p = promises(w, name, squares)
            if p is None:
                continue
            share, m, P = p; n, L = w["new"], w["tests"]["leave 1 out"]; keep = share > 0; true = n["e"] ** k; real = parts(true, share, n["cell"], m); one = np.full(1, 1.0); count = int(keep.sum())
            for t, e in P.items():
                a = parts(e, L["w"], L["cell"], m) if np.ndim(e) else (one * m * e, np.array(["model"]), one); items.setdefault(t, []).append((w["net"][:2], a, real, count, n["cell"][keep]))
            if count >= (30 if name == "remote" else 100):
                maps.append(dict(use=name, judged_on=JUDGED[squares], net=w["net"], T=w["T"], new=count, real=(share @ true) ** (1 / k), **{t: (L["w"] @ e if np.ndim(e) else e) ** (1 / k) for t, e in P.items()}))
        for t, i in items.items():
            g, _, v = two_way([(a[0], a[1], b[0], b[1], a[2], b[2]) for _, a, b, _, _ in i]); g, h = g / k, 1.6448536 * np.sqrt(v) / k; r = dict(use=name, judged_on=JUDGED[squares], way=t, together=100 * np.expm1(g), together_low90=100 * np.expm1(g - h), together_high90=100 * np.expm1(g + h))
            if WHAT != "next":
                C = by_country(i); C = C[(C.n >= LEAST) & (C.cells >= CELLS)]; C = C.assign(gap=C.gap / k, var2=C.var2 / k ** 2); r.update(average(C, v="var2"), off_in_a_country=100 * np.expm1(C.gap.abs().mean()))
            rows.append(r)
    R, M = pd.DataFrame(rows), pd.DataFrame(maps); ways = list(R.way.unique()); rms = lambda q, t: 100 * np.expm1(np.sqrt((np.log(q[t] / q.real) ** 2).mean())); pick = lambda u, j: M[(M.use == u) & (M.judged_on == j)]; R["maps"] = [len(pick(u, j)) for u, j in zip(R.use, R.judged_on)]; R["off_for_one_map"] = [rms(pick(u, j), t) for u, j, t in zip(R.use, R.judged_on, R.way)]
    R.to_csv(f"{out}/model_error_{WHAT}.csv", index=False, float_format="%.5g"); M.to_csv(f"{out}/model_error_maps_{WHAT}.csv", index=False, float_format="%.6g"); show = [c for c in ("judged_on", "use", "way", "countries", "gap", "low90", "high90", "low", "high", "verdict", "off_in_a_country", "together", "together_low90", "together_high90", "maps", "off_for_one_map") if c in R]; print(R[show].round(1).to_string(index=False))
    size = lambda e, u: ((e / u).mean() / np.sqrt(((e / u) ** 2).mean())); Q = pd.DataFrame([dict(country=w["net"][:2], m=len(w["new"]["e"]), new=size(w["new"]["e"], w["new"]["ur"]), hidden=size(w["tests"]["leave 1 out"]["e"], w["tests"]["leave 1 out"]["ur"])) for w in W]); Q = Q.groupby("country")[["m", "new", "hidden"]].apply(lambda q: pd.Series({k: np.average(q[k], weights=q.m) for k in ("new", "hidden")})); Q.loc["mean of countries"] = Q.mean(); Q.to_csv(f"{out}/model_error_tails_{WHAT}.csv", float_format="%.4g")
    print("mean size of a standardised error over its root mean square (0.80 for a normal distribution):", Q.loc["mean of countries"].round(3).to_dict())
    if WHAT != "next":                                                                          # do real errors grow in proportion to the uncertainty under the fitted variogram?
        import variograms
        G = variograms.new_stations([dict(w, new=dict(w["new"], u=w["new"]["ur"]), tests={"leave 1 out": dict(w["tests"]["leave 1 out"], u=w["tests"]["leave 1 out"]["ur"])}) for w in W]); pd.DataFrame([G]).to_csv(f"{out}/model_error_growth_{WHAT}.csv", index=False, float_format="%.4g"); print("power of the stated uncertainty with which real errors grow, 95%:", {k: round(float(v), 2) for k, v in G.items()})
    if WHAT == "rain":                                                                          # the same as in the paper?
        O = pd.read_csv(f"{out}/exploratory_uses.csv").set_index(["use", "setting"]).gap
        assert all(abs(O[u, s] - R[(R.use == u) & (R.way == t) & (R.judged_on == JUDGED[0])].gap.item()) < 0.02 for u in USES for t, s in (("leave one out", "leave 1 out"), ("leave one out, corrected", "leave one out, corrected"))); print("leave one out as in exploratory_uses.csv")
