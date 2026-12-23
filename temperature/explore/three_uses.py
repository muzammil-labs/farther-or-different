"""What each test is worth for three uses of a map: where stations opened later, the most remote of these places, and the whole gauged area.
Intervals count differences between waves. Also single maps, differences between tests, stations without look-alikes, a 5% margin.
python temperature/explore/three_uses.py   (after targets.py --opened)   Writes results/c_uses*.csv"""
import os
import pickle
import sys
import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.spatial import cKDTree
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore"]
from gap import CELLS, LEAST, LEVEL_PAIRS, LEVEL_TESTS, VARIOGRAMS, conclude, overall
from maptests import TESTS, rake
out, pct = f"{ROOT}/results", lambda v: 100 * np.expm1(v)
LEAVE, BLOCKS = [f"leave {m} out" for m in (1, 2, 3, 4, 6, 8, 12, 20, 40)], [f"{k} km blocks" for k in (25, 50, 100, 200, 400)]; AIMED = ["distance matching", "target weighting"]; USES = ("all", "remote", "area"); NEAR = 30
RANGES, NUGGETS, HIDDEN = (50.0, 150.0, 450.0, 1350.0, 4050.0), (0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8), LEAVE[:8]


def two_way(waves):
    """ln(promised / real) for one country, with two variances. waves: (promised parts, their cells, real parts, their cells), where the
    parts of a wave add up to its weighted mean error. The registered variance compares errors with their wave's mean, so differences
    between waves drop out. The second one counts them: cells + waves - cells within waves."""
    A, B = (sum(w[i].sum() for w in waves) for i in (0, 2)); flat = lambda i, tag: np.concatenate([np.char.add(f"{k}|" if tag else "", w[i].astype(str)) for k, w in enumerate(waves)])
    a, b = (np.concatenate([(w[i] - w[j] * w[i].sum()) for w in waves]) / t for i, j, t in ((0, 4, A), (2, 5, B)))
    def cluster(ca, cb):
        u = pd.Series(a).groupby(ca).sum().sub(pd.Series(b).groupby(cb).sum(), fill_value=0).values; return len(u) / max(len(u) - 1, 1) * (u ** 2).sum()
    cells = cluster(flat(1, 0), flat(3, 0)); u = np.array([w[0].sum() / A - w[2].sum() / B for w in waves]); between = len(u) / max(len(u) - 1, 1) * (u ** 2).sum()
    return np.log(A / B), cells, max(cells, cells + between - cluster(flat(1, 1), flat(3, 1)))


def parts(e, w, cell, m):
    return m * w * e, cell, w                                                # share of each station in the wave's mean, for centring


def average(R, level=LEVEL_TESTS, v="var"):
    """Countries that count, averaged as registered. With fewer than 6 countries the average is given without a verdict."""
    R = R[(R.n >= LEAST) & (R.cells >= CELLS)]; c = conclude(R.gap.values, R[v].values, level); k = c["countries"]
    if "mean" not in c:
        if k < 2:
            return dict(countries=k, stations=int(R.n.sum()), gap=np.nan, low=np.nan, high=np.nan, low90=np.nan, high90=np.nan, spread=np.nan, verdict=c["verdict"], direction=0)
        mu, se, tau, _ = overall(R.gap.values, R[v].values); wide = st.t.ppf((1 + level) / 2, k - 1) * se; c |= dict(mean=mu, low=mu - wide, high=mu + wide, spread=tau, direction=int(np.sign(mu)))
    h = st.t.ppf(0.95, k - 1) / st.t.ppf((1 + level) / 2, k - 1) * (c["high"] - c["mean"])
    return dict(countries=k, stations=int(R.n.sum()), gap=pct(c["mean"]), low=pct(c["low"]), high=pct(c["high"]), low90=pct(c["mean"] - h), high90=pct(c["mean"] + h), spread=100 * c["spread"], verdict=c["verdict"], direction=c["direction"])


def by_country(items):
    """items: country, promised parts, real parts, new stations, their cells, for each wave."""
    rows = []
    for c in sorted({i[0] for i in items}):
        q = [i for i in items if i[0] == c]; g, v1, v2 = two_way([(a[0], a[1], b[0], b[1], a[2], b[2]) for _, a, b, _, _ in q]); rows.append(dict(country=c, gap=g, var=v1, var2=v2, n=sum(i[3] for i in q), cells=len(np.unique(np.concatenate([i[4] for i in q])))))
    return pd.DataFrame(rows)


def registered():
    """The five registered tests again, with intervals that also count differences between waves, and with a margin of 5%."""
    M = pickle.load(open(f"{ROOT}/data/main.pkl", "rb")); rows, per = [], []
    for t in TESTS:
        items = []
        for net, T, r, e in M:
            x, w, n = e["tests"][t], r["tests"][t]["w"], len(e["new"])
            if len(x) and np.isfinite(w).all():
                items.append((net[:2], parts(x, w, r["tests"][t]["cell"], n), parts(e["new"], np.full(n, 1 / n), r["new"]["cell"], n), n, r["new"]["cell"]))
        R = by_country(items); per.append(R.assign(test=t)); a, b = average(R), average(R, v="var2"); within5 = lambda q: max(abs(np.log1p(q["low90"] / 100)), abs(np.log1p(q["high90"] / 100))) < np.log(1.05)
        rows.append(dict(test=t, countries=a["countries"], registered=a["gap"], low=a["low"], high=a["high"], gap=b["gap"], low2=b["low"], high2=b["high"], low90=b["low90"], high90=b["high90"], spread=b["spread"], verdict=b["verdict"], same_verdict=a["verdict"] == b["verdict"], within_5_percent=within5(b)))
    R = pd.DataFrame(rows); R.to_csv(f"{out}/c_uses_registered.csv", index=False, float_format="%.5g"); P = pd.concat(per); P.to_csv(f"{out}/c_uses_registered_by_country.csv", index=False, float_format="%.6g")
    print("Registered tests; the last interval also counts differences between waves"); print(R.round(2).to_string(index=False)); q = P[P.country.isin(["US", "BR", "AS"]) & P.test.isin(["leave one out", "distance matching"])]; print(q.assign(se=100 * np.sqrt(q["var"]), se2=100 * np.sqrt(q.var2))[["test", "country", "se", "se2"]].round(1).to_string(index=False)); return P


def stated(q, v):
    """The uncertainty that the map states at each place under variogram v = (range, nugget share): the standard deviation of its error for
    the weights that it really uses, with a sill of 1."""
    r, g = v; return np.sqrt(np.maximum(1 - (1 - g) * q["a"][:, RANGES.index(r)].astype(float) + g * q["q"], 1e-9))


def chosen_on_old_stations(w, hidden=HIDDEN, normal=False):
    """The variogram whose stated uncertainty best foretells the errors of old stations when 1 to 20 of them are hidden together: the best log
    score for errors with a Laplace distribution, whose size is the mean absolute error. The scale drops out. No new station is used."""
    T = [w["tests"][t] for t in hidden if t in w["tests"]]; e = np.concatenate([np.abs(t["e"]) for t in T]).astype(float); score = {}
    for v in ((r, g) for r in RANGES for g in NUGGETS):
        u = np.concatenate([stated(t, v) for t in T]); score[v] = (np.log(((e / u) ** 2).mean()) / 2 if normal else np.log((e / u).mean())) + np.log(u).mean()
    return min(score, key=score.get)


def load(how="old stations", file="targets"):
    """The waves of the countries that count. u: stated uncertainty under the variogram chosen on old stations, or another choice. file: "before"
    for the state before the opening, when errors at new stations are missing."""
    W = pickle.load(open(f"{ROOT}/data/explore/{file}.pkl", "rb")); C = pd.read_csv(f"{out}/countries_new.csv", index_col="country"); W = [w for w in W if w["net"][:2] in C.index[C.tests]]
    for w in W:
        n = w["new"]; n["cell"] = np.array([w["cell"][int(s)] for s in n["st"]]); w["v"] = chosen_on_old_stations(w) if how == "old stations" else VARIOGRAMS[w["c"]] if how == "registered" else how; tests = [*w["tests"].values(), *(x for a in w["aim"].values() for x in a.values())]
        for q in (n, w["area"], *tests):
            q["e"] = np.abs(q["e"]).astype(float); q["u"], q["s"] = stated(q, w["v"]), stated(q, VARIOGRAMS[w["c"]])
        for q in tests:
            q["cell"] = np.array([w["cell"][int(s)] for s in q["st"]])
    return W


def use(w, name, how="1st and 8th", limit=True):
    """Weights of the new stations for one use of the map, the weight of the wave, and the mean stated uncertainty at the places of use."""
    n = w["new"]; k = len(n["e"])
    if name == "all":
        return np.full(k, 1 / k), k, n["u"].mean(), n["s"].mean(), n["d1"].mean()
    if name == "remote":
        f = w["far"]; return (f / f.sum(), int(f.sum()), n["u"][f].mean(), n["s"][f].mean(), n["d1"][f].mean()) if f.any() else None
    a, r = w["area"], w["reach"] if limit else np.ones(len(w["reach"]), bool)
    if not r.any():
        return None
    q = dict([("1st only", ("d1",)), ("stated uncertainty", ("u",))]).get(how, ("d1", "d8")); v = rake([n[c].astype(float) for c in q], [a[c][r].astype(float) for c in q], (10 if how == "tenths" and k >= 100 else 5) if k >= 50 else 3); return v, k, a["u"][r].mean(), a["s"][r].mean(), a["d1"][r].mean()


def three_uses(W):
    rows, per = [], []
    for name in USES:
        for t in LEAVE + BLOCKS + AIMED + ["leave one out, corrected"]:
            items, iso = [], []
            for w in W:
                g = use(w, name); q = w["aim"].get(name, {}).get(t) if t in AIMED else w["tests"].get("leave 1 out" if t.endswith("corrected") else t)
                if g is None or q is None or not len(q["e"]) or not np.isfinite(q["w"]).all():
                    continue
                v, m, u, s, d = g; n = w["new"]; keep = v > 0; e = q["e"] / q["u"] * u if t.endswith("corrected") else q["e"]; items.append((w["net"][:2], parts(e, q["w"], q["cell"], m), parts(n["e"], v, n["cell"], m), int(keep.sum()), n["cell"][keep])); iso.append((w["net"][:2], m, np.log(q["w"] @ q["u"] / u), np.log(q["w"] @ q["s"] / s), np.log(q["w"] @ q["d1"] / d)))
            R = by_country(items); I = pd.DataFrame(iso, columns=["country", "m", "rule", "registered", "km"]); I = I.groupby("country")[["m", "rule", "registered", "km"]].apply(lambda q: pd.Series(np.average(q[["rule", "registered", "km"]], axis=0, weights=q.m), ["rule", "registered", "km"])).reset_index(); R = R.merge(I, on="country"); per.append(R.assign(use=name, setting=t))
            k = R[(R.n >= LEAST) & (R.cells >= CELLS)]; a = average(R, v="var2"); w2 = 1 / (k.var2 + (a["spread"] / 100) ** 2); rows.append(dict(use=name, setting=t, **a, **{c: np.average(k[c], weights=w2) if len(k) else np.nan for c in ("rule", "registered", "km")}))
    R = pd.DataFrame(rows); R.to_csv(f"{out}/c_uses.csv", index=False, float_format="%.5g"); pd.concat(per).to_csv(f"{out}/c_uses_by_country.csv", index=False, float_format="%.6g")
    show = R.assign(text=[f"{g:+.0f} ({a:+.0f}, {b:+.0f})" for g, a, b in zip(R.gap, R.low, R.high)]).pivot(index="setting", columns="use", values="text").loc[LEAVE + BLOCKS + AIMED + ["leave one out, corrected"], list(USES)]; print("\nGap for three uses of the map, 99% intervals that count differences between waves"); print(show.to_string())
    q = R[~R.setting.str.contains("corrected")]
    for x in ("rule", "registered", "km"):
        b = (q[x] * q.gap.pipe(lambda g: np.log1p(g / 100))).sum() / (q[x] ** 2).sum(); y = np.log1p(q.gap / 100); print(f"line through zero on {x:10s}: slope {b:.2f}, correlation {np.corrcoef(q[x], y)[0, 1]:.4f}, typical miss {100 * np.sqrt(np.mean((y - b * q[x]) ** 2)):.1f}%, largest {100 * np.abs(y - b * q[x]).max():.1f}%;", ", ".join(f"{n} alone {(q[x] * y)[q.use == n].sum() / (q[x] ** 2)[q.use == n].sum():.2f}" for n in USES))
    d = [(np.median(w["new"]["d1"]), np.median(w["tests"]["leave 1 out"]["d1"]), np.median(w["area"]["d1"]), w["reach"].mean(), len(w["new"]["e"]), 1 / (use(w, "area")[0] ** 2).sum() / len(w["new"]["e"])) for w in W]; d = pd.DataFrame(d, columns=["new", "old", "area", "reach", "n", "effective"]); cat = lambda f, m: float(st.scoreatpercentile(np.concatenate([f(w) for w in W]), 50)) if m is None else float(pd.Series(np.concatenate([f(w) for w in W])).iloc[np.argsort(np.concatenate([f(w) for w in W]))].iloc[np.searchsorted(np.cumsum(np.concatenate([np.full(len(f(w)), len(w["new"]["e"]) / len(f(w))) for w in W])[np.argsort(np.concatenate([f(w) for w in W]))]), 0.5 * sum(len(w["new"]["e"]) for w in W))])
    print(f"median km to the nearest gauge, waves weighted by new stations: new {cat(lambda w: w['new']['d1'], 1):.1f}, old {cat(lambda w: w['tests']['leave 1 out']['d1'], 1):.1f}, area {cat(lambda w: w['area']['d1'], 1):.1f}, area within reach {cat(lambda w: w['area']['d1'][w['reach']], 1):.1f}; share of the area within reach {np.average(d.reach, weights=d.n):.2f}; effective share of new stations after weighting {np.average(d.effective, weights=d.n):.2f}"); return R


def together(W, remote=False):
    """Leave one out at all new places, or at the most remote ones, with all waves taken together: ln(promised / real), its variance, and what the
    ratio foretells for it."""
    P, up, down, stations = [], 0.0, 0.0, 0
    for w in W:
        L, n = w["tests"]["leave 1 out"], w["new"]; f = w["far"] if remote else np.ones(len(n["e"]), bool); m = int(f.sum())
        if m:
            P.append((*parts(L["e"], L["w"], L["cell"], m)[:2], *parts(n["e"][f], np.full(m, 1 / m), n["cell"][f], m)[:2], L["w"], np.full(m, 1 / m))); stations += m; up += m * (L["w"] @ L["e"]); down += m * (L["w"] @ L["e"]) * n["u"][f].mean() / (L["w"] @ L["u"])
    g, _, v = two_way(P); return dict(gap=g, var=v, foretold=np.log(up / down), stations=stations, waves=len(P))


def rule_check():
    """Gap minus rule, country by country, for the five tests and three uses: is the rule right within 10%?"""
    R = pd.read_csv(f"{out}/c_uses_by_country.csv"); rows = []
    for u in USES:
        for t in ("leave 1 out", "leave 3 out", "200 km blocks", *AIMED):
            q = R[(R.use == u) & (R.setting == t)]; a = average(q.assign(gap=q.gap - q.rule), v="var2"); rows.append(dict(use=u, setting=t, **a))
    R = pd.DataFrame(rows); R.to_csv(f"{out}/c_uses_rule.csv", index=False, float_format="%.5g"); print("\nGap minus rule, 90% intervals"); print(R[["use", "setting", "gap", "low90", "high90", "low", "high", "verdict"]].round(1).to_string(index=False))


def other_weights(W):
    """The whole gauged area again, with other ways of weighting the new stations."""
    rows = []
    for how, limit in (("1st and 8th", True), ("1st only", True), ("stated uncertainty", True), ("tenths", True), ("no limit of reach", False)):
        for t in ("leave 1 out", "leave 3 out", "25 km blocks", "50 km blocks", "200 km blocks", *(AIMED if limit else ()), "leave one out, corrected"):
            items = []
            for w in W:
                g = use(w, "area", how, limit); q = w["aim"].get("area", {}).get(t) if t in AIMED else w["tests"].get("leave 1 out" if t.endswith("corrected") else t)
                if g is None or q is None or not len(q["e"]) or not np.isfinite(q["w"]).all():
                    continue
                v, m, u = g[:3]; n = w["new"]; keep = v > 0; items.append((w["net"][:2], parts(q["e"] / q["u"] * u if t.endswith("corrected") else q["e"], q["w"], q["cell"], m), parts(n["e"], v, n["cell"], m), int(keep.sum()), n["cell"][keep]))
            rows.append(dict(weights=how, setting=t, **average(by_country(items), v="var2")))
    R = pd.DataFrame(rows); R.to_csv(f"{out}/c_uses_other_weights.csv", index=False, float_format="%.5g"); print("\nWhole gauged area, other weights"); print(R.assign(text=[f"{g:+.0f} ({a:+.0f}, {b:+.0f})" for g, a, b in zip(R.gap, R.low, R.high)]).pivot(index="setting", columns="weights", values="text").to_string())


def tenths(W):
    """The real test of the rule: ten groups of new places by how isolated they are, each with its own truth. Promise: leave-one-out error
    times stated uncertainty at the place over that at the hidden stations. Power 1, variogram chosen on old stations."""
    D = []
    for w in W:
        q, n = w["tests"]["leave 1 out"], w["new"]; r = n["u"].astype(float) / q["u"].mean(); D.append(pd.DataFrame(dict(country=w["net"][:2], wave=f"{w['net']}{w['T']}", cell=n["cell"], ratio=r, plain=q["e"].mean(), scaled=(q["e"] / q["u"]).mean() * n["u"].astype(float), real=n["e"], km=n["d1"])))
    D = pd.concat(D, ignore_index=True); D["tenth"] = pd.qcut(D.ratio, 10, labels=False) + 1; rows = []
    for k, q in D.groupby("tenth"):
        r = dict(tenth=k, stations=len(q), km=q.km.median(), ratio=np.exp(np.average(np.log(q.ratio), weights=q.plain)))
        for name in ("plain", "scaled"):
            z = []
            for c, p in q.groupby("country"):
                if len(p) >= LEAST and p.cell.nunique() >= CELLS:
                    u = (p.real / p.real.sum() - p[name] / p[name].sum()); f = lambda by: (lambda s: len(s) / max(len(s) - 1, 1) * (s ** 2).sum())(u.groupby(by).sum()); v = max(f(p.cell), f(p.cell) + f(p.wave) - f([p.cell, p.wave])); z.append((np.log(p.real.sum() / p[name].sum()), v, len(p), np.log((p.ratio * p.plain).sum() / p.plain.sum())))
            z = np.array(z); mu, se, tau, n = overall(z[:, 0], z[:, 1]); h = st.t.ppf(0.975, n - 1) * se; r |= {name: np.exp(mu), f"{name}_low": np.exp(mu - h), f"{name}_high": np.exp(mu + h), "countries": n}; r["ratio"] = np.exp(np.average(z[:, 3], weights=1 / (z[:, 1] + tau ** 2)))
        rows.append(r)
    R = pd.DataFrame(rows); R.to_csv(f"{out}/c_uses_tenths.csv", index=False, float_format="%.5g"); y, x = np.log(R.plain), np.log(R.ratio); print("\nTen groups of new places. plain: real error over leave-one-out; scaled: real error over the corrected promise"); print(R.round(3).to_string(index=False)); print(f"free line: power {np.polyfit(x, y, 1)[0]:.2f}, at ratio 1 {pct(np.polyfit(x, y, 1)[1]):+.1f}%"); return D


def single_maps(W, least=100):
    """How often is the promise for one map within 10%? Waves with 100 or more new stations. Noise: the variance of each wave over cells."""
    rows = []
    for w in W:
        n = w["new"]; k = len(n["e"])
        if k >= least:
            L = w["tests"]["leave 1 out"]; r = dict(net=w["net"], T=w["T"], n=k); T = {"leave one out": (L["e"], L["w"], L["cell"]), "leave three out": tuple(w["tests"]["leave 3 out"][q] for q in ("e", "w", "cell")), **({"200 km blocks": tuple(w["tests"]["200 km blocks"][q] for q in ("e", "w", "cell"))} if "200 km blocks" in w["tests"] else {}), **{t: tuple(w["aim"]["all"][t][q] for q in ("e", "w", "cell")) for t in AIMED}, "leave one out, corrected": (L["e"] / L["u"] * n["u"].mean(), L["w"], L["cell"])}
            for t, (e, v, c) in T.items():
                g, a, _ = two_way([(*parts(e, v, c, 1)[:2], *parts(n["e"], np.full(k, 1 / k), n["cell"], 1)[:2], v, np.full(k, 1 / k))]); r[t], r[t + "|v"] = g, a
            rows.append(r)
    D = pd.DataFrame(rows); res = []
    for t in [c for c in D if c + "|v" in D]:
        q = D[D[t].notna()]; mu, se, tau, k = overall(q[t].values, q[t + "|v"].values); lim = np.log(1.1); true = st.norm.cdf((lim - mu) / tau) - st.norm.cdf((-lim - mu) / tau); res.append(dict(test=t, maps=k, mean=pct(mu), spread=100 * tau, within_10=100 * (q[t].abs() < lim).mean(), within_20=100 * (q[t].abs() < np.log(1.2)).mean(), within_10_without_noise=100 * true, typical_miss=pct(q[t].abs().median())))
    R = pd.DataFrame(res); R.to_csv(f"{out}/c_uses_single_maps.csv", index=False, float_format="%.4g"); print(f"\nSingle maps with {least} or more new stations"); print(R.round(1).to_string(index=False)); return R


def places_without_twins(W):
    """A promise for every new place from the 30 nearest hidden stations, scaled by stated uncertainty: do new places without look-alikes differ?"""
    from common import networks
    res, T = [], {k: [] for k in ("all new places", "with look-alikes", "without look-alikes", "most remote", "most remote, without look-alikes", "area")}
    for w in W:
        X = networks()[w["net"]][2]; L, n = w["tests"]["leave 1 out"], w["new"]; z = L["e"] / L["u"]; tree = cKDTree(X[L["st"]]); near = lambda P: z[tree.query(P, k=min(NEAR, len(z)))[1]].mean(1); p = near(X[n["st"]]) * n["u"]; k = len(p); m = w["matched"]
        for name, keep in (("all new places", np.ones(k, bool)), ("with look-alikes", m), ("without look-alikes", ~m), ("most remote", w["far"]), ("most remote, without look-alikes", w["far"] & ~m)):
            if keep.any():
                c = n["cell"][keep]; v = np.full(keep.sum(), 1 / keep.sum()); T[name].append((w["net"][:2], parts(p[keep], v, c, keep.sum()), parts(n["e"][keep], v, c, keep.sum()), int(keep.sum()), c))
        r = w["reach"]
        if r.any():
            v, a = use(w, "area")[0], near(w["places"][1][r]) * w["area"]["u"][r]; T["area"].append((w["net"][:2], (np.full(1, k * a.mean()), np.array(["all"]), np.ones(1)), parts(n["e"], v, n["cell"], k), int((v > 0).sum()), n["cell"][v > 0]))
    for name, items in T.items():
        a = average(by_country(items), LEVEL_PAIRS, "var2"); res.append(dict(places=name, **a))
    R = pd.DataFrame(res); R.to_csv(f"{out}/c_uses_places.csv", index=False, float_format="%.5g"); print("\nPromise made for each place from old stations, against the real error (98.3% intervals)"); print(R.round(2).to_string(index=False)); return R


def upper(x, w, p):
    o = np.argsort(x); c = np.cumsum(w[o]); return x[o][min(np.searchsorted(c, p * c[-1]), len(x) - 1)]


def error_bars(W, p=0.9):
    """Share of new places inside a range that holds for the share p of the hidden stations, for each use of the map."""
    rows, name = [], {"leave one out": "leave 1 out", "leave three out": "leave 3 out", "200 km blocks": "200 km blocks"}
    for use_ in USES:
        for t in (*TESTS, "leave one out, corrected"):
            z = []
            for w in W:
                g = use(w, use_); q = w["aim"].get(use_, {}).get(t) if t in AIMED else w["tests"].get(name.get(t, "leave 1 out")); n = w["new"]
                if g is None or q is None or not len(q["e"]) or not np.isfinite(q["w"]).all():
                    continue
                h = upper(q["e"] / q["u"], q["w"], p) * n["u"] if t.endswith("corrected") else np.full(len(n["e"]), upper(q["e"], q["w"], p)); z.append((w["net"][:2], g[1], g[0] @ (n["e"] <= h), g[0] @ h, int((g[0] > 0).sum())))
            D = pd.DataFrame(z, columns=["c", "m", "inside", "width", "n"]); C = D.groupby("c")[["m", "inside", "width", "n"]].apply(lambda q: pd.Series(dict(inside=np.average(q.inside, weights=q.m), width=np.average(q.width, weights=q.m), n=q.n.sum()))); C = C[C.n >= LEAST]; k = len(C); rows.append(dict(use=use_, test=t, countries=k, inside=100 * C.inside.mean(), half=100 * st.t.ppf(0.975, k - 1) * C.inside.std() / np.sqrt(k), lowest=100 * C.inside.min(), width=C.width.mean()))
    R = pd.DataFrame(rows); R.to_csv(f"{out}/c_uses_error_bars.csv", index=False, float_format="%.4g"); print("\nShare of new places inside a 90% range"); print(R.assign(text=[f"{a:.0f} +- {b:.0f}" for a, b in zip(R.inside, R.half)]).pivot(index="test", columns="use", values="text")[list(USES)].to_string()); return R


def between_tests(P):
    """All tests are compared with the same real error, so the differences between them were fixed before the opening."""
    G = P[(P.n >= LEAST) & (P.cells >= CELLS)].pivot(index="country", columns="test", values="gap"); rows = []
    for t in TESTS[1:]:
        d = (G[t] - G["leave one out"]).dropna(); h = st.t.ppf(0.995, len(d) - 1) * d.std() / np.sqrt(len(d)); rows.append(dict(test=t, against="leave one out", more=pct(d.mean()), low=pct(d.mean() - h), high=pct(d.mean() + h), countries_higher=int((d > 0).sum()), countries=len(d)))
    R = pd.DataFrame(rows); R.to_csv(f"{out}/c_uses_between_tests.csv", index=False, float_format="%.4g"); print("\nHow much more each test promises than leave one out (plain mean of countries, 99%)"); print(R.round(1).to_string(index=False))


if __name__ == "__main__":
    P = registered(); between_tests(P)
    if os.path.exists(f"{ROOT}/data/explore/targets.pkl"):
        W = load(); three_uses(W); rule_check(); other_weights(W); tenths(W); single_maps(W); places_without_twins(W); error_bars(W)
