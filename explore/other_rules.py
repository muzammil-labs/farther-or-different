"""EXPLORATORY, written after the true errors were opened. Other published ways to carry the errors of hidden stations to the places of use,
against the ratio of stated uncertainties. No rule sees a new reading: each one is a set of weights on the errors of hidden stations.

Fixed before this file was first run:
  profile    a rising step function of the error over the distance to the nearest gauge (isotonic regression), flat beyond the last hidden
             station, read at the places of use. From leave one out alone, and from nine ways of hiding together. This is the idea of
             error-distance fields (Etherington 2020), prediction error profiles (Brenning 2023) and errorProfiles in the R package CAST
             (variable "geodist"; multiCV for several ways of hiding).
  nearest    the mean leave-one-out error of the 8 hidden stations nearest to each place of use, after Burt et al. (2025). Also 1 and 30.
  ratio      leave-one-out error times stated uncertainty at the places of use over that at hidden stations (three_uses.py), and the same
             from the 30 nearest hidden stations.
  profile over stated uncertainty: the ratio rule with a fitted curve instead of a straight line.
Added after a second audit: the correction of Rabinowicz and Rosset (2022) for squared errors, what chance alone would give in a typical country,
a chance band for single maps that knows the regional differences, and wider intervals for the gain on single maps.

python explore/other_rules.py   (after explore/targets.py and explore/three_uses.py)
Writes results/exploratory_rules*.csv and exploratory_isolation.csv"""
import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.optimize import isotonic_regression
from scipy.spatial import cKDTree
from three_uses import AIMED, LEAVE, USES, average, by_country, load, out, parts, pct, use
from common import networks
from gap import CELLS, LEAST, overall

RULES = ["leave one out", *AIMED, "profile, leave one out", "profile, nine ways of hiding", "1 nearest", "8 nearest", "30 nearest", "ratio", "ratio, 30 nearest", "profile over uncertainty", "profile over uncertainty, nine ways"]
POINTWISE = [r for r in RULES if r not in AIMED]


def rising(x, e, to):
    """Isotonic fit of e on x, read at `to`. Returns the values, the block of each `to`, the block of each e, and the block sizes."""
    ux, ix, n = np.unique(x, return_inverse=True, return_counts=True); f = isotonic_regression(np.bincount(ix, e) / n, weights=n); s = f.blocks[:-1]; which = np.searchsorted(s, np.arange(len(ux)), side="right") - 1
    k = np.searchsorted((ux[s[1:]] + ux[s[1:] - 1]) / 2, to, side="right"); return f.x[s][k], k, which[ix], np.bincount(which[ix], minlength=len(s))


def rules(w, to, v):
    """For one map: the promise at each place `to` (xyz, distance d1, stated uncertainty u) and, with place weights v, how the mean promise is
    made up: the part that comes from each hidden station's error, and the share of the weights that the station carries."""
    X = networks()[w["net"]][2]; L = w["tests"]["leave 1 out"]; e, u, d = L["e"], L["u"].astype(float), L["d1"].astype(float); n = len(e); P, d1, pu = to; one = np.full(n, 1 / n)
    res = {"leave one out": (np.full(len(v), e.mean()), e / n, one), "ratio": ((e / u).mean() * pu, (v @ pu) * e / u / n, one)}; tree = cKDTree(X[L["st"]])
    for k in (1, 8, 30):
        j = tree.query(P, k=min(k, n))[1].reshape(len(v), -1); c = np.bincount(j.ravel(), np.repeat(v / j.shape[1], j.shape[1]), n); res[f"{k} nearest"] = (e[j].mean(1), c * e, c)
        if k == 30:
            c = np.bincount(j.ravel(), np.repeat(v * pu / j.shape[1], j.shape[1]), n); res["ratio, 30 nearest"] = ((e / u)[j].mean(1) * pu, c * e / u, c / c.sum())
    at = {int(s): i for i, s in enumerate(L["st"])}; T = [w["tests"][t] for t in LEAVE if t in w["tests"]]
    for name, x, target, a, b in (("profile", "d1", d1, ", leave one out", ", nine ways of hiding"), ("profile over uncertainty", "u", pu, "", ", nine ways")):
        for tests, tag in (([L], a), (T, b)):
            ee, xx, who = (np.concatenate(q) for q in ([t["e"] for t in tests], [t[x].astype(float) for t in tests], [[at[int(s)] for s in t["st"]] for t in tests])); val, k, block, size = rising(xx, ee, target); c = (np.bincount(k, v, len(size)) / size)[block]; res[name + tag] = (val, np.bincount(who, c * ee, n), np.bincount(who, c, n))
    return res


def promised(cell, z, share, m):
    """Promised parts of one map by 3-degree cell, as two_way expects them."""
    g = pd.DataFrame(dict(cell=cell, z=m * z, s=share)).groupby("cell").sum(); return g.z.values, g.index.values.astype(str), g.s.values


def three(W):
    rows, items = [], {(u, r): [] for u in USES for r in RULES}
    for w in W:
        L, n, a, r = w["tests"]["leave 1 out"], w["new"], w["area"], w["reach"]
        for name in USES:
            g = use(w, name)
            if g is None:
                continue
            v, m = g[:2]; f = w["far"] if name == "remote" else np.ones(len(n["e"]), bool); to = (w["places"][1][r], a["d1"][r].astype(float), a["u"][r].astype(float)) if name == "area" else (w["places"][0][f], n["d1"][f].astype(float), n["u"][f].astype(float)); k = len(to[1]); real = (m * v * n["e"], n["cell"], v)
            q = {t: promised(L["cell"], z, s, m) for t, (_, z, s) in rules(w, to, np.full(k, 1 / k)).items()} | {t: (m * A["w"] * A["e"], A["cell"], A["w"]) for t, A in w["aim"][name].items() if len(A["e"]) and np.isfinite(A["w"]).all()}
            for t, p in q.items():
                items[name, t].append((w["net"][:2], p, real, int((v > 0).sum()), n["cell"][v > 0]))
    for (name, t), i in items.items():
        C = by_country(i); C = C[(C.n >= LEAST) & (C.cells >= CELLS)]; rows.append(dict(use=name, rule=t, **average(C, v="var2"), country_miss=pct(C.gap.abs().mean()), country_chance=pct((np.sqrt(2 / np.pi * C.var2)).mean())))
    R = pd.DataFrame(rows); R.to_csv(f"{out}/exploratory_rules.csv", index=False, float_format="%.5g"); old = pd.read_csv(f"{out}/exploratory_uses.csv").set_index(["use", "setting"]).gap
    for t, s in (("leave one out", "leave 1 out"), *((a, a) for a in AIMED), ("ratio", "leave one out, corrected")):
        for name in USES:
            assert abs(R[(R.use == name) & (R.rule == t)].gap.item() - old[name, s]) < 0.02, (t, name)                         # same as three_uses.py
    print("Gap for three uses, 99% intervals"); print(R.assign(text=[f"{g:+.1f} ({a:+.0f}, {b:+.0f})" for g, a, b in zip(R.gap, R.low, R.high)]).pivot(index="rule", columns="use", values="text").loc[RULES, list(USES)].to_string()); return R


def places(W):
    """The promise for each new place. Ten groups of places, sorted by stated uncertainty or by distance; and one score for all places."""
    D = []
    for w in W:
        n, L = w["new"], w["tests"]["leave 1 out"]; k = len(n["e"]); r = rules(w, (w["places"][0], n["d1"].astype(float), n["u"].astype(float)), np.full(k, 1 / k))
        D.append(pd.DataFrame(dict(country=w["net"][:2], wave=f"{w['net']}{w['T']}", cell=n["cell"], real=n["e"], by_uncertainty=n["u"] / L["u"].mean(), by_distance=n["d1"] / L["d1"].mean(), **{t: np.maximum(r[t][0], 1e-6) for t in POINTWISE})))
    D = pd.concat(D, ignore_index=True); rows, two = [], lambda u, q: (lambda f: max(f(q.cell), f(q.cell) + f(q.wave) - f([q.cell, q.wave])))(lambda by: (lambda s: len(s) / max(len(s) - 1, 1) * (s ** 2).sum())(u.groupby(by).sum()))
    ok = [c for c, q in D.groupby("country") if len(q) >= LEAST and q.cell.nunique() >= CELLS]; D = D[D.country.isin(ok)]
    for sort in ("by_uncertainty", "by_distance"):
        ten = pd.qcut(D[sort], 10, labels=False) + 1
        for t in POINTWISE:
            for k, q in D.groupby(ten):
                z = [(np.log(p.real.sum() / p[t].sum()), two(p.real / p.real.sum() - p[t] / p[t].sum(), p)) for _, p in q.groupby("country") if len(p) >= LEAST and p.cell.nunique() >= CELLS]; z = np.array(z); mu, se, _, c = overall(z[:, 0], z[:, 1]); h = st.t.ppf(0.975, c - 1) * se; rows.append(dict(sort=sort, rule=t, tenth=k, gap=mu, low=mu - h, high=mu + h, countries=c))
    T = pd.DataFrame(rows); T.to_csv(f"{out}/exploratory_rules_tenths.csv", index=False, float_format="%.5g")
    S = T.groupby(["rule", "sort"]).gap.agg(typical=lambda g: 100 * np.sqrt((g ** 2).mean()), largest=lambda g: 100 * g.abs().max(), first="first", last="last").unstack("sort").loc[POINTWISE]
    print("\nTen groups of places: real error over promise, ln, x100"); print(S.round(3).to_string())
    base, rows = np.log(D["leave one out"]) + D.real / D["leave one out"], []
    for t in POINTWISE[1:]:
        s = base - np.log(D[t]) - D.real / D[t]; z = np.array([(p.mean(), two((p - p.mean()) / len(p), D.loc[p.index])) for _, p in s.groupby(D.country)]); mu, se, _, c = overall(z[:, 0], z[:, 1]); h = st.t.ppf(0.975, c - 1) * se; rows.append(dict(rule=t, gain=100 * mu, low=100 * (mu - h), high=100 * (mu + h), countries_better=int((z[:, 0] > 0).sum()), countries=c))
    G = pd.DataFrame(rows); G.to_csv(f"{out}/exploratory_rules_score.csv", index=False, float_format="%.4g"); print("\nLog score of the promise for each place (Laplace errors), gain over leave one out x100, 95%"); print(G.round(2).to_string(index=False)); return D


def squares(W):
    """Rabinowicz and Rosset (2022, their Eq. 4) add to the cross-validated mean square error the difference between two expected squared errors:
    at the places of use and at the hidden stations. For kriging these are sill x mean stated variance. With the sill taken from the same
    leave-one-out errors, the sum is the cross-validated value times the ratio of the two variances. Gaps of the root mean square error."""
    rows = []
    for name in USES:
        for how in ("leave one out", "difference of variances added"):
            items = []
            for w in W:
                g = use(w, name)
                if g is None:
                    continue
                v, m = g[:2]; n, L, a = w["new"], w["tests"]["leave 1 out"], w["area"]; to = a["u"][w["reach"]] if name == "area" else n["u"][w["far"]] if name == "remote" else n["u"]; hidden, there, mse = (L["u"].astype(float) ** 2).mean(), (to.astype(float) ** 2).mean(), (L["e"] ** 2).mean()
                new = mse + mse / hidden * (there - hidden); assert abs(new / mse - there / hidden) < 1e-9; k = v > 0; items.append((w["net"][:2], parts(L["e"] ** 2 * (new / mse if how != "leave one out" else 1), L["w"], L["cell"], m), parts(n["e"] ** 2, v, n["cell"], m), int(k.sum()), n["cell"][k]))
            C = by_country(items); rows.append(dict(use=name, rule=how, **average(C.assign(gap=C.gap / 2, var2=C.var2 / 4), v="var2")))
    R = pd.DataFrame(rows); R.to_csv(f"{out}/exploratory_rules_squares.csv", index=False, float_format="%.5g"); print("\nRoot mean square error, corrected after Rabinowicz and Rosset"); print(R[["use", "rule", "gap", "low", "high", "low90", "high90"]].round(1).to_string(index=False))


def scatter(e, v, p, cell):
    """Variance of ln(v @ e) around a promise that is right at every place: the errors e against promises p, set to the same mean, by cell."""
    r = pd.Series(v * (e - p * (v @ e) / (v @ p))).groupby(cell).sum(); return len(r) / max(len(r) - 1, 1) * (r ** 2).sum() / (v @ e) ** 2


def single(W):
    """How far off is each rule for one map? Maps with 100 or more new stations, or 30 or more of the most remote ones. The row "chance" is what
    even a promise that is right at every place would miss, because each error is a single draw: the scatter of the errors around the promises
    of the combined way, in cells of 3 by 3 degrees. For the whole gauged area it also holds the difference between the area and the weighted new
    stations that stand for it, by the same promises. The last columns compare root mean square misses with leave one out. Maps of one network
    share stations, so the intervals leave out one network at a time (jackknife, t with networks - 1 degrees of freedom)."""
    res, rms = [], lambda q: 100 * np.sqrt((q ** 2).mean())
    for name in USES:
        rows, chance = [], []
        for w in W:
            n, g, r = w["new"], use(w, name), w["reach"]; f = w["far"] if name == "remote" else np.ones(len(n["e"]), bool)
            if g is None or f.sum() < (30 if name == "remote" else 100):
                continue
            v = g[0]; real = v @ n["e"]; new = (w["places"][0][f], n["d1"][f].astype(float), n["u"][f]); to = (w["places"][1][r], w["area"]["d1"][r].astype(float), w["area"]["u"][r]) if name == "area" else new; q = rules(w, to, np.full(len(to[1]), 1 / len(to[1])))
            rows.append({"net": w["net"], **{t: np.log(z.sum() / real) for t, (_, z, _) in q.items()}, **{t: np.log(A["w"] @ A["e"] / real) if len(A["e"]) and np.isfinite(A["w"]).all() else np.nan for t, A in w["aim"][name].items()}})
            p = (q if name != "area" else rules(w, new, np.full(len(new[1]), 1 / len(new[1]))))["ratio, 30 nearest"][0]; stand_in = np.log(q["ratio, 30 nearest"][0].mean() / (v[f] @ p)) if name == "area" else 0; chance.append(scatter(n["e"][f], v[f], p, n["cell"][f]) + stand_in ** 2)
        M = pd.DataFrame(rows); D = M[RULES]; gain = lambda q: rms(q[RULES]) - rms(q[RULES])["leave one out"]; J = pd.DataFrame([gain(M[M.net != k]) for k in M.net.unique()]); k = len(J); h = st.t.ppf(0.975, k - 1) * np.sqrt((k - 1) / k * ((J - J.mean()) ** 2).sum()); g = gain(M); c = np.array(chance)
        R = pd.DataFrame(dict(use=name, maps=len(D), networks=k, within_10=100 * (D.abs() < np.log(1.1)).mean(), typical_miss=pct(D.abs().median()), root_mean_square=rms(D), less_than_leave_one_out=g, low=g - h, high=g + h))
        R.loc["chance"] = dict(use=name, maps=len(D), networks=k, within_10=100 * (2 * st.norm.cdf(np.log(1.1) / np.sqrt(c)) - 1).mean(), root_mean_square=100 * np.sqrt(c.mean())); res.append(R.rename_axis("rule").reset_index())
    R = pd.concat(res); R.to_csv(f"{out}/exploratory_rules_single_maps.csv", index=False, float_format="%.4g"); print("\nSingle maps"); print(R.round(1).to_string(index=False))


def other_profiles(W):
    """Does the way the profile is drawn matter? Means of ten equal groups of distance with straight lines between them, and a power of distance.
    Countries are weighted without the variance of the promise, so the first row can differ by about a point from Table 5."""
    def ten(x, e, to):
        q = np.array_split(np.argsort(x, kind="stable"), min(10, max(2, len(x) // 8))); return np.interp(np.log(to + 1), [np.log(x[i] + 1).mean() for i in q], [e[i].mean() for i in q])
    def power(x, e, to):
        lx = np.log(x + 1); b = np.polyfit(lx, np.log(e + 1e-3), 1)[0]; return np.exp(b * np.log(to + 1)) * e.mean() / np.exp(b * lx).mean()
    rows = []
    for name, f in (("rising steps", lambda x, e, to: rising(x, e, to)[0]), ("ten groups", ten), ("power of distance", power)):
        r = dict(profile=name)
        for u in USES:
            items = []
            for w in W:
                g, L, n = use(w, u), w["tests"]["leave 1 out"], w["new"]
                if g is not None:
                    v, m = g[:2]; to = w["area"]["d1"][w["reach"]] if u == "area" else n["d1"][w["far"]] if u == "remote" else n["d1"]; k = v > 0; items.append((w["net"][:2], (np.array([m * f(L["d1"].astype(float), L["e"], to.astype(float)).mean()]), np.array(["all"]), np.ones(1)), (m * v * n["e"], n["cell"], v), int(k.sum()), n["cell"][k]))
            r[u] = average(by_country(items), v="var2")["gap"]
        rows.append(r)
    R = pd.DataFrame(rows); R.to_csv(f"{out}/exploratory_rules_profiles.csv", index=False, float_format="%.4g"); print("\nThe profile drawn in three ways, gap in percent"); print(R.round(1).to_string(index=False))


def isolation(W):
    """How far are hidden stations, and places of use, from the nearest gauge that the map may use? Cumulative shares, waves weighted by new stations."""
    km = np.geomspace(1, 1000, 121); G = {"new places": lambda w: w["new"]["d1"], "most remote new places": lambda w: w["new"]["d1"][w["far"]], "whole gauged area": lambda w: w["area"]["d1"], "whole gauged area within reach": lambda w: w["area"]["d1"][w["reach"]], **{f"hidden: {t}": (lambda w, t=t: w["tests"][t]["d1"] if t in w["tests"] else np.empty(0)) for t in ("leave 1 out", "leave 3 out", "200 km blocks")}}
    R = pd.DataFrame(dict(km=km)); med = {}
    for name, f in G.items():
        q = [(f(w).astype(float), len(w["new"]["e"]) if "remote" not in name else int(w["far"].sum())) for w in W]; q = [(d, m) for d, m in q if len(d)]; d = np.concatenate([a for a, _ in q]); v = np.concatenate([np.full(len(a), m / len(a)) for a, m in q]); o = np.argsort(d); c = np.cumsum(v[o]) / v.sum(); R[name] = np.r_[0, c][np.searchsorted(d[o], km, side="right")]; med[name] = d[o][np.searchsorted(c, 0.5)]
    R.to_csv(f"{out}/exploratory_isolation.csv", index=False, float_format="%.5g"); print("\nMedian km to the nearest gauge that the map may use:", {k: round(float(v), 1) for k, v in med.items()})


if __name__ == "__main__":
    r = np.random.default_rng(1); x, e = r.random(500), r.random(500); val, k, b, size = rising(x, e, x); assert abs(val.mean() - e.mean()) < 1e-12 and np.isclose((np.bincount(k, np.full(500, 1 / 500), len(size)) / size)[b] @ e, e.mean())   # an isotonic fit keeps the mean
    W = load(); three(W); squares(W); places(W); single(W); other_profiles(W); isolation(W)
