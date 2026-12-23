"""Does the real error grow in proportion to the uncertainty that the map states, and for which variogram? The map itself does not change here,
only what it says about its error. Two ways to choose, both blind to new stations:
  old stations   the variogram whose stated uncertainty best foretells the errors of old stations, with 1 to 20 hidden together (the predictions use it)
  registered     the one that the map uses: smallest leave-one-out error, ranges up to 450 km, nugget shares of 0.1 to 0.6
python temperature/explore/variograms.py   (after targets.py --opened)   Writes results/c_variograms*.csv"""
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))                        # some set-ups do not look beside the script
from three_uses import AIMED, BLOCKS, HIDDEN, LEAVE, USES, average, by_country, chosen_on_old_stations, load, out, parts, stated, use      # sets the path to src/
from gap import CELLS, LEAST, overall


def power_fit(e, base, x, cell, wave, m):
    """Mean error = promise * exp(a) * ratio ** b, one country. Weighted Poisson-type fit; variances count cells and waves."""
    Z = np.c_[np.ones(len(x)), x]; b = np.array([np.log((m * e).sum() / (m * base).sum()), 1.0])
    for _ in range(50):
        mu = base * np.exp(Z @ b); H = (Z * (m * mu)[:, None]).T @ Z; step = np.linalg.solve(H, Z.T @ (m * (e - mu))); b = b + step
        if np.abs(step).max() < 1e-10:
            break
    mu = base * np.exp(Z @ b); S = Z * (m * (e - mu))[:, None]; A = np.linalg.inv((Z * (m * mu)[:, None]).T @ Z)
    def meat(by):
        g = pd.DataFrame(S).groupby(by).sum().values; return len(g) / max(len(g) - 1, 1) * g.T @ g
    c = meat(cell); V = A @ (c + meat(wave) - meat([cell, wave])) @ A; V0 = A @ c @ A; return b, np.maximum(np.diag(V), np.diag(V0))


def summary(rows):
    """Average over countries, 95%."""
    b, v = (np.array([r[i] for r in rows]) for i in (0, 1)); res = []
    for j in (1, 0):
        mu, se, _, k = overall(b[:, j], v[:, j]); h = st.t.ppf(0.975, k - 1) * se; res += [mu, mu - h, mu + h]
    return dict(power=res[0], power_low=res[1], power_high=res[2], level=100 * np.expm1(res[3]), level_low=100 * np.expm1(res[4]), level_high=100 * np.expm1(res[5]), countries=k)


def new_places(W):
    """One row for each new station: its error e, leave-one-out's promise for its wave (base), and x, the logarithm of the stated uncertainty there
    over the mean at the hidden stations."""
    return pd.concat([pd.DataFrame(dict(c=w["net"][:2], net=w["net"], T=w["T"], st=w["new"]["st"], wave=f"{w['net']}{w['T']}", cell=w["new"]["cell"], e=w["new"]["e"], base=w["tests"]["leave 1 out"]["e"].mean(), x=np.log(w["new"]["u"] / w["tests"]["leave 1 out"]["u"].mean()))) for w in W], ignore_index=True)


def growth(D):
    """For each country that counts: real error = promise x exp(level) x (ratio of uncertainties) ** power. Returns names and (coefficients, variances)."""
    ok = [(c, q) for c, q in D.groupby("c") if len(q) >= LEAST and q.cell.nunique() >= CELLS]; return [c for c, _ in ok], [power_fit(q.e.values.astype(float), q.base.values, q.x.values, q.cell.values, q.wave.values, np.ones(len(q))) for _, q in ok]


def one_slope(D):
    """One power for all countries, each with a level of its own, and its standard error. Variances count cells and waves. D: from new_places."""
    c, names = pd.factorize(D.c); Z = np.c_[np.eye(len(names))[c], D.x]; e, base = D.e.values.astype(float), D.base.values; b = np.r_[np.log(np.bincount(c, e) / np.bincount(c, base)), 1.0]
    for _ in range(50):
        m = base * np.exp(Z @ b); step = np.linalg.solve((Z * m[:, None]).T @ Z, Z.T @ (e - m)); b = b + step
        if np.abs(step).max() < 1e-9:
            break
    m = base * np.exp(Z @ b); S = Z * (e - m)[:, None]; A = np.linalg.inv((Z * m[:, None]).T @ Z)
    def meat(by):
        k = pd.factorize(by)[0]; n = k.max() + 1; g = np.stack([np.bincount(k, v, n) for v in S.T], 1); return n / max(n - 1, 1) * g.T @ g
    C = meat(D.cell.values); V = A @ (C + meat(D.wave.values) - meat((D.cell + "|" + D.wave).values)) @ A; return b[-1], np.sqrt(max(V[-1, -1], (A @ C @ A)[-1, -1]))


def new_stations(W, save=None):
    """Real error of each new station against leave-one-out's promise times (stated uncertainty there over that at hidden stations) ** b."""
    names, rows = growth(new_places(W))
    if save:
        pd.DataFrame(dict(country=names, power=[b[1] for b, _ in rows], standard_error=[np.sqrt(v[1]) for _, v in rows], level=[100 * np.expm1(b[0]) for b, _ in rows])).to_csv(save, index=False, float_format="%.4g")
    return summary(rows)


def old_stations(W):
    """The same fit on old stations, 1 to 20 hidden together. Each wave counts by its new stations, as everywhere."""
    D = []
    for w in W:
        T = [w["tests"][t] for t in HIDDEN if t in w["tests"]]; L = w["tests"]["leave 1 out"]; k = sum(len(t["e"]) for t in T); D.append(pd.DataFrame(dict(c=w["net"][:2], wave=f"{w['net']}{w['T']}", cell=np.concatenate([t["cell"] for t in T]), e=np.concatenate([t["e"] for t in T]), base=L["e"].mean(), x=np.log(np.concatenate([t["u"] for t in T]) / L["u"].mean()), m=len(w["new"]["e"]) / k)))
    D = pd.concat(D); return summary([power_fit(q.e.values, q.base.values, q.x.values, q.cell.values, q.wave.values, q.m.values) for _, q in D.groupby("c")])


def cases(W):
    """The 48 cases of Figure 5a: gap against rule."""
    g, x = [], []
    for name in USES:
        for t in LEAVE + BLOCKS + AIMED:
            items, iso = [], []
            for w in W:
                k = use(w, name); q = w["aim"].get(name, {}).get(t) if t in AIMED else w["tests"].get(t)
                if k is None or q is None or not len(q["e"]) or not np.isfinite(q["w"]).all():
                    continue
                v, m, u = k[:3]; n = w["new"]; keep = v > 0; items.append((w["net"][:2], parts(q["e"], q["w"], q["cell"], m), parts(n["e"], v, n["cell"], m), int(keep.sum()), n["cell"][keep])); iso.append((w["net"][:2], m, np.log(q["w"] @ q["u"] / u)))
            R = by_country(items); I = pd.DataFrame(iso, columns=["country", "m", "rule"]); R = R.merge(I.groupby("country")[["m", "rule"]].apply(lambda q: np.average(q.rule, weights=q.m)).rename("rule").reset_index(), on="country"); a = average(R, v="var2"); k = R[(R.n >= LEAST) & (R.cells >= CELLS)]; w2 = 1 / (k.var2 + (a["spread"] / 100) ** 2); g.append(np.log1p(a["gap"] / 100)); x.append(np.average(k.rule, weights=w2) if len(k) else np.nan)
    g, x = np.array(g), np.array(x); g, x = g[np.isfinite(x)], x[np.isfinite(x)]; r = 100 * np.abs(g - x); return dict(cases=len(g), slope=(g * x).sum() / (x ** 2).sum(), typical_miss=np.sqrt((r ** 2).mean()), largest_miss=r.max())


if __name__ == "__main__":
    rows = []
    for how in ("old stations", "registered", (150.0, 0.3)):
        W = load(how); o, n = old_stations(W), new_stations(W, f"{out}/c_variograms_by_country.csv" if how == "old stations" else None); rows.append(dict(chosen=how if isinstance(how, str) else "one for all: 150 km, 0.3", **{f"old_{k}": o[k] for k in ("power", "power_low", "power_high")}, **{f"new_{k}": v for k, v in n.items()}, **cases(W))); print(rows[-1])
        if how == "old stations":
            V = pd.DataFrame([dict(net=w["net"], T=w["T"], range_km=w["v"][0], nugget=w["v"][1]) for w in W]); V.to_csv(f"{out}/c_variograms_chosen.csv", index=False); print(V.groupby("range_km").nugget.agg(["size", "median"]).to_string()); print(V.nugget.value_counts(normalize=True).sort_index().round(2).to_dict())
    R = pd.DataFrame(rows); R.to_csv(f"{out}/c_variograms.csv", index=False, float_format="%.4g"); print(R.round(2).T.to_string())
    # does the way of choosing on old stations matter?
    W, rows = load("registered"), []
    for name, kw in (("1 to 20 hidden together", {}), ("1 to 40", dict(hidden=LEAVE)), ("1 to 4", dict(hidden=LEAVE[:4])), ("one station", dict(hidden=LEAVE[:1])), ("1 to 20, score for normal errors", dict(normal=True))):
        for w in W:
            w["v"] = chosen_on_old_stations(w, **kw)
            for q in (w["new"], w["area"], *w["tests"].values(), *(x for a in w["aim"].values() for x in a.values())):
                q["u"] = stated(q, w["v"])
        rows.append(dict(chosen_with=name, **new_stations(W), **cases(W)))
    R = pd.DataFrame(rows); R.to_csv(f"{out}/c_variograms_criteria.csv", index=False, float_format="%.4g"); print(R.round(2).to_string(index=False))
