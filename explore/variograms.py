"""EXPLORATORY, written after the true errors were opened and after an audit of explore/. Which variogram makes a map state its uncertainty
well? The map itself does not change here, only what it says about its error. Three ways to choose, two of them blind to new stations:
  old stations   the variogram whose stated uncertainty best foretells the errors of old stations, with 1 to 20 hidden together (used in the paper)
  registered     the one that the registered map uses: smallest leave-one-out error, ranges up to 450 km, nugget shares of 0.1 to 0.6
  first found    ranges of 450 to 4,050 km and nugget shares of 0.02 to 0.3, picked after the opening because the power came out at 1
Our first text credited the long ranges. The audit showed that the small nugget share does it, and long ranges alone make things worse.
python explore/variograms.py   (after explore/targets.py)   Writes results/exploratory_variograms*.csv"""
import numpy as np
import pandas as pd
from scipy import stats as st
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


def new_stations(W, save=None):
    """Real error of each new station against leave-one-out's promise times (stated uncertainty there over that at hidden stations) ** b."""
    D = pd.concat([pd.DataFrame(dict(c=w["net"][:2], wave=f"{w['net']}{w['T']}", cell=w["new"]["cell"], e=w["new"]["e"], base=w["tests"]["leave 1 out"]["e"].mean(), x=np.log(w["new"]["u"] / w["tests"]["leave 1 out"]["u"].mean()))) for w in W]); rows, names = [], []
    for c, q in D.groupby("c"):
        if len(q) >= LEAST and q.cell.nunique() >= CELLS:
            rows.append(power_fit(q.e.values, q.base.values, q.x.values, q.cell.values, q.wave.values, np.ones(len(q)))); names.append(c)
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
            R = by_country(items); I = pd.DataFrame(iso, columns=["country", "m", "rule"]); R = R.merge(I.groupby("country")[["m", "rule"]].apply(lambda q: np.average(q.rule, weights=q.m)).rename("rule").reset_index(), on="country"); a = average(R, v="var2"); k = R[(R.n >= LEAST) & (R.cells >= CELLS)]; w2 = 1 / (k.var2 + (a["spread"] / 100) ** 2); g.append(np.log1p(a["gap"] / 100)); x.append(np.average(k.rule, weights=w2))
    g, x = np.array(g), np.array(x); r = 100 * np.abs(g - x); return dict(cases=len(g), slope=(g * x).sum() / (x ** 2).sum(), typical_miss=np.sqrt((r ** 2).mean()), largest_miss=r.max())


if __name__ == "__main__":
    rows = []
    for how in ("old stations", "registered", "first found", (150.0, 0.3)):
        W = load(how); o, n = old_stations(W), new_stations(W, f"{out}/exploratory_variograms_by_country.csv" if how == "old stations" else None); rows.append(dict(chosen=how if isinstance(how, str) else "one for all: 150 km, 0.3", **{f"old_{k}": o[k] for k in ("power", "power_low", "power_high")}, **{f"new_{k}": v for k, v in n.items()}, **cases(W))); print(rows[-1])
        if how == "old stations":
            V = pd.DataFrame([dict(net=w["net"], T=w["T"], range_km=w["v"][0], nugget=w["v"][1]) for w in W]); V.to_csv(f"{out}/exploratory_variograms_chosen.csv", index=False); print(V.groupby("range_km").nugget.agg(["size", "median"]).to_string()); print(V.nugget.value_counts(normalize=True).sort_index().round(2).to_dict())
    R = pd.DataFrame(rows); R.to_csv(f"{out}/exploratory_variograms.csv", index=False, float_format="%.4g"); print(R.round(2).T.to_string())
    # does the way of choosing on old stations matter?
    W, rows = load("registered"), []
    for name, kw in (("1 to 20 hidden together", {}), ("1 to 40", dict(hidden=LEAVE)), ("1 to 4", dict(hidden=LEAVE[:4])), ("one station", dict(hidden=LEAVE[:1])), ("1 to 20, score for normal errors", dict(normal=True))):
        for w in W:
            w["v"] = chosen_on_old_stations(w, **kw)
            for q in (w["new"], w["area"], *w["tests"].values(), *(x for a in w["aim"].values() for x in a.values())):
                q["u"] = stated(q, w["v"])
        rows.append(dict(chosen_with=name, **new_stations(W), **cases(W)))
    R = pd.DataFrame(rows); R.to_csv(f"{out}/exploratory_variograms_criteria.csv", index=False, float_format="%.4g"); print(R.round(2).to_string(index=False))
