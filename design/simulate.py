"""Design check: real gauge locations and dates, made-up rain. No reading is opened.

Questions: do hidden twins give a gap of zero when unmeasured places are only farther away, how often is a real gap
found, and how many later stations have usable twins?"""
import argparse, time
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats as st
from geometry import WAVES, NBR, load_networks, xyz, split_wave, pool, later, twins


def krige_weights(X, target, nbr, rho=200.0, nug=0.3):
    """Ordinary kriging weights from the eight open neighbours with one fixed variogram (geometry only)."""
    P = X[nbr]
    D = np.linalg.norm(P[:, :, None] - P[:, None], axis=3)
    d0 = np.linalg.norm(P - X[target][:, None], axis=2)
    n = len(target); A = np.ones((n, NBR + 1, NBR + 1)); A[:, -1, -1] = 0
    A[:, :NBR, :NBR] = (1 - nug) * np.exp(-D / rho) + nug * np.eye(NBR)
    b = np.ones((n, NBR + 1)); b[:, :NBR] = (1 - nug) * np.exp(-d0 / rho)
    return np.linalg.solve(A, b[..., None])[:, :NBR, 0]


def sparse(w, nbr, nx):
    return sp.csr_matrix((w.ravel(), (np.repeat(np.arange(len(w)), NBR), nbr.ravel())), shape=(len(w), nx))


def prepare(nets, rng, cap_later=600, B=5):
    out, support, bal = [], [], []
    for k, g in nets.items():
        X = xyz(g.lat, g.lon); waves = []
        for T in WAVES:
            s = split_wave(g, X, T)
            if s is None:
                continue
            old, new = s
            if len(new) > cap_later:
                new = rng.choice(new, cap_later, replace=False)
            P = pool(X, old, rng, cap=1000); L = later(X, old, new)
            far = L["d1"] > np.quantile(np.exp(P["geo"][P["hidden"] == 1, 0]) - 0.5, 0.9)
            ps = rng.choice(old, max(20, len(old) // 5), replace=False)                    # placebo: old stations played as new
            rest = np.setdiff1d(old, ps); PP = LP = None
            if len(rest) >= 60:
                PP = pool(X, rest, rng, cap=1000); LP = later(X, rest, ps[:cap_later])
            row = dict(T=T, new=new, far=far, cell=np.array([f"{T}_{int(a // 3)}_{int(b // 3)}" for a, b in zip(g.lat.values[new], g.lon.values[new])]))
            for how in ("nearest distance", "surroundings"):
                t = twins(L, P, rng, B, how); u = np.unique(t[t >= 0]); ix = np.searchsorted(u, np.maximum(t, 0))
                row[how] = dict(ok=(t >= 0).sum(1) >= 3, ix=ix, use=t >= 0, st=P["station"][u], W=sparse(krige_weights(X, P["station"][u], P["nbr"][u]), P["nbr"][u], len(X)) if len(u) else None)
                ok = row[how]["ok"]; support.append((k, T, how, len(new), ok.sum(), far.sum(), (ok & far).sum()))
                for grp, m in (("all", ok), ("far", ok & far)):
                    if m.sum():
                        tw = np.nanmean(np.where((t >= 0)[m][..., None], P["geo"][np.maximum(t[m], 0)], np.nan), 1)
                        bal.append((k, T, how, grp, m.sum(), *(L["geo"][m] - tw).mean(0), *L["geo"][m].std(0)))
            row["W"] = sparse(krige_weights(X, new, L["nbr"]), L["nbr"], len(X))
            if PP is not None:
                t = twins(LP, PP, rng, B, "surroundings"); u = np.unique(t[t >= 0]); ix = np.searchsorted(u, np.maximum(t, 0)); pn = LP["station"]
                if len(u):
                    row["placebo"] = dict(ok=(t >= 0).sum(1) >= 3, ix=ix, use=t >= 0, st=PP["station"][u], W=sparse(krige_weights(X, PP["station"][u], PP["nbr"][u]), PP["nbr"][u], len(X)),
                                          new=pn, Wn=sparse(krige_weights(X, pn, LP["nbr"]), LP["nbr"], len(X)), cell=np.array([f"{T}_{int(a // 3)}_{int(b // 3)}" for a, b in zip(g.lat.values[pn], g.lon.values[pn])]))
            waves.append(row)
        if waves:
            out.append((k, k[:2], X, waves))
    f = ["near", "third", "eighth", "one_sided"]
    return (out, pd.DataFrame(support, columns=["net", "T", "match", "later", "matched", "far", "far_matched"]),
            pd.DataFrame(bal, columns=["net", "T", "match", "stations", "n", *["diff_" + a for a in f], *["sd_" + a for a in f]]))


def field(X, rng, m=250):
    def f(rho):
        w = rng.normal(size=(m, 3)) / np.sqrt(rng.chisquare(1, size=(m, 1))) / rho
        return np.sqrt(2 / m) * np.cos(X @ w.T + rng.uniform(0, 2 * np.pi, m)).sum(1)
    nug = rng.uniform(0.1, 0.5)
    y = np.sqrt(1 - nug) * f(np.exp(rng.uniform(np.log(30), np.log(600)))) + np.sqrt(nug) * rng.normal(size=len(X))
    y = y * np.exp(0.35 * f(600))                                                           # some regions are simply harder
    bad = rng.random(len(X)) < 0.005                                                        # and a few gauges are plain wrong
    return y + bad * rng.choice([-4, 4], len(X))


def country_gap(parts):
    """log ratio of later error to twin error for one country, with a variance that respects clusters of nearby stations."""
    a = np.concatenate([p[0] for p in parts]); b = np.concatenate([p[1] for p in parts]); c = np.concatenate([p[2] for p in parts])
    if len(a) < 20:
        return None
    r = a.sum() / b.sum(); u = pd.Series(a - r * b).groupby(c).sum().values; G = len(u)
    if G < 5:
        return None
    return np.log(r), G / (G - 1) * (u ** 2).sum() / a.sum() ** 2, len(a)


def overall(y, v):
    """Random-effects mean across countries with the Hartung-Knapp interval (Paule-Mandel between-country variance)."""
    k = len(y); lo, hi = 0.0, 1.0
    q = lambda t: (((y - (y / (v + t)).sum() / (1 / (v + t)).sum()) ** 2) / (v + t)).sum() - (k - 1)
    if q(0) <= 0:
        t2 = 0.0
    else:
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if q(mid) > 0 else (lo, mid)
        t2 = (lo + hi) / 2
    w = 1 / (v + t2); mu = (w * y).sum() / w.sum()
    se = np.sqrt(max(1.0, (w * (y - mu) ** 2).sum() / (k - 1)) / w.sum())
    return mu, se, np.sqrt(t2), k


def one_run(S, rng, power=1):
    res = {}
    for k, c, X, waves in S:
        y = field(X, rng)
        for w in waves:
            el = np.abs(w["W"] @ y - y[w["new"]]) ** power
            for how in ("nearest distance", "surroundings"):
                t = w[how]
                if t["W"] is None:
                    continue
                et = np.abs(t["W"] @ y - y[t["st"]]) ** power
                m = np.where(t["use"], et[t["ix"]], np.nan); ok = t["ok"]; m = np.nanmean(m[ok], 1) if ok.any() else np.array([])
                res.setdefault((how, "all"), {}).setdefault(c, []).append((el[ok], m, w["cell"][ok]))
                fa = w["far"][ok]
                if fa.any():
                    res.setdefault((how, "far"), {}).setdefault(c, []).append((el[ok][fa], m[fa], w["cell"][ok][fa]))
            if "placebo" in w:
                t = w["placebo"]; en = np.abs(t["Wn"] @ y - y[t["new"]]) ** power; et = np.abs(t["W"] @ y - y[t["st"]]) ** power
                ok = t["ok"]; m = np.nanmean(np.where(t["use"], et[t["ix"]], np.nan)[ok], 1)
                res.setdefault(("placebo", "all"), {}).setdefault(c, []).append((en[ok], m, t["cell"][ok]))
    out = {}
    for key, d in res.items():
        z = [country_gap(p) for p in d.values()]; z = [a for a in z if a]
        if len(z) >= 4:
            out[key] = overall(np.array([a[0] for a in z]) / power, np.array([a[1] for a in z]) / power ** 2)
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--meta", default="data_meta"); ap.add_argument("--runs", type=int, default=100); ap.add_argument("--out", default="design/out")
    a = ap.parse_args(); t0 = time.time(); rng = np.random.default_rng(20261223)
    import os; os.makedirs(a.out, exist_ok=True)
    S, sup, bal = prepare(load_networks(a.meta), rng); sup.to_csv(f"{a.out}/support.csv", index=False); bal.to_csv(f"{a.out}/balance.csv", index=False)
    print(f"ready in {time.time() - t0:.0f} s: {len(S)} networks, {len({s[1] for s in S})} countries, {sum(len(s[3]) for s in S)} waves, {sum(len(w['new']) for s in S for w in s[3])} later stations (at most 600 a wave)")
    g = sup.groupby("match")[["later", "matched", "far", "far_matched"]].sum(); g["share matched %"] = 100 * g.matched / g.later; g["far share matched %"] = 100 * g.far_matched / g.far; print(g.round(1).to_string())
    f = ["near", "third", "eighth", "one_sided"]
    b = bal.groupby(["match", "stations"]).apply(lambda q: pd.Series({a: np.average(q["diff_" + a], weights=q.n) / np.sqrt(np.average(q["sd_" + a] ** 2, weights=q.n)) for a in f}))
    print("balance, later minus twin, in standard deviations\n" + b.round(3).to_string())
    rows = []
    for power, name in ((1, "typical error"), (2, "RMSE")):
        runs = [one_run(S, rng, power) for _ in range(a.runs)]
        for key in runs[0]:
            r = np.array([x[key] for x in runs if key in x]); mu, se, k = r[:, 0], r[:, 1], np.median(r[:, 3]); c = st.t.ppf(.975, k - 1); c9 = st.t.ppf(.95, k - 1)
            row = {"error": name, "match": key[0], "stations": key[1], "countries": int(k), "mean gap when none %": 100 * mu.mean(), "half-width %": 100 * np.median(c * se), "false alarm %": 100 * np.mean(np.abs(mu) > c * se)}
            c2 = st.t.ppf(.9875, k - 1); row["false alarm, 97.5% interval %"] = 100 * np.mean(np.abs(mu) > c2 * se)
            for d in (.05, .10, .15, .20):
                row[f"97.5% interval finds {int(100 * d)}%"] = 100 * np.mean(mu + np.log1p(d) - c2 * se > 0)
            for d in (.05, .10, .15, .20):
                row[f"finds {int(100 * d)}%"] = 100 * np.mean(mu + np.log1p(d) - c * se > 0)
            for d in (.05, .075, .10, .15):
                row[f"rules out {100 * d:g}%"] = 100 * np.mean((mu + c9 * se < np.log1p(d)) & (mu - c9 * se > -np.log1p(d)))
            rows.append(row)
        print(name, f"{time.time() - t0:.0f} s", flush=True)
    T = pd.DataFrame(rows).round(1); T.to_csv(f"{a.out}/operating.csv", index=False); print(T.to_string(index=False))


if __name__ == "__main__":
    main()
