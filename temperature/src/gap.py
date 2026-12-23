"""The map, its errors, and what is concluded. The design check and the real analysis both run this code."""
import numpy as np
import pandas as pd
from scipy import stats as st
from geometry import NK, WITHIN, MIN_OLD, MIN_NEW, split_wave, candidates, targets, twins
from maptests import TESTS, five_tests

VARIOGRAMS = [(r, g) for r in (50.0, 150.0, 450.0) for g in (0.1, 0.3, 0.6)]       # range in km, nugget share
PAIRS = {"new vs remote": ("new", "remote"), "new vs hidden": ("new", "hidden"), "remote vs hidden": ("remote", "hidden")}
LEAST, CELLS, COUNTRIES = 10, 5, 6                       # new stations and 3-degree cells a country needs; countries a verdict needs
LEVEL_TESTS, LEVEL_PAIRS, LIMIT = 0.99, 1 - 0.05 / 3, np.log(1.1)                  # five tests and three pairs, each family at 5%


def weights(X, target, nbr, which=VARIOGRAMS):
    """Ordinary kriging weights of the 16 nearest open stations, for each of the 9 variograms or only for `which`."""
    P = X[nbr]; n = len(target)
    D = np.linalg.norm(P[:, :, None] - P[:, None], axis=3); d0 = np.linalg.norm(P - X[target][:, None], axis=2)
    out = np.empty((len(which), n, NK), np.float32)
    for c, (r, g) in enumerate(which):
        A = np.ones((n, NK + 1, NK + 1)); A[:, -1, -1] = 0
        A[:, :NK, :NK] = (1 - g) * np.exp(-D / r) + g * np.eye(NK)
        b = np.ones((n, NK + 1)); b[:, :NK] = (1 - g) * np.exp(-d0 / r)
        out[c] = np.linalg.solve(A, b[..., None])[:, :NK, 0]
    return out


def bundle(X, g, station, nbr, lean=False):
    cell = np.array([f"{int(a // 3)}_{int(b // 3)}" for a, b in zip(g.lat.values[station], g.lon.values[station])])
    return dict(st=station, nbr=nbr, W=None if lean else weights(X, station, nbr), cell=cell)


def prepare_wave(g, X, T, rng, kind="new", valid=None, cap=None, cap_remote=None, cap_hidden=None, cap_test=3000, within=WITHIN, min_old=MIN_OLD, min_new=MIN_NEW, lean=False):
    """Stations, tests, twins and map weights for one network and cut-off year. No reading is needed. `lean` leaves the weights to `errors`."""
    s = split_wave(g, X, T, kind, rng, valid, min_old, min_new)
    if s is None:
        return None
    old, new = s
    if cap and len(new) > cap:
        new = rng.choice(new, cap, replace=False)
    L = targets(X, old, new); row = dict(T=T, old=old, new=bundle(X, g, new, L["nbr"], lean), tests={})
    for name, (S, nbr, w) in five_tests(X, g, old, new, L["d1"], rng, cap_test).items():
        row["tests"][name] = dict(bundle(X, g, S, nbr, lean) if name != "target weighting" else row["tests"]["leave one out"], w=w)
    P = candidates(X, old, rng, cap_remote, cap_hidden); t = {k: twins(L, P[k], X, within) for k in P}
    row["matched"] = (t["remote"][:, 0] >= 0) & (t["hidden"][:, 0] >= 0)
    row["far"] = L["d1"] > np.quantile(np.exp(P["remote"]["geo"][:, 0]) - 0.5, 0.9)
    for k, v in t.items():
        v = v[row["matched"]]; u, ix = np.unique(v, return_inverse=True)
        row[k] = dict(bundle(X, g, P[k]["station"][u], P[k]["nbr"][u], lean), ix=ix.reshape(v.shape), m=P[k]["m"][u]) if len(u) else None
    return row


def errors(row, y, X=None):
    """Absolute errors of the map at new stations, twins and test stations. The variogram is chosen by leaving out up to 200 old stations.
    X, the places, is needed only for a row prepared with `lean`."""
    def e(q, c, k=None):
        W = q["W"][c][:k] if q["W"] is not None else weights(X, q["st"][:k], q["nbr"][:k], [VARIOGRAMS[c]])[0]
        return np.abs((W * y[q["nbr"][:k]]).sum(1) - y[q["st"][:k]])
    loo = row["tests"]["leave one out"]; c = int(np.argmin([np.mean(e(loo, i, 200) ** 2) for i in range(len(VARIOGRAMS))]))
    out = {k: e(row[k], c) if row[k] else np.empty(0) for k in ("new", "remote", "hidden")}
    out["tests"] = {k: e(q, c) for k, q in row["tests"].items() if k != "target weighting"}; out["tests"]["target weighting"] = out["tests"]["leave one out"]
    return out


def ratio(a, b):
    """ln(total a / total b), with a variance that allows for nearby stations (3-degree cells). a, b: (weighted errors, their expected parts, cells)."""
    A, B = a[0].sum(), b[0].sum()
    u = pd.Series((a[0] - a[1]) / A).groupby(a[2]).sum().sub(pd.Series((b[0] - b[1]) / B).groupby(b[2]).sum(), fill_value=0).values
    return np.log(A / B), len(u) / max(len(u) - 1, 1) * (u ** 2).sum()


def promised(waves):
    """One country, from (row, errors) of its waves: ln(promised / real mean error) for each test, at all new stations."""
    out = {}
    for t in TESTS:
        test, real = [], []
        for r, e in waves:
            x, w, n = e["tests"][t], r["tests"][t]["w"], len(e["new"])
            if len(x):                                              # a block test needs 16 stations outside the block
                test.append((n * w * x, n * w * (w @ x), r["tests"][t]["cell"])); real.append((e["new"], np.full(n, e["new"].mean()), r["new"]["cell"]))
        if test:
            test, real = (tuple(np.concatenate(v) for v in zip(*q)) for q in (test, real))
            out[t] = (*ratio(test, real), len(real[0]), len(np.unique(real[2])))
    return out


def three_groups(waves, far=False):
    """One country: the three log ratios of mean error between new stations, remote twins and hidden twins. None without matched stations."""
    z = {k: [] for k in ("new", "remote", "hidden")}
    for r, e in waves:
        keep = r["matched"] & (r["far"] | (not far)); k2 = keep[r["matched"]]
        if keep.any():
            z["new"].append((e["new"][keep], np.ones(keep.sum()), r["new"]["cell"][keep]))
            for k in ("remote", "hidden"):
                ix = r[k]["ix"][k2]; z[k].append((e[k], np.bincount(ix.ravel(), minlength=len(e[k])) / ix.shape[1], r[k]["cell"]))
    if not z["new"]:
        return None
    z = {k: [np.concatenate(v) for v in zip(*q)] for k, q in z.items()}; n = len(z["new"][0])
    p = {k: (e * w, w * (e * w).sum() / n, c) for k, (e, w, c) in z.items()}
    return {name: (*ratio(p[a], p[b]), n, len(np.unique(z["new"][2]))) for name, (a, b) in PAIRS.items()}


def overall(y, v):
    """Random-effects mean (Paule-Mandel) with the Hartung-Knapp standard error, never smaller than the plain one."""
    k = len(y); lo, hi = 0.0, 1.0
    q = lambda t: (((y - (y / (v + t)).sum() / (1 / (v + t)).sum()) ** 2) / (v + t)).sum() - (k - 1)
    if q(0) <= 0:
        t2 = 0.0
    else:
        for _ in range(50):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if q(mid) > 0 else (lo, mid)
        t2 = (lo + hi) / 2
    w = 1 / (v + t2); mu = (w * y).sum() / w.sum()
    return mu, np.sqrt(max(1.0, (w * (y - mu) ** 2).sum() / (k - 1)) / w.sum()), np.sqrt(t2), k


def conclude(y, v, level):
    """Average over countries, its interval, the verdict, and the interval for one more country."""
    if len(y) < COUNTRIES:
        return dict(countries=len(y), verdict="not enough data")
    mu, se, tau, k = overall(np.asarray(y), np.asarray(v)); wide, narrow = st.t.ppf((1 + level) / 2, k - 1) * se, st.t.ppf(0.95, k - 1) * se
    differs, same = abs(mu) > wide, abs(mu) + narrow < LIMIT; more = st.t.ppf((1 + level) / 2, k - 2) * np.hypot(se, tau)
    verdict = {(True, True): "different by less than 10%", (True, False): "different", (False, True): "same", (False, False): "unclear"}[differs, same]
    return dict(countries=k, mean=mu, low=mu - wide, high=mu + wide, spread=tau, next_low=mu - more, next_high=mu + more, verdict=verdict, direction=int(np.sign(mu)))


def gate(placebo_test, placebo_twins):
    """Sealed values may be opened only if both true-zero placebo gaps have a 95% interval that includes zero, or are below 2%."""
    ok = []
    for y, v in (placebo_test, placebo_twins):
        r = conclude(y, v, 0.95); ok.append(r["verdict"] != "not enough data" and (r["low"] <= 0 <= r["high"] or abs(r["mean"]) < np.log(1.02)))
    return all(ok)
