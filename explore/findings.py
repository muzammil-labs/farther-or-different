"""EXPLORATORY, written after the true errors were opened. None of this was planned.
1. One rule for all tests: a test's gap against how uncertain the map says it is at the hidden stations, compared with the new places.
2. How many stations to leave out.   3. Do 90% error bars hold at new places?   4. A promise for each place instead of one per map.
Anything that has to be set (the exponent) comes from old stations only.   python explore/findings.py   (after explore/stations.py)"""
import os
import pickle
import sys
import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.spatial import cKDTree
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, f"{ROOT}/src")
from common import least, networks
from gap import CELLS, LEVEL_TESTS, conclude, overall, ratio
from maptests import TESTS

W = pickle.load(open(f"{ROOT}/data/explore/stations.pkl", "rb")); C = pd.read_csv(f"{ROOT}/results/countries_new.csv", index_col="country"); GOOD = list(C.index[C.tests]); pct = lambda v: 100 * np.expm1(v)
LEAVE = [f"leave {m} out" for m in (1, 2, 3, 4, 6, 8, 12, 20, 40)]; BLOCKS = [f"{k} km blocks" for k in (50, 100, 200, 400)]; out = f"{ROOT}/results"
cells = lambda w, s: np.array([w["cell"][int(i)] for i in s])


def aimed():
    """Distance matching and target weighting aimed at the remote new stations only, from stage 7."""
    T = {}
    for w in W:
        f = f"{ROOT}/data/runB/remote/{w['net']}_{w['T']}.pkl"; q = pickle.load(open(f, "rb")) if os.path.exists(f) else None
        if q:
            T[w["net"], w["T"]] = {t: (q[1]["tests"][t], q[0]["tests"][t]["w"], q[0]["tests"][t]["cell"]) for t in ("distance matching", "target weighting")}
    return T


AIMED = aimed()


def settings(far):
    """Gap of every setting by country, with its variance, and the log ratio of the map's stated uncertainty (hidden against new)."""
    rows = []
    for t in LEAVE + BLOCKS + ["distance matching", "target weighting"]:
        by = {}
        for w in W:
            n = w["new"]; k = w["far"] if far else np.ones(len(n["e"]), bool); q = w["tests"].get(t); m = int(k.sum())
            if w["net"][:2] not in GOOD or not m or q is None or not len(q["e"]):
                continue
            real = np.abs(n["e"][k]).astype(float); e, ww, c, u = np.abs(q["e"]).astype(float), q["w"], cells(w, q["st"]), np.nan
            if far and t in ("distance matching", "target weighting"):
                e, ww, c = AIMED[w["net"], w["T"]][t]
            elif np.isfinite(ww).all():
                u = np.log((ww * q["s"]).sum() / n["s"][k].mean())
            if np.isfinite(ww).all():
                by.setdefault(w["net"][:2], []).append(((m * ww * e, m * ww * (ww @ e), c), (real, np.full(m, real.mean()), cells(w, n["st"][k])), u, m))
        for c, v in by.items():
            test, real = (tuple(np.concatenate(x) for x in zip(*[q[i] for q in v])) for i in (0, 1))
            if len(real[0]) >= least() and len(np.unique(real[2])) >= CELLS:
                rows.append((t, c, *ratio(test, real), len(real[0]), np.average([q[2] for q in v], weights=[q[3] for q in v])))
    return pd.DataFrame(rows, columns=["setting", "country", "gap", "var", "n", "uncertainty"])


def one_rule():
    tab, per = [], []
    for far in (False, True):
        R = settings(far); per.append(R.assign(target="remote" if far else "all"))
        for t, q in R.groupby("setting", sort=False):
            c = conclude(q.gap.values, q["var"].values, LEVEL_TESTS); mu, se, tau, k = overall(q.gap.values, q["var"].values); tab.append(dict(target="remote" if far else "all", setting=t, countries=k, uncertainty=np.average(q.uncertainty, weights=1 / (q["var"] + tau ** 2)), gap=c["mean"], low=c["low"], high=c["high"], spread=tau))
    T, P = pd.DataFrame(tab), pd.concat(per); T.assign(uncertainty_pct=pct(T.uncertainty), gap_pct=pct(T.gap), low_pct=pct(T.low), high_pct=pct(T.high)).to_csv(f"{out}/exploratory_one_rule.csv", index=False, float_format="%.5g"); q = T[T.uncertainty.notna()]
    slope = (q.uncertainty * q.gap).sum() / (q.uncertainty ** 2).sum(); free = np.polyfit(q.uncertainty, q.gap, 1); b = P[(P.target == "all") & P.uncertainty.notna()].groupby("country").apply(lambda q: pd.Series(np.r_[np.polyfit(q.uncertainty, q.gap, 1), np.corrcoef(q.uncertainty, q.gap)[0, 1]], ["slope", "at_zero", "corr"]))
    b.to_csv(f"{out}/exploratory_one_rule_by_country.csv", float_format="%.4g")
    print(f"1. {len(q)} settings: slope through zero {slope:.2f}, free line {free[0]:.2f} and {pct(free[1]):+.1f}% at zero, correlation {np.corrcoef(q.uncertainty, q.gap)[0, 1]:.4f}, largest miss {100 * np.abs(q.gap - slope * q.uncertainty).max():.1f}%; in single countries correlation {b['corr'].min():.2f} to {b['corr'].max():.2f}, slope median {b.slope.median():.2f}")
    for far in ("all", "remote"):
        m = T[(T.target == far) & T.setting.str.startswith("leave")]; x = [int(s.split()[1]) for s in m.setting]; print(f"2. {far}: right when about {np.exp(np.interp(0, m.gap, np.log(x))):.1f} stations are left out;", ", ".join(f"{a}: {pct(g):+.0f}%" for a, g in zip(x, m.gap)))
    return T


def exponents():
    """How fast the error grows with the map's stated uncertainty: from hidden old stations only."""
    rows = [dict(c=w["net"][:2], m=t, n=len(w["new"]["e"]), a=np.log(np.abs(q["e"]).mean()), b=np.log(q["s"].mean())) for w in W if w["net"][:2] in GOOD for t in LEAVE[:-1] if (q := w["tests"].get(t))]
    D = pd.DataFrame(rows); D = D.assign(a=D.a * D.n, b=D.b * D.n).groupby(["c", "m"])[["n", "a", "b"]].sum(); D = D[["a", "b"]].div(D.n, axis=0).reset_index(); return D.groupby("c").apply(lambda q: np.polyfit(q["b"], q["a"], 1)[0])


def upper(x, w, p):
    o = np.argsort(x); s = np.cumsum(w[o]); return x[o][min(np.searchsorted(s, p * s[-1]), len(x) - 1)]


def error_bars(B, p=0.90):
    """Share of new stations inside an interval that holds for the share p of hidden stations."""
    res = []
    for far in (False, True):
        rows = []
        for w in W:
            c, n = w["net"][:2], w["new"]; k = w["far"] if far else np.ones(len(n["e"]), bool)
            if c not in GOOD or not k.any():
                continue
            e, s, r = np.abs(n["e"][k]), n["s"][k], dict(c=c, n=int(k.sum()))
            for t in TESTS:
                q = w["tests"][{"leave one out": "leave 1 out", "leave three out": "leave 3 out"}.get(t, t)] if {"leave one out": "leave 1 out", "leave three out": "leave 3 out"}.get(t, t) in w["tests"] else None
                x, ww = (AIMED[w["net"], w["T"]][t][:2] if far and t in ("distance matching", "target weighting") else (np.abs(q["e"]), q["w"])) if q is not None else ([], [])
                if len(x) and np.isfinite(ww).all():
                    h = upper(np.asarray(x), ww, p); r[t], r[t + "|n"], r[t + "|width"] = int((e <= h).sum()), len(e), h * len(e)
            q = w["tests"]["leave 1 out"]; h = upper(np.abs(q["e"]) / q["s"] ** B[c], q["w"], p) * s ** B[c]; t = "leave one out, scaled"; r[t], r[t + "|n"], r[t + "|width"] = int((e <= h).sum()), len(e), h.sum(); rows.append(r)
        g = pd.DataFrame(rows).groupby("c").sum(); g = g[g.n >= least()]
        for t in (*TESTS, "leave one out, scaled"):
            v = g[t] / g[t + "|n"]; res.append(dict(target="remote" if far else "all", test=t, countries=len(v), inside=100 * v.mean(), half=100 * st.t.ppf(0.975, len(v) - 1) * v.std() / np.sqrt(len(v)), lowest=100 * v.min(), pooled=100 * g[t].sum() / g[t + "|n"].sum(), width=(g[t + "|width"] / g[t + "|n"]).mean() / (g["leave one out|width"] / g["leave one out|n"]).mean()))
    R = pd.DataFrame(res); R.to_csv(f"{out}/exploratory_error_bars.csv", index=False, float_format="%.4g"); print("3. Share inside a 90% interval:"); print(R.pivot(index="test", columns="target", values="inside").loc[[*TESTS, "leave one out, scaled"]].round(1).to_string()); return R


def local(B, near=30):
    """One promise per place: errors of the 30 nearest hidden stations, scaled by the map's stated uncertainty. Against one number per map."""
    D = []
    for w in W:
        c = w["net"][:2]
        if c not in GOOD:
            continue
        X = networks()[w["net"]][2]; L, n = w["tests"]["leave 1 out"], w["new"]; e = np.abs(L["e"]).astype(float); z = e / L["s"].astype(float) ** B[c]; s = n["s"].astype(float) ** B[c]; i = cKDTree(X[L["st"]]).query(X[n["st"]], k=min(near, len(e)))[1]
        D.append(pd.DataFrame({"c": c, "net": w["net"], "T": w["T"], "cell": cells(w, n["st"]), "real": np.abs(n["e"]).astype(float), "far": w["far"], "one number": e.mean(), "uncertainty": z.mean() * s, "nearby errors": e[i].mean(1), "both": z[i].mean(1) * s}))
    D = pd.concat(D, ignore_index=True); rows = []; loss = lambda q, j: np.mean(np.log(q[j]) + q.real / q[j])
    for j in ("one number", "uncertainty", "nearby errors", "both"):
        r = dict(promise=j)
        for lab, d in (("all", D), ("remote", D[D.far])):
            y, v = [], []
            for c, q in d.groupby("c"):
                if len(q) >= least() and q.cell.nunique() >= CELLS:
                    a, b = ratio((q[j].values, np.full(len(q), q[j].mean()), q.cell.values), (q.real.values, np.full(len(q), q.real.mean()), q.cell.values)); y.append(a); v.append(b)
            m = conclude(np.array(y), np.array(v), LEVEL_TESTS); r |= {f"{lab}_gap": pct(m["mean"]), f"{lab}_low": pct(m["low"]), f"{lab}_high": pct(m["high"]), f"{lab}_spread": 100 * m["spread"]}
        k = D.groupby(["net", "T"])[j].rank(pct=True, method="first"); hi, lo = D[k > 0.8], D[k <= 0.2]; gain = D.groupby("c").apply(lambda q: loss(q, "one number") - loss(q, j))
        rows.append(r | dict(promised_top_to_bottom=hi[j].mean() / lo[j].mean(), real_top_to_bottom=hi.real.mean() / lo.real.mean() if j != "one number" else np.nan, better_countries=int((gain > 0).sum()), gain=gain.mean()))
    R = pd.DataFrame(rows); R.to_csv(f"{out}/exploratory_local.csv", index=False, float_format="%.4g"); q = D.assign(tenth=pd.qcut(D["both"], 10, labels=False) + 1).groupby("tenth").agg(stations=("real", "size"), promised=("both", "mean"), real=("real", "mean"), se=("real", "sem")); q.to_csv(f"{out}/exploratory_local_tenths.csv", float_format="%.4g")
    print("4. One promise per place:"); print(R.round(2).T.to_string()); return R


if __name__ == "__main__":
    B = exponents(); B.rename("exponent").to_csv(f"{out}/exploratory_exponents.csv", float_format="%.3g"); print("exponent, from old stations only:", B.round(2).to_dict(), "median", round(B.median(), 2)); one_rule(); error_bars(B); local(B)
