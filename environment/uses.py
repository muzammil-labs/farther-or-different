"""What the fold tests of environment/forest.py promise against the real error at new stations, for the three uses of a map in explore/three_uses.py.
Same averages over countries, same intervals. For the map with kriged residuals also what the ratio of stated uncertainties foretells.
python environment/uses.py          all open waves since 1956. Writes environment/results/*.csv, among them expectations.csv:
what became of each expectation of PLAN-E.md
python environment/uses.py squares  the same for root mean square errors, added after the first look. Writes environment/results/squares.csv"""
import os
import pickle
import sys
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/.."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore", HERE]
import common
import three_uses as u3
from forest import HIDDEN, PLACES, RANGES, krige
from maptests import rake
from scipy.spatial import cKDTree
MAPS, USES = ("forest", "kriged"), u3.USES; METHODS = ("random", "weighting", "matching", "blocks", "environment", "free", "nearby"); out = f"{HERE}/results"


def stated(q, v):
    r, n = v; return np.sqrt(np.maximum(1 - (1 - n) * q["a"][:, RANGES.index(r)].astype(float) + n * q["q"], 1e-9))


def chosen(e):
    """The variogram whose stated uncertainty best foretells the errors on the residuals when 1 to 20 old stations are hidden (as in three_uses.py)."""
    T = [e["free"]["left_out"][m] for m in HIDDEN if m in e["free"]["left_out"]]; x = np.concatenate([t["e"] for t in T]); score = {}
    for v in ((r, g) for r in u3.RANGES for g in u3.NUGGETS):
        s = np.concatenate([stated(t, v) for t in T]); score[v] = np.log((x / s).mean()) + np.log(s).mean()
    return min(score, key=score.get)


def load(W=None):
    """The waves of the study with the errors of both environmental maps beside them."""
    keep = []
    for w in W or u3.load():
        f = f"{PLACES}/waves/{w['net']}_{w['T']}.pkl"
        if os.path.exists(f):
            e = pickle.load(open(f, "rb")); _, g, X = common.networks()[w["net"]]; cell = np.array([f"{int(a // 3)}_{int(b // 3)}" for a, b in zip(g.lat, g.lon)]); assert (e["new"]["st"] == w["new"]["st"]).all(); e["cell"], e["height"] = cell, g.elev.fillna(g.elev.median()).values; e["choice"] = chosen(e); L = w["places"][1]; old = e["folds"]["random"]["st"]; k = len(X); q = krige(np.r_[X, L], np.zeros(k + len(L)), k + np.arange(len(L)), old[cKDTree(X[old]).query(L, k=16)[1]], e["v"]); e["area"], e["X"] = stated(q, e["choice"]), X
            e["new"]["u"] = stated(e["new"], e["choice"]); e["free"]["left_out"][1]["u"] = stated(e["free"]["left_out"][1], e["choice"]); w["env"] = e; keep.append(w)
            for q in e["folds"].values():
                q["u"] = stated(q, e["choice"])
    return keep


def test_of(w, use, method, map_):
    """Errors at hidden stations, their weights and cells, and the stated uncertainty there. None if the method cannot be used."""
    e, n = w["env"], w["new"]
    if method == "free":
        q = e["free"]; L = q["left_out"][1]; x = q["forest"] if map_ == "forest" else L["e"]; return x, np.full(len(x), 1 / len(x)), e["cell"][q["st"]], L["u"]
    q = e["folds"].get({"weighting": "random", "matching": "matching, remote" if use == "remote" else "matching"}.get(method, method)); f = w["far"] if use == "remote" else np.ones(len(w["far"]), bool)
    if q is None or not len(q["st"]) or (method == "matching" and use == "area"):
        return None
    v = np.full(len(q["st"]), 1 / len(q["st"]))
    if method == "weighting":
        z = e["height"]; v = rake([q["d1"].astype(float)], [w["area"]["d1"][w["reach"]].astype(float)]) if use == "area" else rake([q["d1"].astype(float), z[q["st"]]], [n["d1"][f].astype(float), z[n["st"]][f]])
    return (q[map_], v, e["cell"][q["st"]], q["u"]) if np.isfinite(v).all() else None


def nearby(w, use, map_, v):
    """The promise of the 30 nearest hidden stations for every place of use, from the random folds. For the map with kriged residuals each error is
    divided by the uncertainty stated there and multiplied by that at the place, as in the paper. Mean, or one value for each new station."""
    e = w["env"]; q = e["folds"]["random"]; k = map_ == "kriged"; z = q[map_] / q["u"] if k else q[map_].astype(float); to, u = (w["places"][1][w["reach"]], e["area"][w["reach"]]) if use == "area" else (e["X"][w["new"]["st"]], e["new"]["u"]); p = z[cKDTree(e["X"][q["st"]]).query(to, k=min(u3.NEAR, len(z)))[1]].mean(1) * (u if k else 1)
    return (np.full(1, p.mean()), np.ones(1), np.array(["all"]), None) if use == "area" else (p, v, w["new"]["cell"], None)


def compare(W, power=1, maps=(*MAPS, "rain kriged"), methods=METHODS):
    """Gaps by country and on average. power=2 compares root mean square errors instead of mean errors (added after the first look)."""
    rows, per = [], []
    for map_ in maps:
        for use in USES:
            for method in methods if map_ in MAPS else ("leave 1 out", "200 km blocks", "distance matching", "target weighting"):
                items, rule = [], []
                for w in W:
                    g = u3.use(w, use)
                    if g is None:
                        continue
                    v, m = g[:2]; n = w["new"]; keep = v > 0
                    if map_ in MAPS:
                        t = test_of(w, use, method, map_) if method != "nearby" else nearby(w, use, map_, v)
                        if t is None:
                            continue
                        x, q, c, s = t; real, places = w["env"]["new"][map_], v @ w["env"]["new"]["u"] if use != "area" else w["env"]["area"][w["reach"]].mean(); rule.append((w["net"][:2], m, 0.0 if s is None else np.log(q @ s / places)))
                    else:
                        t = w["aim"].get(use, {}).get(method) if method in u3.AIMED else w["tests"].get(method)
                        if t is None or not np.isfinite(t["w"]).all():
                            continue
                        x, q, c, real = t["e"], t["w"], t["cell"], n["e"]; rule.append((w["net"][:2], m, np.log(q @ t["u"] / g[2])))
                    items.append((w["net"][:2], u3.parts(x.astype(float) ** power, q, c, m), u3.parts(real.astype(float) ** power, v, n["cell"], m), int(keep.sum()), n["cell"][keep]))
                if not items:
                    continue
                R = u3.by_country(items); R[["gap", "var", "var2"]] /= [power, power ** 2, power ** 2]; I = pd.DataFrame(rule, columns=["country", "m", "rule"]); R = R.merge(I.groupby("country")[["m", "rule"]].apply(lambda q: np.average(q["rule"], weights=q.m)).rename("rule").reset_index(), on="country"); per.append(R.assign(map=map_, use=use, method=method)); a = u3.average(R, v="var2"); k = R[(R.n >= u3.LEAST) & (R.cells >= u3.CELLS)]; rows.append(dict(map=map_, use=use, method=method, **a, rule=u3.pct(np.average(k["rule"], weights=1 / (k.var2 + (a["spread"] / 100) ** 2)))))
    return pd.DataFrame(rows), pd.concat(per)


def foretold(P):
    """Gap minus what the ratio foretells, country by country, for the map with kriged residuals: is the ratio right within 10%?"""
    return pd.DataFrame([dict(use=u, method=m, **u3.average(q.assign(gap=q.gap - q["rule"]), v="var2")) for (u, m), q in P[P["map"] == "kriged"].groupby(["use", "method"], sort=False)])


def accuracy(W):
    """Real error of both maps against that of plain kriging at the same new stations, by country and averaged: negative means a better map."""
    rows, per = [], []
    for map_ in MAPS:
        for use in USES:
            items = []
            for w in W:
                g = u3.use(w, use); n = w["new"]
                if g is not None:
                    v, m = g[:2]; keep = v > 0; items.append((w["net"][:2], u3.parts(w["env"]["new"][map_].astype(float), v, n["cell"], m), u3.parts(n["e"].astype(float), v, n["cell"], m), int(keep.sum()), n["cell"][keep]))
            R = u3.by_country(items); per.append(R.assign(map=map_, use=use)); rows.append(dict(map=map_, use=use, **u3.average(R, v="var2")))
    return pd.DataFrame(rows), pd.concat(per)


def expectations(R, F, A):
    """E1 to E6 of PLAN-E.md: what each says, and yes, no or unclear for each part."""
    g = R.set_index(["map", "use", "method"]); f = F.set_index(["use", "method"]); a = A.set_index(["map", "use"]); right = lambda q: "yes" if q.verdict in ("same", "different by less than 10%") else "no" if q.verdict == "different" else "unclear"; sign = lambda q, d: "yes" if q.verdict.startswith("different") and q.direction == d else "no" if q.verdict in ("same", "different", "different by less than 10%") else "unclear"; out = []
    for m in MAPS:
        out += [("E1", m, "random folds right where stations opened later", right(g.loc[(m, "all", "random")]))] + [("E2", m, f"{t} folds too gloomy there", sign(g.loc[(m, "all", t)], 1)) for t in ("blocks", "environment")] + [("E3", m, f"{t} right there", right(g.loc[(m, "all", t)])) for t in ("matching", "weighting")] + [("E4", m, "random folds too hopeful at the most remote places", sign(g.loc[(m, "remote", "random")], -1)), ("E6", m, "smaller real error than plain kriging at the most remote places", sign(a.loc[(m, "remote")], -1))] + [("E7", m, f"errors of nearby stations right, {u}", right(g.loc[(m, u, "nearby")])) for u in ("all", "area")]
    out += [("E5", "kriged", f"ratio foretells the gap of random folds, {u}", right(f.loc[(u, "random")])) for u in ("all", "area")]; return pd.DataFrame(out, columns=["expectation", "map", "says", "outcome"]).sort_values(["expectation", "map"], kind="stable")


if __name__ == "__main__" and "squares" in sys.argv[1:]:
    R, _ = compare(load(), 2, MAPS, ("random", "weighting", "matching", "blocks", "environment", "free")); R.to_csv(f"{out}/squares.csv", index=False, float_format="%.6g"); print("Root mean square errors"); print(R[["map", "use", "method", "gap", "low", "high", "verdict"]].round(1).to_string(index=False)); sys.exit()


if __name__ == "__main__":
    W = load(); os.makedirs(out, exist_ok=True); print(len(W), "waves,", sum(len(w["far"]) for w in W), "new stations"); R, P = compare(W); F, (A, B) = foretold(P), accuracy(W); X = expectations(R, F, A)
    for name, q in dict(uses=R, by_country=P, foretold=F, accuracy=A, accuracy_by_country=B, expectations=X).items():
        q.to_csv(f"{out}/{name}.csv", index=False, float_format="%.6g")
    show = lambda q: q.assign(text=[f"{g:+.0f} ({a:+.0f}, {b:+.0f})" for g, a, b in zip(q.gap, q.low, q.high)])
    for m, q in R.groupby("map", sort=False):
        print(f"\n{m}: gap in percent with 99% interval [ratio foretells]"); q = show(q); print(q.assign(text=[f"{t} [{r:+.0f}]" for t, r in zip(q.text, q["rule"])]).pivot(index="method", columns="use", values="text").reindex(list(dict.fromkeys(q.method)))[list(USES)].to_string())
    print("\nGap minus what the ratio foretells, map with kriged residuals: 90% intervals"); print(F.assign(text=[f"{g:+.0f} ({a:+.0f}, {b:+.0f}) {v}" for g, a, b, v in zip(F.gap, F.low90, F.high90, F.verdict)]).pivot(index="method", columns="use", values="text").reindex([m for m in METHODS])[list(USES)].to_string())
    print("\nReal error against plain kriging at the same places, in percent, 99% intervals"); print(show(A).pivot(index="map", columns="use", values="text")[list(USES)].to_string()); print(); print(X.to_string(index=False))
