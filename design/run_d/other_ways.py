"""After the opening, and not announced in the rules: what other ways of correcting leave one out would have promised in 2024 and 2025. All of them
were public before these years were read (EXPLORE.md, commit faceac8 of 23 December 2026).
Then what a reader asked for: the three numbers with the variogram of the map itself, the power without the most uncertain tenth, all five methods
of the rain study against what the ratio foretells for them, and how many different stations the two years hold.
python design/run_d/other_ways.py      Writes other_ways.csv, other_checks.csv, five_methods.csv and stations.csv in design/run_d/results/now/"""
import os
import pickle
import sys
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import next_year as n
from other_rules import rules
FIVE = ("leave 1 out", "leave 3 out", "200 km blocks", "distance matching", "target weighting")
NAMES = {"leave one out": "leave one out as it is", "ratio": "with the ratio", "30 nearest": "errors of the 30 nearest stations", "ratio, 30 nearest": "30 nearest, with the ratio (the combined way)"}


def five_methods(W):
    """Promise of each method against the real error, and what the ratio foretells for it, all waves together, as found() and foretold() do it."""
    rows = []
    for use, pick in (("remote", lambda w: w["far"]), ("all", lambda w: np.ones(len(w["new"]["e"]), bool))):
        for t in FIVE:
            P, up, down = [], 0.0, 0.0
            for w in W:
                q = w["tests"].get(t) if t in w["tests"] else w["aim"].get(use, {}).get(t); new, f = w["new"], pick(w); m = int(f.sum())
                if m:
                    e, cell = np.abs(q["e"]).astype(float), np.array([w["cell"][int(s)] for s in q["st"]]); P.append((*n.parts(e, q["w"], cell, m)[:2], *n.parts(new["e"][f], np.full(m, 1 / m), new["cell"][f], m)[:2], q["w"], np.full(m, 1 / m))); up += m * (q["w"] @ e); down += m * (q["w"] @ e) * new["u"][f].mean() / (q["w"] @ n.stated(q, w["v"]))
            g, _, v = n.two_way(P); half = 1.6448536 * np.sqrt(v); rows.append(dict(places=use, method=t, foretold=100 * (up / down - 1), found=100 * np.expm1(g), low90=100 * np.expm1(g - half), high90=100 * np.expm1(g + half)))
    return pd.DataFrame(rows)


def count(W):
    """Different stations behind the new ones of both years, and how many of them are among the 35,478 of the rain study, as new stations of 2023."""
    nets = n.common.networks(); seen = np.concatenate([nets[net][1].id.values[pickle.load(open(f"{n.REPO}/data/waves/new/{net}_2019.pkl", "rb"))["new"]["st"]] for net in nets if os.path.exists(f"{n.REPO}/data/waves/new/{net}_2019.pkl")]); D = pd.concat([pd.DataFrame(dict(id=nets[w["net"]][1].id.values[w["new"]["st"]], year=w["T"] + 4, far=w["far"])) for w in W]); D["seen"] = D.id.isin(seen); row = lambda name, q: dict(places=name, values=len(q), stations=q.id.nunique(), in_both_years=int((q.id.value_counts() > 1).sum()), new_in_the_rain_study=q[q.seen].id.nunique()); return pd.DataFrame([row("all", D), row("remote", D[D.far])])


def main():
    n.here(); W = [w for T in n.ROUNDS["now"] for w in n.state(T, True)]; rows = []
    for place, pick in (("most remote", lambda w: w["far"]), ("all new places", lambda w: np.ones(len(w["new"]["e"]), bool))):
        P = []
        for w in W:
            f = pick(w); m = int(f.sum())
            if m:
                R = rules(w, (w["places"][0][f], w["new"]["d1"][f].astype(float), w["new"]["u"][f].astype(float)), np.full(m, 1 / m)); P.append(dict(T=w["T"], m=m, real=w["new"]["e"][f].mean(), **{k: R[k][0].mean() for k in NAMES}))
        P = pd.DataFrame(P); gap = lambda q, k: 100 * ((q.m * q[k]).sum() / (q.m * q.real).sum() - 1)
        for k, name in NAMES.items():
            rows.append(dict(places=place, way=name, both_years=gap(P, k), y2024=gap(P[P["T"] == 2020], k), y2025=gap(P[P["T"] == 2021], k)))
    D = pd.DataFrame(rows); D.to_csv(f"{HERE}/results/now/other_ways.csv", index=False, float_format="%.4g"); print("Promise against the real error, in percent:"); print(D.round(1).to_string(index=False))
    ratio = lambda w: w["new"]["u"] / w["tests"]["leave 1 out"]["u"].mean(); most = np.quantile(np.concatenate([ratio(w) for w in W]), 0.9); less = []
    for w in W:
        k = ratio(w) < most; less.append(dict(w, new={a: v[k] if isinstance(v, np.ndarray) and len(v) == len(k) else v for a, v in w["new"].items()}, far=w["far"][k]))
    rows = [dict(check="as registered", **n.found(W))]; b, s = n.slope(less); rows.append(dict(check="without the most uncertain tenth", D1=b, D1_se=s)); own = [n.finish(w, n.VARIOGRAMS[w["c"]]) for w in W]; rows.append(dict(check="variogram of the map itself", **n.found(own)))
    C = pd.DataFrame(rows); C.to_csv(f"{HERE}/results/now/other_checks.csv", index=False, float_format="%.5g"); print(C[["check", "D1", "D1_se", "foretold_remote", "gap_remote", "D2", "D3", "D3_se"]].round(3).to_string(index=False)); F = five_methods([n.finish(w) for w in W]); F.to_csv(f"{HERE}/results/now/five_methods.csv", index=False, float_format="%.4g"); print(F.round(1).to_string(index=False)); S = count(W); S.to_csv(f"{HERE}/results/now/stations.csv", index=False); print(S.to_string(index=False))


if __name__ == "__main__":
    main()
