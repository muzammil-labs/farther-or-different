"""After the opening. Two things:
1. The promises that were saved in results/c_foretold.csv before the opening, against the real error, with all waves together: leave one out as it
   is, leave one out with the ratio, and the combined way (errors of the 30 nearest hidden stations, with the ratio). Announced, without a verdict.
2. Not announced: the same by network, to see where the ratio falls short. A hint, not a test. And the new places in ten groups, for a figure.
3. Two checks that a reader asked for: the three numbers with the variogram of the map itself, and the power without the most uncertain tenth.
4. The power at the places that the rules announced (new in the rain study or not, outside North America), as verdicts.py prints it, and the share
   of new stations that are among the 35,478 of the rain study.
python temperature/explore/after_opening.py      Writes results/c_after_*.csv"""
import glob
import importlib.util
import os
import pickle
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from three_uses import load, out, two_way
from common import networks
from variograms import new_places, one_slope
sys.path.insert(0, f"{os.path.dirname(os.path.abspath(__file__))}/..")
from verdicts import of_waves
REPO = os.path.abspath(f"{os.path.dirname(os.path.abspath(__file__))}/../..")
NAME = {"USC": "US volunteers and cooperative stations", "USW": "US airports and weather offices", "USR": "US fire-weather stations", "USS": "US snow stations", "CA": "Canada", "MX": "Mexico"}


def gap(promise, W, pick):
    """ln(promise / real error) with all waves together, and a 90% interval over 3-degree cells of the new stations and over waves."""
    P = [(np.array([m * p]), np.array(["-"]), w["new"]["e"][f].astype(float), w["new"]["cell"][f].astype(str), np.ones(1), np.full(m, 1 / m)) for w, p in zip(W, promise) for f in [pick(w)] for m in [int(f.sum())] if m]; g, _, v = two_way(P); return g, 1.6448536 * np.sqrt(v), sum(len(q[2]) for q in P)


def groups(D, k=10):
    """New places in k groups of equal size by stated uncertainty, all waves together: real error over promise, with 90% intervals over 3-degree cells."""
    D = D.assign(r=np.exp(D.x)); D["g"] = pd.qcut(D.r, k, labels=False); rows = []
    for _, q in D.groupby("g"):
        y = q.e.sum() / q.base.sum(); u = ((q.e - y * q.base) / q.base.sum()).groupby(q.cell).sum(); s = np.sqrt(len(u) / (len(u) - 1) * (u ** 2).sum()) / y; rows.append(dict(x=q.r.mean(), y=y, low=y * np.exp(-1.6448536 * s), high=y * np.exp(1.6448536 * s), places=len(q)))
    b = one_slope(D)[0]; return pd.DataFrame(rows).assign(power=b, level=D.e.sum() / (D.base * D.r ** b).sum())


def places(D):
    """Power by kind of place, and the share of these stations that count in the rain study too, as new stations of any year."""
    ids = {k: g.id.values for k, (_, g, _) in networks().items()}; S = pd.read_csv(f"{REPO}/results/seal_list.csv.gz"); listed = set(zip(S.year, S.id)); D = D.assign(id=[ids[n][s] for n, s in zip(D.net, D.st)]); known = np.array([(T + 4, i) in listed for T, i in zip(D["T"], D.id)])
    spec = importlib.util.spec_from_file_location("rain_geometry", f"{REPO}/src/geometry.py"); rain = importlib.util.module_from_spec(spec); spec.loader.exec_module(rain); nets = rain.load_networks(f"{REPO}/data_meta")     # the station tables of the rain study
    count = np.concatenate([nets[os.path.basename(f).rsplit("_", 1)[0]].id.values[pickle.load(open(f, "rb"))["new"]["st"]] for f in glob.glob(f"{REPO}/data/waves/new/*.pkl")]); assert len(set(count)) == 35478; rows = []
    for name, q in (("all", D), ("on the rain study's list of new stations of that year", D[known]), ("not on that list", D[~known]), ("outside North America", D[~D.c.isin(["US", "CA", "MX"])])):
        b, s = one_slope(q); rows.append(dict(places=name, stations=len(q), among_the_35478=q.id.isin(count).mean(), power=b, low90=b - 1.6448536 * s, high90=b + 1.6448536 * s))
    return pd.DataFrame(rows)


def main():
    W = load(); F = pd.read_csv(f"{out}/c_foretold.csv").set_index(["net", "T", "use", "test"]); far, every = (lambda w: w["far"]), (lambda w: np.ones(len(w["new"]["e"]), bool)); rows = []; pct = lambda v: 100 * np.expm1(v)
    get = lambda w, use, test, column: F[column].get((w["net"], w["T"], use, test), np.nan)
    for use, pick in (("remote", far), ("all", every)):
        q = [w for w in W if pick(w).any()]
        for name, promise in (("leave one out as it is", [get(w, use, "leave 1 out", "promised") for w in q]), ("with the ratio", [get(w, use, "leave 1 out", "promised") * get(w, use, "leave 1 out", "places") / get(w, use, "leave 1 out", "hidden") for w in q]), ("combined way", [get(w, use, "combined", "promised") for w in q])):
            g, h, n = gap(promise, q, pick); rows.append(dict(places=use, way=name, stations=n, gap=pct(g), low90=pct(g - h), high90=pct(g + h)))
    A = pd.DataFrame(rows); A.to_csv(f"{out}/c_after_saved_promises.csv", index=False, float_format="%.4g"); print("Saved before the opening, against the real error, all waves together, in percent:"); print(A.round(1).to_string(index=False))
    D = new_places(W); T = groups(D); T.to_csv(f"{out}/c_after_ten_groups.csv", index=False, float_format="%.4g"); print(T.round(3).to_string(index=False)); rows = []
    for group in ("USC", "USW", "USR", "USS", "CA", "MX", "others"):
        mine = lambda w: w["net"].startswith(group) if group != "others" else not w["net"].startswith(("US", "CA", "MX")); q = [w for w in W if mine(w)]
        if not q:
            continue
        b, s = one_slope(D[D.net.isin({w["net"] for w in q})]); row = dict(group=NAME.get(group, "Other countries"), waves=len(q), new=sum(len(w["new"]["e"]) for w in q), remote=sum(int(w["far"].sum()) for w in q), power=b, power90=1.6448536 * s, km=np.median(np.concatenate([w["new"]["d1"] for w in q])))
        for use, pick in (("all", every), ("remote", far)):
            r = [w for w in q if pick(w).any()]
            for name, test in (("ratio", None), ("combined", "combined")):
                g, h, n = gap([get(w, use, test, "promised") if test else get(w, use, "leave 1 out", "promised") * get(w, use, "leave 1 out", "places") / get(w, use, "leave 1 out", "hidden") for w in r], r, pick) if r else (np.nan, np.nan, 0); row[f"{use}_{name}"], row[f"{use}_{name}_half"] = pct(g), 100 * h
        rows.append(row)
    b, s = one_slope(D[D.x < D.x.quantile(0.9)]); J, own = of_waves(W), of_waves(load("registered")); se = lambda c: (c["high90"] - c["low90"]) / 2 / 1.6448536; line = lambda name, q: dict(check=name, **{k: q[k]["value"] for k in q}, **{f"{k}_se": se(q[k]) for k in q}, foretold_remote=q["C2"]["foretold"], gap_remote=q["C2"]["gap"])
    K = pd.DataFrame([line("as registered", J), dict(check="without the most uncertain tenth", C1=b, C1_se=s), line("variogram of the map itself", own)]); K.to_csv(f"{out}/c_after_checks.csv", index=False, float_format="%.5g"); print(K.round(3).to_string(index=False)); O = places(D); O.to_csv(f"{out}/c_after_places.csv", index=False, float_format="%.4g"); print(O.round(3).to_string(index=False))
    B = pd.DataFrame(rows); B.to_csv(f"{out}/c_after_by_network.csv", index=False, float_format="%.4g"); print("\nBy network (not announced): power, and promise against the real error with the ratio and by the combined way"); print(B.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
