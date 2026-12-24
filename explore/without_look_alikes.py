"""EXPLORATORY, 24 December 2026, after a strict reader of draft 13. New stations without twins against new stations with twins, compared fairly.
The planned table (results/without_twins.csv) pools all countries within five classes of distance to the nearest open station. So wet and dry countries mix, and in the last class the
two groups lie at different distances (medians of 85 and 63 km). Here every new station without twins is compared only with new stations of the same map and the same class of
distance that have twins. Each country gets a log ratio, and the countries are averaged as in the main study, with 95% intervals that count cells and maps.
It also gives the right numbers for results/without_twins_by_country.csv, which compared sums of errors instead of means. The paper never quoted that table.
python explore/without_look_alikes.py      Writes results/exploratory_without_twins.csv"""
import os
import pickle
import sys
import numpy as np
import pandas as pd
ROOT = os.path.abspath(f"{os.path.dirname(os.path.abspath(__file__))}/.."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore"]
from gap import CELLS, LEAST
from three_uses import average, by_country
EDGES, NAMES, FEW = [0, 5, 10, 20, 50, 1e9], ["under 5 km", "5 to 10 km", "10 to 20 km", "20 to 50 km", "over 50 km"], 3


def items(W, only=None):
    """One item for each map and class of distance: errors without twins against errors with twins. A class needs three stations with twins in the same map."""
    for net, T, r, e in W:
        k = np.digitize(r["km"], EDGES[1:-1]); m = r["matched"]
        for c in range(len(NAMES)):
            a, b = (k == c) & ~m, (k == c) & m
            if a.any() and b.sum() >= FEW and only in (None, c):
                n, t = int(a.sum()), int(b.sum()); cell = r["new"]["cell"]; yield net[:2], (n * e["new"][a] / n, cell[a], np.full(n, 1 / n)), (n * e["new"][b] / t, cell[b], np.full(t, 1 / t)), n, cell[a]


if __name__ == "__main__":
    from common import networks
    W = pickle.load(open(f"{ROOT}/data/main.pkl", "rb")); P = pickle.load(open(f"{ROOT}/data/explore/targets.pkl", "rb")); km = {(w["net"], w["T"]): w["new"]["d1"].astype(float) for w in P}
    for net, T, r, e in W:
        r.setdefault("km", km.get((net, T)))
    W = [x for x in W if x[2]["km"] is not None]; assert all(len(r["km"]) == len(e["new"]) for _, _, r, e in W); rows = []
    for only, name in [(None, "all classes"), *enumerate(NAMES)]:
        i = list(items(W, only)); C = by_country(i); C = C[(C.n >= LEAST) & (C.cells >= CELLS)]
        if len(C) >= 3:
            a = average(C, 0.95, "var2") if len(C) >= 6 else dict(countries=len(C), stations=int(C.n.sum()), gap=100 * np.expm1(C.gap.mean()), low=np.nan, high=np.nan); rows.append(dict(distance=name, **a, larger_in=int((C.gap > 0).sum())))
        if only is None:
            print(C.assign(more=100 * np.expm1(C.gap)).round(3).to_string(index=False))
    R = pd.DataFrame(rows); R.to_csv(f"{ROOT}/results/exploratory_without_twins.csv", index=False, float_format="%.5g"); print(R[["distance", "countries", "stations", "gap", "low", "high", "larger_in"]].round(1).to_string(index=False))
