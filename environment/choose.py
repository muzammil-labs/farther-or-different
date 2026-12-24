"""Tests are also used to choose between maps. Plain kriging of rain under the very same folds: how much better or worse than kriging does each fold
test promise the two environmental maps to be, and how much were they at the new stations? Thought of after the first look, so exploratory.
python environment/choose.py      (after environment/forest.py)   Writes environment/results/choose.csv"""
import os
import pickle
import sys
from multiprocessing import Pool
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/.."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore", HERE]
import opened
import three_uses as u3
from forest import PLACES, krige
from gap import VARIOGRAMS
from geometry import NK
from scipy.spatial import cKDTree
from unlike import again
MAPS, FOLDS = ("forest", "kriged"), ("random", "matching", "blocks", "environment")


def one(job):
    """Errors of plain kriging at the hidden stations of each fold test, with the variogram of the main study, beside those of the two maps."""
    net, T, c = job; e, g, X, old, O, N, F = again(net, T); y = opened.rain(g, T); out = {}; cell = np.array([f"{int(a // 3)}_{int(b // 3)}" for a, b in zip(g.lat.values[old], g.lon.values[old])])
    for name in FOLDS:
        f, x = F[name], np.full(len(old), np.nan)
        for k in np.unique(f[f >= 0]):
            h, train = old[f == k], old[f != k]; x[f == k] = np.abs(krige(X, y, h, train[cKDTree(X[train]).query(X[h], k=NK)[1]], VARIOGRAMS[c])["value"] - y[h])
        ok = f >= 0; out[name] = dict(cell=cell[ok], plain=x[ok], **{m: e["folds"][name][m].astype(float) for m in MAPS})
    return net, T, out


if __name__ == "__main__":
    W = [w for w in u3.load() if os.path.exists(f"{PLACES}/waves/{w['net']}_{w['T']}.pkl")]
    with Pool(2) as pool:
        H = {(n, T): q for n, T, q in pool.map(one, [(w["net"], w["T"], w["c"]) for w in W], chunksize=1)}
    A = pd.read_csv(f"{HERE}/results/accuracy.csv"); rows = [dict(map=r.map, what=f"found, {r.use}", countries=r.countries, gap=r.gap, low=r.low, high=r.high) for r in A.itertuples()]
    for m in MAPS:
        for name in FOLDS:
            items = []
            for w in W:
                q, n = H[w["net"], w["T"]][name], len(w["far"]); v = np.full(len(q["plain"]), 1 / len(q["plain"])); items.append((w["net"][:2], u3.parts(q[m], v, q["cell"], n), u3.parts(q["plain"], v, q["cell"], n), n, w["new"]["cell"]))
            a = u3.average(u3.by_country(items), v="var2"); rows.append(dict(map=m, what=f"promised by {name}", **{k: a[k] for k in ("countries", "gap", "low", "high")}))
    R = pd.DataFrame(rows).sort_values("map", kind="stable"); R.to_csv(f"{HERE}/results/choose.csv", index=False, float_format="%.6g"); print("Error against plain kriging in percent, 99% intervals"); print(R.round(1).to_string(index=False))
