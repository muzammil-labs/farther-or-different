"""EXPLORATORY, written after the true errors were opened and after an independent review. The random forest of the planned secondary
analysis, judged for three uses of a map. Its errors are the saved ones; the folds are drawn again as in src/secondary.py, to learn how
far each hidden station was from the nearest training station. Ten random folds are then also weighted towards the places of use, which
gives target weighting for a model that states no uncertainty of its own.
python explore/forest_uses.py   (after explore/targets.py)   Writes results/exploratory_uses_forest.csv"""
import os
import pickle
import sys
from multiprocessing import Pool
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore"]
from common import SEED, has_total, networks
from geometry import split_wave
from maptests import block_of, rake
from three_uses import USES, average, by_country, load, parts, pct
FOLDS = ("ten random folds", "ten folds of blocks")


def one(job):
    net, T, area = job; i, g, X = networks()[net]; z = g.elev.values.astype(float); f = f"{ROOT}/data/runB/forest/{net}_{T}.pkl"; saved = pickle.load(open(f, "rb")) if os.path.exists(f) else None
    if saved is None:
        return None
    r, e = saved; rng = np.random.default_rng([SEED, i, T]); old, new = split_wave(g, X, T, "new", None, has_total(g, T) & ~np.isnan(z)); assert len(e["new"]) == len(new); rng.integers(2 ** 31); b = block_of(g.lat.values[old], g.lon.values[old]); size = np.zeros(10); fold = np.empty(len(old), int)
    for u in rng.permutation(np.unique(b)):
        k = int(size.argmin()); fold[b == u] = k; size[k] += (b == u).sum()
    tree = cKDTree(X[old]); (d1, d8) = tree.query(X[new], k=[1, 8])[0].T; own = tree.query(X[old], k=2)[0][:, 1]; far = d1 > np.quantile(own, 0.9); A = tree.query(area, k=[1, 8])[0]; reach = (A[:, 0] <= d1.max()) & (A[:, 1] <= d8.max()); out = []; n = len(new); v_area = rake([d1, d8], [A[reach, 0], A[reach, 1]], 5 if n >= 50 else 3) if reach.any() else None
    for name, h in zip(FOLDS, (rng.permutation(len(old)) % 10, fold)):
        used = np.array([(h != k).sum() >= 40 for k in range(10)])[h]; x = e["tests"][name]; assert len(x) == used.sum(), (net, T, name, len(x), used.sum()); c = r["tests"][name]["cell"]; d = np.full(len(old), np.nan)
        for k in np.unique(h[used]):
            d[h == k] = cKDTree(X[old[h != k]]).query(X[old[h == k]])[0]
        d = d[used]; o = old[used]; even = np.ones(len(x)) / max(len(x), 1)
        for use in USES:
            v = np.full(n, 1 / n) if use == "all" else (far / far.sum() if far.any() else None) if use == "remote" else v_area
            if v is None or not len(x):
                continue
            keep = v > 0; m = int(keep.sum()) if use == "remote" else n; real = parts(e["new"].astype(float), v, r["new"]["cell"], m); w = {name: even}
            if name == FOLDS[0]:
                w["ten random folds, weighted"] = rake([d], [A[reach, 0]]) if use == "area" else rake([d, z[o]], [d1[keep], z[new][keep]])
            for t, q in w.items():
                if np.isfinite(q).all():
                    out.append((use, t, (net[:2], parts(x.astype(float), q, c, m), real, int(keep.sum()), r["new"]["cell"][keep])))
    return out


if __name__ == "__main__":
    W = load()
    with Pool(2) as pool:
        R = [q for o in pool.imap_unordered(one, [(w["net"], w["T"], w["places"][1]) for w in W], chunksize=2) if o for q in o]
    rows = [dict(use=u, test=t, **average(by_country([q[2] for q in R if q[0] == u and q[1] == t]), v="var2")) for u in USES for t in (*FOLDS, "ten random folds, weighted")]
    T = pd.DataFrame(rows); T.to_csv(f"{ROOT}/results/exploratory_uses_forest.csv", index=False, float_format="%.5g"); print(T.assign(text=[f"{g:+.0f} ({a:+.0f}, {b:+.0f})" for g, a, b in zip(T.gap, T.low, T.high)]).pivot(index="test", columns="use", values="text")[list(USES)].to_string())
