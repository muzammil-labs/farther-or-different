"""What is left for a temperature study once incomplete years are gone, and how many new thermometers get look-alikes. Station lists only: a
random part of the station-years is dropped, as many as had no full year of rain (new stations keep 56%, old ones 75%). No temperature is read.
python design/run_c/look_alikes.py      Writes design/run_c/look_alikes.csv, one row for each random draw"""
import os
import sys
from multiprocessing import Pool
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from from_the_lists import NETS                                                      # sets the path to src/
from gap import CELLS, LEAST, prepare_wave
from geometry import WAVES, surroundings, xyz
KEEP_OLD, KEEP_NEW, DRAWS = 0.75, 0.56, 5
PLACES = {k: (i, g, xyz(g.lat, g.lon)) for i, (k, g) in enumerate(sorted(NETS.items())) if len(g) >= 52}


def around(X, q):
    d = np.linalg.norm(X[q["nbr"]] - X[q["st"]][:, None], axis=2); return surroundings(X, X[q["st"]], d, q["nbr"])


def one(job):
    draw, net, T = job; i, g, X = PLACES[net]; opened, closed = g["first"].values, g["last"].values; rng = np.random.default_rng([5, draw, i, T]); valid = (closed >= T + 4) & (rng.random(len(g)) < np.where(opened <= T, KEEP_OLD, KEEP_NEW))
    r = prepare_wave(g, X, T, np.random.default_rng([6, i, T]), "new", valid=valid, lean=True)
    if r is None:
        return None
    G = around(X, r["new"]); D = pd.DataFrame(dict(draw=draw, country=net[:2], net=net, T=T, cell=r["new"]["cell"], far=r["far"], matched=r["matched"])); m = r["matched"]
    for k in ("remote", "hidden"):
        d = np.full(G.shape, np.nan)
        if r[k]:
            d[m] = around(X, r[k])[r[k]["ix"]].mean(1) - G[m]
        D[[f"{k}{j}" for j in range(4)]] = d
    D[[f"own{j}" for j in range(4)]] = G; return D


def main():
    with Pool(2) as p:
        D = pd.concat([x for x in p.imap_unordered(one, [(d, n, T) for d in range(1, DRAWS + 1) for n in PLACES for T in WAVES], chunksize=2) if x is not None], ignore_index=True)
    rows = []
    for d, q in D.groupby("draw"):
        m = q[q.matched]; count = lambda q: q.groupby("country").cell.agg(["size", "nunique"]); enough = lambda c, need: int(((c["size"] >= need) & (c["nunique"] >= CELLS)).sum()); a, b, f = count(q), count(m), count(q[q.far])
        rows.append(dict(draw=d, new_stations=len(q), waves=q.groupby(["net", "T"]).ngroups, with_look_alikes=100 * q.matched.mean(), remote_with_look_alikes=100 * q[q.far].matched.mean(), worst_difference=max(abs(m[f"{k}{j}"].mean() / m[f"own{j}"].std()) for k in ("remote", "hidden") for j in range(4)),
                         **{f"{name}_{need}": enough(c, need) for name, c in (("tests", a), ("look_alikes", b), ("most_remote", f)) for need in (LEAST, 10)}))
    R = pd.DataFrame(rows); R.to_csv(f"{HERE}/look_alikes.csv", index=False, float_format="%.3g"); print(R.round(3).T.to_string())
    print("countries with 20 or more new stations in 5 cells, in how many of the draws:", D.groupby(["draw", "country"]).cell.agg(["size", "nunique"]).pipe(lambda c: c[(c["size"] >= LEAST) & (c["nunique"] >= CELLS)]).groupby("country").size().to_dict())
    print("the same for new stations with look-alikes:", D[D.matched].groupby(["draw", "country"]).cell.agg(["size", "nunique"]).pipe(lambda c: c[(c["size"] >= LEAST) & (c["nunique"] >= CELLS)]).groupby("country").size().to_dict())


if __name__ == "__main__":
    main()
