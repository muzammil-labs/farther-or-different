"""Stage 2. Chooses stations, test neighbours and twins for every network and wave, from places, dates and day counts.
No temperature is read.   python temperature/src/prepare.py"""
import os
import pickle
import sys
import time
from multiprocessing import Pool
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import KINDS, ROOT, SEED, has_total, least, networks, saved, waves_of
from gap import CELLS, LEAST, prepare_wave
from geometry import WAVES, surroundings

MEASURES = ["1st neighbour", "3rd neighbour", "8th neighbour", "one-sidedness"]
REMOTE = [0, 5, 10, 20, 50, 1e9]                                # km to the nearest open station


def one_wave(job):
    kind, net, T = job; path = f"{ROOT}/data/waves/{kind}/{net}_{T}.pkl"
    if not os.path.exists(path):
        i, g, X = networks()[net]
        row = prepare_wave(g, X, T, np.random.default_rng([SEED, i, T]), kind, valid=has_total(g, T), cap_test=3000, lean=True)
        if row is None:
            return 0
        pickle.dump(row, open(path + ".part", "wb")); os.replace(path + ".part", path)
    return 1


def around(X, q):
    """Surroundings of a group's stations, worked out again from their saved neighbours."""
    d = np.linalg.norm(X[q["nbr"]] - X[q["st"]][:, None], axis=2)
    return surroundings(X, X[q["st"]], d, q["nbr"]), d[:, 0]


def describe(kind):
    """One line per new station: country, wave, cell, distance, whether matched, and how far its twins are from it on each measure."""
    out, used = [], {"remote": [], "hidden": []}
    for net, T in waves_of(kind):
        X = networks()[net][2]; r = saved(kind, net, T); G, d1 = around(X, r["new"]); D = {k: np.full(G.shape, np.nan) for k in used}
        for k in used:
            if r[k]:
                D[k][r["matched"]] = around(X, r[k])[0][r[k]["ix"]].mean(1) - G[r["matched"]]; used[k] += [(net, T, s) for s in r[k]["st"]]
        out.append(pd.DataFrame({"country": net[:2], "net": net, "T": T, "st": r["new"]["st"], "cell": r["new"]["cell"], "km": d1, "far": r["far"], "matched": r["matched"],
                                 **{f"self_{j}": G[:, j] for j in range(4)}, **{f"{k}_{j}": D[k][:, j] for k in used for j in range(4)}}))
    return pd.concat(out, ignore_index=True), used


def balance(N):
    """Mean difference between twins and new stations, in standard deviations of the matched new stations."""
    M = N[N.matched]
    return pd.DataFrame([dict(twin=k, measure=MEASURES[j], difference=M[f"{k}_{j}"].mean() / M[f"self_{j}"].std()) for k in ("remote", "hidden") for j in range(4)])


def per_country(N, need=LEAST):
    G = N.groupby("country"); M = N[N.matched].groupby("country")
    C = pd.DataFrame(dict(waves=G.apply(lambda q: q.groupby(["net", "T"]).ngroups), new=G.size(), cells=G.cell.nunique(), matched=M.size(), matched_cells=M.cell.nunique())).fillna(0).astype(int)
    C["tests"] = (C.new >= need) & (C.cells >= CELLS); C["groups"] = (C.matched >= need) & (C.matched_cells >= CELLS)
    return C.sort_values("new", ascending=False)


def main():
    t0 = time.time(); jobs = [(k, n, T) for k in KINDS for n, (_, g, _) in networks().items() if len(g) >= 52 for T in WAVES]      # a wave needs 40 old and 12 new
    for k in KINDS:
        os.makedirs(f"{ROOT}/data/waves/{k}", exist_ok=True)
    with Pool(2) as pool:
        list(pool.imap_unordered(one_wave, jobs, chunksize=1))
    rows = []
    for kind in KINDS:
        N, used = describe(kind); C, B = per_country(N), balance(N); C.to_csv(f"{ROOT}/results/countries_{kind}.csv"); need = least()      # `new` comes first and decides
        if need != LEAST:
            C = per_country(N, need); C.to_csv(f"{ROOT}/results/countries_{kind}.csv")
        B.round(4).to_csv(f"{ROOT}/results/balance_{kind}.csv", index=False)
        N[["country", "net", "T", "cell", "km", "far", "matched"]].groupby(["country", "net", "T"]).agg(new=("km", "size"), km=("km", "median"), far=("far", "sum"), matched=("matched", "sum")).round(2).to_csv(f"{ROOT}/results/waves_{kind}.csv")
        worst = max((B.difference.abs().max(), "all countries"), *((balance(q).difference.abs().max(), c) for c, q in N[N.country.isin(C.index[C.groups])].groupby("country"))) if C.groups.any() else (np.nan, "")
        rows.append(dict(kind=kind, networks=N.net.nunique(), countries=N.country.nunique(), waves=N.groupby(["net", "T"]).ngroups, stations=len(N), twice=int(N.duplicated(["net", "st"]).sum()) if kind != "placebo" else "", for_tests=int(C.tests.sum()), for_groups=int(C.groups.sum()),
                         matched=round(100 * N.matched.mean(), 1), matched_far=round(100 * N[N.far].matched.mean(), 1), worst_balance=round(B.difference.abs().max(), 3), worst_country=f"{worst[0]:.2f} {worst[1]}",
                         remote_twins=len(set(used["remote"])), hidden_twins=len(set(used["hidden"]))))
        if kind == "new":
            by = N.groupby(pd.cut(N.km, REMOTE, labels=["under 5", "5-10", "10-20", "20-50", "over 50 km"]), observed=True).matched.agg(["size", "mean"]); by["mean"] = (100 * by["mean"]).round(1); first = (by, C)
    S = pd.DataFrame(rows).set_index("kind"); S.to_csv(f"{ROOT}/results/prepare.csv"); first[0].to_csv(f"{ROOT}/results/matched_by_distance.csv")
    print(S.T.to_string()); print("new stations and % matched, by distance to the nearest open one:", "; ".join(f"{i}: {int(a)} ({b}%)" for i, a, b in first[0].itertuples()))
    print(f"a country needs {need} new stations in {CELLS} cells; {time.time() - t0:.0f} s"); assert S.worst_balance.loc["new"] < 0.1, "twins do not match their new stations: stop"


if __name__ == "__main__":
    main()
