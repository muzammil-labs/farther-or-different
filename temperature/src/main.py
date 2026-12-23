"""Stage 6. Checks the gate, the commit and all checksums, opens the sealed temperatures once, and writes the main outcomes.
python temperature/src/main.py --rehearse   does the same on made-up temperature in which new places are 15% harder, and opens nothing
python temperature/src/main.py --open       the real run"""
import argparse
import os
import pickle
import sys
import time
from multiprocessing import Pool
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ROOT, networks, saved, waves_of
from gap import promised
from maptests import TESTS
from opened import HARDER, made_up, open_seal, overall_table, per_country, reading, temperature
from trend import errors


def one_wave(job):
    net, T, rehearse = job; i, g, X = networks()[net]; r = saved("new", net, T); y = made_up(net) if rehearse else temperature(g, T); e = errors(r, y, X, g, r["old"])
    if rehearse:
        e["new"] = e["new"] * HARDER[0]
    assert all(np.isfinite(v).all() for v in (e["new"], e["remote"], e["hidden"], *e["tests"].values()))
    d = np.linalg.norm(X[r["new"]["nbr"][:, 0]] - X[r["new"]["st"]], axis=1); slim = lambda q: q and {k: q[k] for k in ("st", "cell", "ix", "w") if k in q}
    return net, T, dict(matched=r["matched"], far=r["far"], km=d, tests={k: slim(q) for k, q in r["tests"].items()}, **{k: slim(r[k]) for k in ("new", "remote", "hidden")}), e


def main():
    ap = argparse.ArgumentParser(); way = ap.add_mutually_exclusive_group(required=True); way.add_argument("--rehearse", action="store_true"); way.add_argument("--open", action="store_true"); a = ap.parse_args(); t0 = time.time()
    out, keep = (f"{ROOT}/data/rehearsal", f"{ROOT}/data/rehearsal/main.pkl") if a.rehearse else (f"{ROOT}/results", f"{ROOT}/data/main.pkl"); os.makedirs(out, exist_ok=True)
    if a.open and not os.path.exists(f"{ROOT}/results/opened.json"):  # once; a second run uses the opened copy
        open_seal()
    with Pool(2) as pool:
        W = pool.map(one_wave, [(n, T, a.rehearse) for n, T in waves_of("new")], chunksize=1)
    pickle.dump(W, open(keep, "wb")); by = {}
    for net, T, r, e in W:
        by.setdefault(net[:2], []).append((r, e))
    B = pd.DataFrame([dict(country=n[:2], net=n, T=T, new_stations=len(e["new"]), real=e["new"].mean(), **{t: r["tests"][t]["w"] @ e["tests"][t] if len(e["tests"][t]) else np.nan for t in TESTS}) for n, T, r, e in W])
    if a.open:                                                      # the promises must be the ones saved before the seal was opened
        P = pd.read_csv(f"{ROOT}/results/promises.csv").pivot(index=["net", "T"], columns="test", values="promised").loc[list(zip(B.net, B["T"])), list(TESTS)].values
        assert np.nanmax(np.abs(P / B[list(TESTS)].values - 1)) < 1e-4 and (np.isnan(P) == B[list(TESTS)].isna().values).all(), "these are not the saved promises"
    R = per_country(by, TESTS)
    for c, waves in by.items():                                     # the shared table code gives what the frozen code gives
        for t, v in promised(waves).items():
            assert np.allclose(R[(R.country == c) & (R.name == t)][["gap", "var", "n", "cells"]].values[0], v)
    M = overall_table(R); B.to_csv(f"{out}/main_by_wave.csv", index=False, float_format="%.6g"); R.to_csv(f"{out}/main_by_country.csv", index=False, float_format="%.6g"); M.to_csv(f"{out}/main.csv", index=False, float_format="%.5g")
    for _, m in M.iterrows():
        print(f"{m['name']:18s} {m.gap:+6.1f}% ({m.low:+.1f} to {m.high:+.1f})  {m.verdict}; {m.countries} countries, spread {m.spread:.0f}%, one more country {m.next_low:+.0f} to {m.next_high:+.0f}%")
    print("Reading of the look-alikes:", reading(M)); print(f"{len(B)} waves, {B.new_stations.sum()} new stations; {time.time() - t0:.0f} s" + ("  [REHEARSAL on made-up temperature]" if a.rehearse else ""))


if __name__ == "__main__":
    main()
