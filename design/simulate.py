"""Design check: real gauge places and dates, made-up rain. No reading is opened.
  plain    a new place is only farther away; difficulty varies by region
  sparse   places with few gauges are harder to map (up to 45%), whether their gauge is old or new"""
import argparse
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from geometry import WAVES, WITHIN, load_networks, xyz
from gap import CELLS, LEAST, LEVEL_PAIRS, LEVEL_TESTS, prepare_wave, errors, promised, three_groups, conclude


def field(X, rng, hard, m=250):
    def f(rho):
        w = rng.normal(size=(m, 3)) / np.sqrt(rng.chisquare(1, size=(m, 1))) / rho
        return np.sqrt(2 / m) * np.cos((X @ w.T + rng.uniform(0, 2 * np.pi, m)).astype(np.float32)).sum(1)
    nug = rng.uniform(0.1, 0.5)
    y = np.sqrt(1 - nug) * f(np.exp(rng.uniform(np.log(30), np.log(600)))) + np.sqrt(nug) * rng.normal(size=len(X))
    y = y * np.exp(0.35 * f(600)) * hard                                              # some regions are simply harder
    return y + (rng.random(len(X)) < 0.005) * rng.choice([-4, 4], len(X))             # and a few gauges are plain wrong


def prepare(nets, rng, kind, within=WITHIN):
    out = []
    for k, g in nets.items():
        X = xyz(g.lat, g.lon)
        waves = [w for T in WAVES if (w := prepare_wave(g, X, T, rng, kind, cap=300, cap_remote=3000, cap_hidden=800, cap_test=400, within=within)) is not None]
        if waves:
            d8 = cKDTree(X).query(X, k=min(9, len(X)))[0][:, -1]
            out.append(dict(net=k, country=k[:2], X=X, waves=waves, sparse=pd.Series(d8).rank(pct=True).values))
    return out


def world(S, rng, sparse):
    by, rows = {}, []
    for s in S:
        y = field(s["X"], rng, 1.45 ** s["sparse"] if sparse else 1.0)
        by.setdefault(s["country"], []).extend((w, errors(w, y)) for w in s["waves"])
    for c, waves in by.items():
        rows += [("test", t, c, *v) for t, v in promised(waves).items()]
        for part, far in (("twins", False), ("far twins", True)):
            rows += [(part, t, c, *v) for t, v in (three_groups(waves, far) or {}).items()]
    return pd.DataFrame(rows, columns=["part", "name", "country", "gap", "var", "n", "cells"])


def verdicts(R, extra=1.0, spread=0.0, seed=1):
    """What would be concluded in each world if the error at new stations were `extra` times larger, give or take `spread` by country."""
    rng = np.random.default_rng(seed); R = R[(R.n >= LEAST) & (R.cells >= CELLS)]; out = []
    for i, r in R.groupby("run"):
        shift = {c: np.log(extra) + rng.normal(0, spread) for c in sorted(r.country.unique())}
        for (part, name), q in r.groupby(["part", "name"], sort=False):
            sign = -1 if part == "test" else 0 if name == "remote vs hidden" else 1
            out.append(dict(run=i, part=part, name=name, **conclude(q.gap.values + sign * q.country.map(shift).values, q["var"].values, LEVEL_TESTS if part == "test" else LEVEL_PAIRS)))
    return pd.DataFrame(out)


def table(V):
    V = V[V.verdict != "not enough data"]; diff = V.verdict.str.startswith("different")
    V = V.assign(low_=diff & (V.direction < 0), high_=diff & (V.direction > 0), same_=V.verdict.eq("same") | V.verdict.eq("different by less than 10%"), half=100 * (V.high - V["mean"]), gap=100 * V["mean"])
    G = V.groupby(["part", "name"], sort=False)
    return pd.DataFrame(dict(countries=G.countries.median(), gap=G.gap.mean(), below=100 * G.low_.mean(), above=100 * G.high_.mean(), within10=100 * G.same_.mean(), half_width=G.half.median())).round(1).reset_index()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--meta", default="data_meta"); ap.add_argument("--runs", type=int, default=200); ap.add_argument("--out", default="design/out")
    ap.add_argument("--kind", default="new", choices=["new", "swap", "placebo"]); ap.add_argument("--keep", type=float, default=1.0, help="share of stations kept, to mimic losses to missing days")
    ap.add_argument("--within", type=float, default=WITHIN, help="twins within this many km; 0 = anywhere in the network")
    a = ap.parse_args(); t0 = time.time(); rng = np.random.default_rng(20261223); os.makedirs(a.out, exist_ok=True); nets = load_networks(a.meta)
    if a.keep < 1:
        nets = {k: g[rng.random(len(g)) < a.keep].reset_index(drop=True) for k, g in nets.items()}
    S = prepare({k: g for k, g in nets.items() if len(g) >= 60}, rng, a.kind, a.within); W = [w for s in S for w in s["waves"]]
    print(f"{a.kind}: ready in {time.time() - t0:.0f} s: {len(S)} networks, {len({s['country'] for s in S})} countries, {len(W)} waves, "
          f"{sum(len(w['matched']) for w in W)} new stations (at most 300 a wave), {sum(int(w['matched'].sum()) for w in W)} with twins", flush=True)
    tag = a.kind + ("" if a.keep == 1 else f"_keep{a.keep}") + ("" if a.within == WITHIN else f"_within{a.within:.0f}"); res = []
    for name in ("plain", "sparse"):
        R = pd.concat([world(S, rng, name == "sparse").assign(run=i) for i in range(a.runs)]); R.to_csv(f"{a.out}/worlds_{tag}_{name}.csv.gz", index=False, float_format="%.5g")
        for extra in ((1.0, 1.10, 1.15) if name == "plain" and a.kind == "new" else (1.0,)):
            for spread in (0.0, 0.10):
                res.append(table(verdicts(R, extra, spread)).assign(world=name, new_worse=round(100 * (extra - 1)), spread=100 * spread))
        print(name, f"{time.time() - t0:.0f} s", flush=True)
    R = pd.concat(res); R.to_csv(f"{a.out}/operating_{tag}.csv", index=False); R = R[(R.part != "far twins") & ((R.part == "test") | ~R.name.eq("remote vs hidden") | ((R.new_worse == 0) & (R.spread == 0)))]
    print(R[["world", "new_worse", "spread", "name", "countries", "gap", "below", "above", "within10", "half_width"]].to_string(index=False))


if __name__ == "__main__":
    main()
