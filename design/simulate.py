"""Design check: real gauge places and dates, made-up rain. No reading is opened.
  plain    a new place is only farther away; difficulty varies by region
  sparse   places with few gauges are harder to map (up to 45%), whether their gauge is old or new"""
import argparse
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from geometry import WAVES, load_networks, xyz
from gap import CELLS, prepare_wave, errors, parts, country, overall

P_MAIN, P_SAME, LIMIT = 1 - 0.05 / 6, 0.95, np.log(1.1)        # 98.3% interval for each of three gaps; 90% interval inside +-10%


def field(X, rng, hard, m=250):
    def f(rho):
        w = rng.normal(size=(m, 3)) / np.sqrt(rng.chisquare(1, size=(m, 1))) / rho
        return np.sqrt(2 / m) * np.cos((X @ w.T + rng.uniform(0, 2 * np.pi, m)).astype(np.float32)).sum(1)
    nug = rng.uniform(0.1, 0.5)
    y = np.sqrt(1 - nug) * f(np.exp(rng.uniform(np.log(30), np.log(600)))) + np.sqrt(nug) * rng.normal(size=len(X))
    y = y * np.exp(0.35 * f(600)) * hard                                              # some regions are simply harder
    return y + (rng.random(len(X)) < 0.005) * rng.choice([-4, 4], len(X))             # and a few gauges are plain wrong


def prepare(nets, rng, kind, within=None):
    out = []
    for k, g in nets.items():
        X = xyz(g.lat, g.lon)
        waves = [w for T in WAVES if (w := prepare_wave(g, X, T, rng, kind, cap=300, cap_remote=3000, cap_hidden=800, within=within)) is not None]
        if waves:
            d8 = cKDTree(X).query(X, k=min(9, len(X)))[0][:, -1]
            out.append(dict(net=k, country=k[:2], X=X, waves=waves, sparse=pd.Series(d8).rank(pct=True).values))
    return out


def world(S, rng, sparse):
    out = {}
    for s in S:
        y = field(s["X"], rng, 1.45 ** s["sparse"] if sparse else 1.0)
        for w in s["waves"]:
            err = errors(w, y)
            for where, keep in (("all", np.ones(len(w["far"]), bool)), ("far", w["far"])):
                if keep.any():
                    out.setdefault((where, s["country"]), []).append(parts(w, err, keep))
    return pd.DataFrame([(name, where, c, *v) for (where, c), r in out.items() for name, v in country(r).items()],
                        columns=["test", "stations", "country", "gap", "var", "n", "cells"])


def judge(runs, rng, spread, extra, least):
    """Share of worlds in which each verdict is reached, if new stations have `extra` more error, give or take `spread` by country."""
    rows = []
    for (test, stations), _ in runs[0].groupby(["test", "stations"], sort=False):
        z = []
        for r in runs:
            q = r[(r.test == test) & (r.stations == stations) & (r.n >= least) & (r.cells >= CELLS)]
            if len(q) >= 4:
                e = extra + rng.normal(0, spread, len(q)) if test.startswith("new") else 0
                z.append(overall(q.gap.values + e, q["var"].values))
        if not z:
            continue
        mu, se, t, k = np.array(z).T; f = lambda p: st.t.ppf(p, k - 1)
        rows.append(dict(test=test, stations=stations, countries=int(np.median(k)), gap=100 * mu.mean(), found=100 * np.mean(np.abs(mu) > f(P_MAIN) * se),
                         same=100 * np.mean((mu + f(P_SAME) * se < LIMIT) & (mu - f(P_SAME) * se > -LIMIT)), half_width=100 * np.median(f(P_MAIN) * se)))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--meta", default="data_meta"); ap.add_argument("--runs", type=int, default=200); ap.add_argument("--out", default="design/out")
    ap.add_argument("--kind", default="new", choices=["new", "swap", "placebo"]); ap.add_argument("--least", type=int, nargs="+", default=[20])
    ap.add_argument("--keep", type=float, default=1.0, help="share of stations kept, to mimic losses to missing days")
    ap.add_argument("--within", type=float, default=None, help="only twins within this many km")
    a = ap.parse_args(); t0 = time.time(); rng = np.random.default_rng(20261223); os.makedirs(a.out, exist_ok=True)
    nets = load_networks(a.meta)
    if a.keep < 1:
        nets = {k: g[rng.random(len(g)) < a.keep].reset_index(drop=True) for k, g in nets.items()}
    S = prepare({k: g for k, g in nets.items() if len(g) >= 60}, rng, a.kind, a.within); W = [w for s in S for w in s["waves"]]
    print(f"{a.kind}: ready in {time.time() - t0:.0f} s: {len(S)} networks, {len({s['country'] for s in S})} countries, {len(W)} waves, "
          f"{sum(w['tried'] for w in W)} stations tried (at most 300 a wave), {sum(len(w['far']) for w in W)} matched, {sum(int(w['far'].sum()) for w in W)} of them far", flush=True)
    tag = a.kind + ("" if a.keep == 1 else f"_keep{a.keep}") + (f"_within{a.within:.0f}" if a.within else ""); res = []
    for name in ("plain", "sparse"):
        runs = [world(S, rng, name == "sparse") for _ in range(a.runs)]
        pd.concat([r.assign(run=i) for i, r in enumerate(runs)]).to_csv(f"{a.out}/worlds_{tag}_{name}.csv.gz", index=False, float_format="%.5g")
        for least in a.least:
            for extra in ((1.0, 1.10, 1.15, 1.20) if name == "plain" and a.kind == "new" else (1.0,)):
                for spread in ((0.0, 0.10) if name == "plain" and a.kind == "new" else (0.0,)):
                    res.append(judge(runs, rng, spread, np.log(extra), least).assign(world=name, least=least, true_gap=round(100 * (extra - 1)), spread=100 * spread))
        print(name, f"{time.time() - t0:.0f} s", flush=True)
    R = pd.concat(res).round(1); R.to_csv(f"{a.out}/operating_{tag}.csv", index=False)
    R = R[~(R.test.eq("remote vs hidden") & (R.true_gap.gt(0) | R.spread.gt(0)))]
    print(R[["world", "least", "true_gap", "spread", "test", "stations", "countries", "gap", "found", "same", "half_width"]].to_string(index=False))


if __name__ == "__main__":
    main()
