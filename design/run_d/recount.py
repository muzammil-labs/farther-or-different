"""A separate recount of the unread years of rain, written from the text of PREREGISTRATION-D.md. It shares no code with src/, explore/ or
next_year.py: own station choice, own kriging, own statistics. From the saved files it takes only which old stations stood in the test of leave
one out, because at most 3,000 of them were drawn at random. A second count keeps the maps and tests all old stations: how much of the outcome
hangs on the draw?
python design/run_d/recount.py          after `next_year.py open now`"""
import gzip
import os
import pickle
import sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); META = f"{HERE}/../../data_meta"; MAPS = [(r, g) for r in (50, 150, 450) for g in (0.1, 0.3, 0.6)]
SAID = [(r, g) for r in (50, 150, 450, 1350, 4050) for g in (0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8)]; HIDE = (1, 2, 3, 4, 6, 8, 12, 20)


def gauges():
    """All rain gauges by network, in the order of the list. The list ends in 2026, so a gauge with that last year is still open."""
    rows = [(s[:3] if s[:2] in ("US", "CA") else s[:2], s[:11], float(s[12:20]), float(s[21:30]), int(s[36:40]), int(s[41:45])) for s in gzip.open(f"{META}/ghcnd-inventory.txt.gz", "rt") if s[31:35] == "PRCP"]
    G = pd.DataFrame(rows, columns=["net", "id", "lat", "lon", "opened", "closed"]); G.loc[G.closed == 2026, "closed"] = 9999; a, b = np.radians(G.lat), np.radians(G.lon); G["x"], G["y"], G["z"] = (6371 * v for v in (np.cos(a) * np.cos(b), np.cos(a) * np.sin(b), np.sin(a))); return G


def choose(S, T, full):
    """Old and new gauges of one network, as positions in S. None if there is no wave."""
    at, opened, closed = S[["x", "y", "z"]].values, S.opened.values, S.closed.values; old = []; near = cKDTree(at).query_ball_point(at, 1.0); taken = set()
    for i in sorted(np.flatnonzero((opened <= T) & full), key=lambda i: (opened[i], i)):                     # of gauges within 1 km, the first to open stays
        if not taken & set(near[i]):
            old.append(i); taken.add(i)
    new = np.flatnonzero((opened > T) & (opened <= T + 3) & full)
    if len(old) < 40 or not 12 <= len(new) <= len(old) or max((opened[new] == T + k).sum() for k in (1, 2, 3)) * 3 > 2 * len(new):
        return None
    keep = []
    for i in new:                                                                                           # not beside an older gauge, and not a gauge that moved
        d = np.sqrt(((at - at[i]) ** 2).sum(1)); older = opened < opened[i]
        if not ((older & (d <= 1)).any() or (older & (d <= 5) & (abs(closed - opened[i]) <= 1)).any()):
            keep.append(i)
    return (np.array(sorted(old)), np.array(keep)) if len(keep) >= 12 else None


def krige(at, y, places, neighbours, r, g):
    """Weights of the 16 neighbours and the errors at places where y is known."""
    P = at[neighbours]; n = len(places); C = np.exp(-np.linalg.norm(P[:, :, None] - P[:, None], axis=3) / r) * (1 - g) + g * np.eye(16); c = np.exp(-np.linalg.norm(P - at[places][:, None], axis=2) / r) * (1 - g)
    M = np.block([[C, np.ones((n, 16, 1))], [np.ones((n, 1, 16)), np.zeros((n, 1, 1))]]); w = np.linalg.solve(M, np.concatenate([c, np.ones((n, 1))], 1)[:, :, None])[:, :16, 0]; return w, np.abs((w * y[neighbours]).sum(1) - y[places])


def said(at, places, neighbours, w, r, g):
    """Standard deviation of the map's error for these weights, if rain had this variogram with sill 1."""
    P = at[neighbours]; C = np.exp(-np.linalg.norm(P[:, :, None] - P[:, None], axis=3) / r) * (1 - g) + g * np.eye(16); c = np.exp(-np.linalg.norm(P - at[places][:, None], axis=2) / r) * (1 - g); return np.sqrt(1 - 2 * (w * c).sum(1) + np.einsum("ni,nij,nj->n", w, C, w))


def wave(S, net, T, sample, every):
    f = pd.read_csv(f"{HERE}/data/totals/{T + 4}.csv", index_col="id").reindex(S.id); o = pd.read_csv(f"{HERE}/data/opened/{T + 4}.csv", index_col="id").reindex(S.id); full = ((f.days_main >= 350) & (f.wet_main == 1)).values; got = choose(S, T, full)
    if got is None:
        return None
    old, new = got; mm = np.where(np.isnan(f.rain_main), o.rain_main, f.rain_main) / 10 * (366 if (T + 4) % 4 == 0 else 365) / f.days_main.values; y = np.log(mm + 10); at = S[["x", "y", "z"]].values; tree = cKDTree(at[old])
    around = lambda q: old[tree.query(at[q], k=36)[1][:, 1:]]; test = sample; near = around(test); assert np.isin(test, old).all()
    r, g = min(MAPS, key=lambda v: (krige(at, y, test[:200], near[:200, :16], *v)[1] ** 2).mean()); test, near = (old, around(old)) if every else (test, near); hidden = {m: krige(at, y, test, near[:, m - 1:m + 15], r, g) for m in HIDE}; e = np.concatenate([hidden[m][1] for m in HIDE])
    def score(v):
        u = np.concatenate([said(at, test, near[:, m - 1:m + 15], hidden[m][0], *v) for m in HIDE]); return np.log((e / u).mean()) + np.log(u).mean()
    v = min(SAID, key=score); d1, j1 = tree.query(at[new], k=16); w, real = krige(at, y, new, old[j1], r, g); far = d1[:, 0] > np.quantile(tree.query(at[old], k=2)[0][:, 1], 0.9); cell = (S.lat // 3).astype(int).astype(str).values + "_" + (S.lon // 3).astype(int).astype(str).values
    return dict(net=net, T=T, old=len(old), map=(r, g), said=v, e1=hidden[1][1], u1=said(at, test, near[:, :16], hidden[1][0], *v), c1=cell[test], e=real, u=said(at, new, old[j1], w, *v), c=cell[new], far=far)


def clusters(u, names):
    s = pd.Series(u).groupby(np.asarray(names)).sum().values; return len(s) / (len(s) - 1) * (s ** 2).sum()


def gap(W, pick):
    """ln(promised / real) with all waves together, the foretold one, and the standard error over cells and waves."""
    K = [(w, pick(w)) for w in W if pick(w).any()]; A = sum(k.sum() * w["e1"].mean() for w, k in K); B = sum(w["e"][k].sum() for w, k in K); fore = sum(k.sum() * w["e1"].mean() * w["u"][k].mean() / w["u1"].mean() for w, k in K); inf, cells, both = [], [], []; between = []
    for q, (w, k) in enumerate(K):
        m = k.sum(); inf += [m * (w["e1"] - w["e1"].mean()) / len(w["e1"]) / A, -(w["e"][k] - w["e"][k].mean()) / B]; cells += [w["c1"], w["c"][k]]; both += [np.char.add(f"{q}|", w["c1"].astype(str)), np.char.add(f"{q}|", w["c"][k].astype(str))]; between.append(m * w["e1"].mean() / A - w["e"][k].sum() / B)
    inf, cells, both, b = np.concatenate(inf), np.concatenate(cells), np.concatenate(both), np.array(between); one = clusters(inf, cells); return np.log(A / fore), np.log(A / B), np.sqrt(max(one, one + len(b) / (len(b) - 1) * (b ** 2).sum() - clusters(inf, both)))


def power(W):
    """Errors at new places = promise x level of the network x (said there / said at hidden stations) ** power. Quasi-Poisson fit by a general optimiser."""
    nets = sorted({w["net"] for w in W}); e = np.concatenate([w["e"] for w in W]); base = np.concatenate([np.full(len(w["e"]), w["e1"].mean()) for w in W]); X = np.concatenate([np.c_[np.tile([float(w["net"] == n) for n in nets], (len(w["e"]), 1)), np.log(w["u"] / w["u1"].mean())] for w in W]); mu = lambda b: base * np.exp(X @ b)
    b = minimize(lambda b: (mu(b) - e * np.log(mu(b))).sum(), np.r_[np.zeros(len(nets)), 1.0], jac=lambda b: X.T @ (mu(b) - e), method="BFGS", options=dict(gtol=1e-8)).x; S = X * (e - mu(b))[:, None]; H = np.linalg.inv(X.T @ (X * mu(b)[:, None])); c = np.concatenate([w["c"] for w in W]); t = np.concatenate([np.full(len(w["e"]), f"{w['net']}{w['T']}") for w in W])
    d = S @ H[-1]; one = clusters(d, c); return b[-1], np.sqrt(max(one, one + clusters(d, t) - clusters(d, np.char.add(np.char.add(c.astype(str), "|"), t.astype(str)))))


def main():
    G = gauges(); P = pd.read_csv(f"{HERE}/results/now/promises.csv").set_index(["net", "T"]); V = pd.read_csv(f"{HERE}/results/now/verdicts.csv").set_index("years"); ids = {}
    for every in (False, True):
        W = []
        for T in (2020, 2021):
            for net, S in G.groupby("net"):
                S = S.reset_index(drop=True); path = f"{HERE}/data/waves/new/{net}_{T}.pkl"
                if len(S) < 52:
                    continue
                w = wave(S, net, T, pickle.load(open(path, "rb"))["tests"]["leave one out"]["st"] if os.path.exists(path) else None, every)
                if w:
                    W.append(w)
        fore, found, se = gap(W, lambda w: w["far"]); fa, ga, sa = gap(W, lambda w: np.ones(len(w["e"]), bool)); b, sb = power(W); mine = dict(new=sum(len(w["e"]) for w in W), remote=sum(int(w["far"].sum()) for w in W), foretold_remote=fore, gap_remote=found, D1=b, D1_se=sb, D2=found / fore, D2_se=se / abs(fore), foretold_all=fa, gap_all=ga, D3=ga - fa, D3_se=sa)
        print(("All old stations tested" if every else "The same test stations") + f": {len(W)} waves, " + ", ".join(f"{w['net']} {w['T']} ({w['old']} old, {len(w['e1'])} tested, {len(w['e'])} new, map {w['map']}, said {w['said']}, promise {w['e1'].mean():.4f}, real {w['e'].mean():.4f})" for w in W)); print(pd.DataFrame(dict(recount=mine, saved=V.loc["now"][list(mine)].astype(float))).assign(difference=lambda q: q.recount - q.saved).to_string(float_format=lambda v: f"{v:.5f}"))
        if not every:
            assert {(w["net"], w["T"]) for w in W} == set(P.index) and all(len(w["e"]) == P.new[w["net"], w["T"]] and w["old"] == P.old[w["net"], w["T"]] and w["said"] == (P.range_km[w["net"], w["T"]], P.nugget[w["net"], w["T"]]) for w in W); print("same waves, same numbers of stations, same variograms")


if __name__ == "__main__":
    sys.exit(main())
