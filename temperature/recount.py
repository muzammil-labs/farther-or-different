"""A separate recount of the temperature study, written from the text of PREREGISTRATION-C.md. It shares no code with temperature/src/ or
temperature/explore/: own reading of the lists, own station choice, own trend and kriging, own statistics. From the saved files it takes only which
old stations stood in the test of leave one out, because at most 3,000 of them were drawn at random in each wave.
python temperature/recount.py            before the opening: promises, stated uncertainties and foretold gaps. Reads open files only
python temperature/recount.py --opened   after it: the three numbers behind the verdicts as well"""
import gzip
import os
import pickle
import sys
from multiprocessing import Pool
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); META = f"{HERE}/../data_meta"; MAPS = [(r, g) for r in (50, 150, 450) for g in (0.1, 0.3, 0.6)]; AFTER = "--opened" in sys.argv[1:]
SAID = [(r, g) for r in (50, 150, 450, 1350, 4050) for g in (0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8)]; HIDE = (1, 2, 3, 4, 6, 8, 12, 20)


def thermometers():
    """Stations with both elements and a known height, by network and sorted by name. A station opens with the later element and closes with the earlier one."""
    seen, high = {}, {}
    for s in gzip.open(f"{META}/ghcnd-stations.txt.gz", "rt", encoding="utf-8", errors="replace"):
        high[s[:11]] = float(s[31:37])
    for s in gzip.open(f"{META}/ghcnd-inventory.txt.gz", "rt"):
        if s[31:35] in ("TMAX", "TMIN"):
            seen.setdefault(s[:11], []).append((float(s[12:20]), float(s[21:30]), int(s[36:40]), int(s[41:45])))
    rows = [(k[:3] if k[:2] in ("US", "CA") else k[:2], k, v[0][0], v[0][1], high[k], max(q[2] for q in v), min(q[3] for q in v)) for k, v in seen.items() if len(v) == 2 and high.get(k, -999.9) > -900]
    G = pd.DataFrame(rows, columns=["net", "id", "lat", "lon", "high", "opened", "closed"]); G = G[G.opened <= G.closed].sort_values(["net", "id"]); a, b = np.radians(G.lat), np.radians(G.lon); G["x"], G["y"], G["z"] = (6371 * v for v in (np.cos(a) * np.cos(b), np.cos(a) * np.sin(b), np.sin(a))); return G


def choose(S, T, full):
    """Old and new stations of one network, as positions in S. None if there is no wave."""
    at, opened, closed = S[["x", "y", "z"]].values, S.opened.values, S.closed.values; old, taken = [], set(); near = cKDTree(at).query_ball_point(at, 1.0)
    for i in sorted(np.flatnonzero((opened <= T) & full), key=lambda i: (opened[i], i)):                     # of stations within 1 km, the first to open stays
        if not taken & set(near[i]):
            old.append(i); taken.add(i)
    new = np.flatnonzero((opened > T) & (opened <= T + 3) & full); keep = []
    if len(old) < 40 or not 12 <= len(new) <= len(old) or max((opened[new] == T + k).sum() for k in (1, 2, 3)) * 3 > 2 * len(new):
        return None
    for i in new:                                                                                           # not beside an older station, and not a station that moved
        d = np.sqrt(((at - at[i]) ** 2).sum(1)); older = opened < opened[i]
        if not ((older & (d <= 1)).any() or (older & (d <= 5) & (abs(closed - opened[i]) <= 1)).any()):
            keep.append(i)
    return (np.array(sorted(old)), np.array(keep)) if len(keep) >= 12 else None


def weigh(at, places, near, r, g):
    """Ordinary kriging weights of the 16 neighbours."""
    P = at[near]; n = len(places); C = np.exp(-np.linalg.norm(P[:, :, None] - P[:, None], axis=3) / r) * (1 - g) + g * np.eye(16); c = np.exp(-np.linalg.norm(P - at[places][:, None], axis=2) / r) * (1 - g)
    M = np.block([[C, np.ones((n, 16, 1))], [np.ones((n, 1, 16)), np.zeros((n, 1, 1))]]); return np.linalg.solve(M, np.concatenate([c, np.ones((n, 1))], 1)[:, :, None])[:, :16, 0]


def said(at, places, near, w, r, g):
    """Standard deviation of the map's error for these weights, if temperature had this variogram with sill 1."""
    P = at[near]; C = np.exp(-np.linalg.norm(P[:, :, None] - P[:, None], axis=3) / r) * (1 - g) + g * np.eye(16); c = np.exp(-np.linalg.norm(P - at[places][:, None], axis=2) / r) * (1 - g); return np.sqrt(1 - 2 * (w * c).sum(1) + np.einsum("ni,nij,nj->n", w, C, w))


def wave(job):
    S, net, T, sample = job; f = pd.read_csv(f"{HERE}/data/totals/{T + 4}.csv", index_col="id").reindex(S.id); full = (f.months == 12).values; got = choose(S, T, full)
    if got is None:
        return None
    old, new = got; y = f["mean"].values.copy(); y[new] = pd.read_csv(f"{HERE}/data/opened/{T + 4}.csv", index_col="id")["mean"].reindex(S.id).values[new] if AFTER else np.nan; at = S[["x", "y", "z"]].values; tree = cKDTree(at[old]); assert np.isin(sample, old).all()
    turn = np.exp(1j * np.radians(S.lon.values)); east = np.degrees(np.angle(turn / turn.mean())); Z = np.c_[np.ones(len(S)), S.lat - S.lat[old].mean(), east - east[old].mean(), (S.high - S.high[old].mean()) / 1000]; A, B = Z[old].T @ Z[old], Z[old].T @ y[old]
    def errors(places, near, w, gone):
        """gone: old stations that the trend of each place must not see, or None."""
        if gone is None:
            b = np.tile(np.linalg.solve(A, B), (len(places), 1))
        else:
            b = np.linalg.solve(A - np.einsum("nki,nkj->nij", Z[gone], Z[gone]), (B - np.einsum("nki,nk->ni", Z[gone], y[gone]))[:, :, None])[:, :, 0]
        left = lambda i: y[i] - (Z[i] * (b if i.ndim == 1 else b[:, None])).sum(-1); return np.abs((w * left(near)).sum(1) - left(places))
    j = old[tree.query(at[sample], k=36)[1]]; assert (j[:, 0] == sample).all(); first = sample[:200], j[:200, 1:17]; r, g = min(MAPS, key=lambda v: (errors(*first, weigh(at, *first, *v), j[:200, :1]) ** 2).mean())
    H = {m: (j[:, m:m + 16], weigh(at, sample, j[:, m:m + 16], r, g)) for m in HIDE}; e = {m: errors(sample, *H[m], j[:, :m]) for m in HIDE}; joined = np.concatenate([e[m] for m in HIDE])
    def score(v):
        u = np.concatenate([said(at, sample, *H[m], *v) for m in HIDE]); return np.log((joined / u).mean()) + np.log(u).mean()
    v = min(SAID, key=score); d1, jn = tree.query(at[new], k=16); near = old[jn]; w = weigh(at, new, near, r, g); far = d1[:, 0] > np.quantile(tree.query(at[old], k=2)[0][:, 1], 0.9); cell = (S.lat // 3).astype(int).astype(str).values + "_" + (S.lon // 3).astype(int).astype(str).values
    return dict(net=net, country=net[:2], T=T, old=len(old), map=(r, g), said=v, e1=e[1], u1=said(at, sample, *H[1], *v), c1=cell[sample], e=errors(new, near, w, None), u=said(at, new, near, w, *v), c=cell[new], far=far)


def clusters(u, names):
    s = pd.Series(u).groupby(np.asarray(names)).sum().values; return len(s) / (len(s) - 1) * (s ** 2).sum()


def foretold(W, pick):
    return np.log(sum(pick(w).sum() * w["e1"].mean() for w in W) / sum(pick(w).sum() * w["e1"].mean() * w["u"][pick(w)].mean() / w["u1"].mean() for w in W if pick(w).any()))


def gap(W, pick):
    """ln(promised / real) with all waves together, and its standard error over cells and waves."""
    K = [(w, pick(w)) for w in W if pick(w).any()]; A = sum(k.sum() * w["e1"].mean() for w, k in K); B = sum(w["e"][k].sum() for w, k in K); inf, cells, both, between = [], [], [], []
    for q, (w, k) in enumerate(K):
        inf += [k.sum() * (w["e1"] - w["e1"].mean()) / len(w["e1"]) / A, -(w["e"][k] - w["e"][k].mean()) / B]; cells += [w["c1"], w["c"][k]]; both += [np.char.add(f"{q}|", w["c1"].astype(str)), np.char.add(f"{q}|", w["c"][k].astype(str))]; between.append(k.sum() * w["e1"].mean() / A - w["e"][k].sum() / B)
    inf, cells, both, b = np.concatenate(inf), np.concatenate(cells), np.concatenate(both), np.array(between); one = clusters(inf, cells); return np.log(A / B), np.sqrt(max(one, one + len(b) / (len(b) - 1) * (b ** 2).sum() - clusters(inf, both)))


def power(W):
    """Errors at new places = promise x level of the country x (said there / said at hidden stations) ** power. Quasi-Poisson fit by a general optimiser."""
    own = sorted({w["country"] for w in W}); e = np.concatenate([w["e"] for w in W]); base = np.concatenate([np.full(len(w["e"]), w["e1"].mean()) for w in W]); X = np.concatenate([np.c_[np.tile([float(w["country"] == n) for n in own], (len(w["e"]), 1)), np.log(w["u"] / w["u1"].mean())] for w in W]); mu = lambda b: base * np.exp(X @ b)
    b = minimize(lambda b: (mu(b) - e * np.log(mu(b))).sum(), np.r_[np.zeros(len(own)), 1.0], jac=lambda b: X.T @ (mu(b) - e), method="BFGS", options=dict(gtol=1e-7)).x; s = (X * (e - mu(b))[:, None]) @ np.linalg.inv(X.T @ (X * mu(b)[:, None]))[-1]; c = np.concatenate([w["c"] for w in W]).astype(str); t = np.concatenate([np.full(len(w["e"]), f"{w['net']}{w['T']}") for w in W]); one = clusters(s, c)
    return b[-1], np.sqrt(max(one, one + clusters(s, t) - clusters(s, np.char.add(np.char.add(c, "|"), t))))


def main():
    G = thermometers(); jobs = []; print(f"{len(G)} stations")
    for net, S in G.groupby("net"):
        S = S.reset_index(drop=True)
        for T in range(1896, 2020, 3):
            path = f"{HERE}/data/waves/new/{net}_{T}.pkl"
            if len(S) >= 52:
                jobs.append((S, net, T, pickle.load(open(path, "rb"))["tests"]["leave one out"]["st"] if os.path.exists(path) else np.empty(0, int)))
    with Pool(2) as pool:
        W = [w for w in pool.map(wave, jobs, chunksize=4) if w]
    F = pd.read_csv(f"{HERE}/results/c_foretold.csv"); F = F[F.test == "leave 1 out"].set_index(["net", "T", "use"]); count = {c: (sum(len(w["e"]) for w in W if w["country"] == c), len(set().union(*(set(w["c"]) for w in W if w["country"] == c)))) for c in {w["country"] for w in W}}; W = [w for w in W if count[w["country"]][0] >= 10 and count[w["country"]][1] >= 5]
    everywhere, remote = (lambda w: np.ones(len(w["u"]), bool)), (lambda w: w["far"]); worst = 0
    assert {(w["net"], w["T"]) for w in W} == {k[:2] for k in F.index}, "not the same waves"
    for w in W:
        for use, pick in (("all", everywhere), ("remote", remote)):
            k = pick(w); q = (w["net"], w["T"], use); assert (q in F.index) == bool(k.any()), q
            if k.any():
                assert F.new_stations[q] == k.sum(), q; worst = max(worst, *(abs(a / b - 1) for a, b in ((w["e1"].mean(), F.promised[q]), (w["u1"].mean(), F.hidden[q]), (w["u"][k].mean(), F.places[q]))))
    print(f"{len(W)} waves in {len({w['country'] for w in W})} countries, {sum(len(w['u']) for w in W)} new stations, {sum(int(w['far'].sum()) for w in W)} of them most remote: the same as saved. Promise, uncertainty at hidden stations and at places of use: largest relative difference {worst:.1e}")
    a, r = foretold(W, everywhere), foretold(W, remote); print(f"foretold for leave one out, all waves together: {100 * np.expm1(a):+.2f}% at all new places, {100 * np.expm1(r):+.2f}% at the most remote ones")
    if AFTER:
        (g, s), (ga, sa), (b, sb) = gap(W, remote), gap(W, everywhere), power(W); z = 1.6448536; V = pd.read_csv(f"{HERE}/results/c_verdicts.csv").set_index("prediction"); mine = {"C1": (b, sb), "C2": (g / r, s / abs(r)), "C3": (ga - a, sa)}
        for k, (x, e) in mine.items():
            print(f"{k}: {x:+.4f} ({x - z * e:+.4f} to {x + z * e:+.4f}); saved {V.value[k]:+.4f} ({V.low90[k]:+.4f} to {V.high90[k]:+.4f}), {V.verdict[k]}")


if __name__ == "__main__":
    main()
