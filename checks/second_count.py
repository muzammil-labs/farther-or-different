"""A second, plain implementation of stages 2 and 5, written from the text of the pre-registration and sharing no code with src/.
For random waves it rebuilds the old and new stations, the map and the five promises, and compares them with the saved ones.
It reads open files only.   python checks/second_count.py"""
import math
import os
import pickle
import numpy as np
import pandas as pd

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); rng = np.random.default_rng(99)


def km(p, q):                                                       # straight line through the earth, as the map uses
    (a, b), (c, d) = np.radians(p), np.radians(q)
    u, v = np.array([math.cos(a) * math.cos(b), math.cos(a) * math.sin(b), math.sin(a)]), np.array([math.cos(c) * math.cos(d), math.cos(c) * math.sin(d), math.sin(c)])
    return 6371.0 * math.dist(u, v)


def stations():
    out, height = {}, {}
    for r in open(f"{ROOT}/data_meta/ghcnd-stations.txt", encoding="utf-8", errors="replace"):
        height[r[:11]] = float(r[31:37])
    for r in open(f"{ROOT}/data_meta/ghcnd-inventory.txt"):
        if r[31:35] == "PRCP":
            s = r[:11]; net = s[:3] if s[:2] in ("US", "CA") else s[:2]
            out.setdefault(net, []).append(dict(id=s, p=(float(r[12:20]), float(r[21:30])), a=int(r[36:40]), b=int(r[41:45]), z=height.get(s, -999.9)))
    return out


def choose(S, T, full):
    """Old and new stations of a wave, by the rules of section 4."""
    old = []
    for s in sorted((s for s in S if s["a"] <= T and s["id"] in full), key=lambda s: s["a"]):
        if not any(abs(s["p"][0] - o["p"][0]) < 0.02 and km(s["p"], o["p"]) <= 1 for o in old):
            old.append(s)
    new = [s for s in S if T < s["a"] <= T + 3 and s["id"] in full]; before = [s for s in S if s["a"] <= T]
    if len(old) < 40 or not 12 <= len(new) <= len(old) or max(sum(s["a"] == T + i for s in new) for i in (1, 2, 3)) > 2 / 3 * len(new):
        return None
    keep = []
    for n in new:                                                   # earlier: any station of the network that opened before this one
        earlier = [(km(n["p"], c["p"]), c["b"]) for c in S if c["a"] < n["a"] and abs(c["p"][0] - n["p"][0]) < 0.05]
        if not any(d <= 1 or (d <= 5 and abs(b - n["a"]) <= 1) for d, b in earlier):
            keep.append(n)
    return old, keep


def predict(target, near, y, a, g):
    """Ordinary kriging of one place from its 16 neighbours."""
    n = len(near); A = np.zeros((n + 1, n + 1)); b = np.ones(n + 1); A[n, :n] = A[:n, n] = 1
    for i in range(n):
        for j in range(n):
            A[i, j] = 1.0 if i == j else (1 - g) * math.exp(-km(near[i]["p"], near[j]["p"]) / a)
        b[i] = (1 - g) * math.exp(-km(near[i]["p"], target["p"]) / a)
    return float(np.linalg.solve(A, b)[:n] @ [y[s["id"]] for s in near])


def square(p):
    row = math.floor(p[0] * 111.2 / 200); mid = math.radians((row + 0.5) * 200 / 111.2)
    return row, math.floor(p[1] * 111.2 * math.cos(mid) / 200)


def match(D, target):
    """The published rule, step by step: drop a nearest neighbour while the test has too many short distances."""
    cut = [0] * len(D); limit = min(300, len(D) - 1 - 16, len(D) // 2); r = min(d[0] for d in D); shut = set()
    while len(shut) < len(D):
        j = min((j for j in range(len(D)) if j not in shut), key=lambda j: (D[j][cut[j]], j)); r = D[j][cut[j]]
        if len(shut) / len(D) >= sum(t <= r for t in target) / len(target) and cut[j] < limit:
            cut[j] += 1
        else:
            shut.add(j)
    return cut


def shares(sample, target):
    """Raking by hand on fifths of distance and height."""
    w = np.ones(len(sample[0])) / len(sample[0]); groups = []
    for s, t in zip(sample, target):
        known = [v for v in t if v > -900]; e = np.quantile(known, [.2, .4, .6, .8]) if known else []
        part = lambda v: 9 if v < -900 else sum(v >= x for x in e)
        groups.append(([part(v) for v in s], [part(v) for v in t]))
    for _ in range(100):
        for a, b in groups:
            want = {k: b.count(k) for k in set(b) & set(a)}; tot = sum(want.values()); have = {k: sum(w[i] for i in range(len(a)) if a[i] == k) for k in set(a)}
            w = np.array([w[i] * want.get(a[i], 0) / tot / have[a[i]] if have[a[i]] > 0 else 0 for i in range(len(a))]); w /= w.sum()
    return w


def main():
    S = stations(); P = pd.read_csv(f"{ROOT}/results/promises.csv").pivot(index=["net", "T"], columns="test", values="promised"); W = pd.read_csv(f"{ROOT}/results/waves_new.csv").set_index(["net", "T"])
    real = [k for k in W.index if len(S[k[0]]) < 20000]; every = [(n, T) for n in S for T in range(1896, 2020, 3) if (n, T) not in W.index and len(S[n]) >= 52]
    tried = [real[i] for i in rng.choice(len(real), 110, replace=False)] + [every[i] for i in rng.choice(len(every), 200, replace=False)]; same = more = total = 0; checked = []
    for net, T in tried:
        o = pd.read_csv(f"{ROOT}/data/totals/{T + 4}.csv", usecols=["id", "days_main", "wet_main"]); full = set(o.id[(o.days_main >= 350) & (o.wet_main == 1)]); got = choose(S[net], T, full); path = f"{ROOT}/data/waves/new/{net}_{T}.pkl"
        if not os.path.exists(path):
            assert got is None or len(got[1]) < 12, (net, T); same += 1; continue
        r = pickle.load(open(path, "rb")); ids = [s["id"] for s in S[net]]; text, code = {s["id"] for s in got[1]}, {ids[i] for i in r["new"]["st"]}
        assert text <= code, (net, T); same += text == code; more += len(code - text); total += len(code); got = got[0], [s for s in S[net] if s["id"] in code]
        sample = [ids[i] for i in r["tests"]["leave one out"]["st"]]
        if len(got[0]) <= 3000:
            assert set(sample) == {s["id"] for s in got[0]}, (net, T)
        if len(got[0]) <= 420 and len(checked) < 20:
            checked.append((net, T, got, sample))
    print(f"stations: {same} of {len(tried)} random network-years agree exactly (110 waves that count, 200 that do not). The code keeps {more} of {total} new stations that the text counts as moves")
    worst = 0
    for net, T, (old, new), order in checked:
        o = pd.read_csv(f"{ROOT}/data/totals/{T + 4}.csv", index_col="id"); N = 366 if (T + 4) % 4 == 0 and T + 4 != 1900 else 365
        y = {s["id"]: math.log(o.rain_main[s["id"]] / 10 * N / o.days_main[s["id"]] + 10) for s in old}; by = {s["id"]: s for s in old}; Q = [by[i] for i in order]
        near = [sorted((s for s in old if s is not q), key=lambda s: km(q["p"], s["p"])) for q in Q]; D = [[km(q["p"], s["p"]) for s in n] for q, n in zip(Q, near)]
        err = lambda q, n, v: abs(predict(q, n, y, *v) - y[q["id"]]); V = [(a, g) for a in (50, 150, 450) for g in (.1, .3, .6)]
        v = min(V, key=lambda v: np.mean([err(q, n[:16], v) ** 2 for q, n in zip(Q[:200], near)])); one = np.array([err(q, n[:16], v) for q, n in zip(Q, near)])
        d1 = [min(km(s["p"], t["p"]) for t in old) for s in new]; out = {"leave one out": one.mean(), "leave three out": np.mean([err(q, n[2:18], v) for q, n in zip(Q, near)])}
        far = [[s for s in n if square(s["p"]) != square(q["p"])] for q, n in zip(Q, near)]; out["200 km blocks"] = np.mean([err(q, n[:16], v) for q, n in zip(Q, far) if len(n) >= 16])
        out["distance matching"] = np.mean([err(q, n[c:c + 16], v) for q, n, c in zip(Q, near, match(D, d1))])
        out["target weighting"] = one @ shares([[d[0] for d in D], [q["z"] for q in Q]], [d1, [s["z"] for s in new]])
        gap = {t: abs(x / P.loc[(net, T), t] - 1) for t, x in out.items()}; worst = max(worst, *gap.values())
        if max(gap.values()) > 1e-3:
            print(f"  {net} {T}: " + ", ".join(f"{t} {100 * g:.2f}%" for t, g in gap.items() if g > 1e-3))
    print(f"promises: {len(checked)} waves in {len({c[0] for c in checked})} networks, five tests each; largest difference {100 * worst:.4f}%")


if __name__ == "__main__":
    main()
