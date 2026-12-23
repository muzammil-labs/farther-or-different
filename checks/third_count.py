"""A second calculation of the main outcomes, written from the text of the pre-registration.
Part 1 rebuilds the real error at new stations in random waves with the plain map of second_count.py.
Part 2 rebuilds every gap, interval and verdict from the errors of single stations, with its own statistics.
Needs stage 6.   python checks/third_count.py"""
import math
import os
import pickle
import sys
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import t as student
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from second_count import ROOT, choose, km, predict, stations


def part_1(waves=25):
    W = pd.read_csv(f"{ROOT}/results/main_by_wave.csv"); S = stations(); rng = np.random.default_rng(7); W = W[[len(S[n]) < 20000 for n in W.net]]; done, worst = 0, 0
    for i in rng.permutation(len(W)):
        w = W.iloc[i]; T = int(w["T"]); o = pd.read_csv(f"{ROOT}/data/totals/{T + 4}.csv", index_col="id"); s = pd.read_csv(f"{ROOT}/data/opened/{T + 4}.csv", index_col="id")
        old, new = choose(S[w.net], T, set(o.index[(o.days_main >= 350) & (o.wet_main == 1)]))
        if len(old) > 700:
            continue
        N = 366 if (T + 4) % 4 == 0 and T + 4 != 1900 else 365; mm = lambda x: (o.rain_main[x] if o.rain_main[x] == o.rain_main[x] else s.rain_main[x]) / 10 * N / o.days_main[x]
        y = {x["id"]: math.log(mm(x["id"]) + 10) for x in old + new}; near = lambda q: sorted((x for x in old if x is not q), key=lambda x: km(q["p"], x["p"]))[:16]
        r = pickle.load(open(f"{ROOT}/data/waves/new/{w.net}_{T}.pkl", "rb")); name = [x["id"] for x in S[w.net]]; order = {name[j]: k for k, j in enumerate(r["tests"]["leave one out"]["st"][:200])}
        first = sorted((x for x in old if x["id"] in order), key=lambda x: order[x["id"]]); sets = [near(x) for x in first]
        v = min([(a, g) for a in (50, 150, 450) for g in (.1, .3, .6)], key=lambda v: np.mean([(predict(x, n, y, *v) - y[x["id"]]) ** 2 for x, n in zip(first, sets)]))
        real = np.mean([abs(predict(x, near(x), y, *v) - y[x["id"]]) for x in new]); worst = max(worst, abs(real / w.real - 1)); done += 1
        assert len(new) == w.new_stations
        if done == waves:
            break
    print(f"real error at new stations: {done} random waves rebuilt, largest difference {100 * worst:.4f}%")


def gap(test, real):
    """ln(promised / real) and its variance from sums over 3-degree cells. Tables with columns wave, n (weight of the wave), w, error, cell."""
    P = (test.n * test.w * test.error).sum(); Q = real.error.sum(); m = test.assign(x=test.w * test.error).groupby("wave").x.sum(); r = real.groupby("wave").error.mean()
    a = (test.n * test.w * (test.error - test.wave.map(m)) / P).groupby(test.cell).sum(); b = ((real.error - real.wave.map(r)) / Q).groupby(real.cell).sum(); u = a.sub(b, fill_value=0)
    return math.log(P / Q), len(u) / (len(u) - 1) * float((u ** 2).sum())


def average(y, v, level):
    """Paule-Mandel mean with a Hartung-Knapp interval, never narrower than the plain one."""
    y, v = np.asarray(y), np.asarray(v); k = len(y); mean = lambda t: np.average(y, weights=1 / (v + t)); q = lambda t: ((y - mean(t)) ** 2 / (v + t)).sum() - (k - 1)
    t = brentq(q, 0, 10) if q(0) > 0 else 0.0; m = mean(t); se = math.sqrt(max(1, ((y - m) ** 2 / (v + t)).sum() / (k - 1)) / (1 / (v + t)).sum()); wide = student.ppf(.5 + level / 2, k - 1) * se
    return m, m - wide, m + wide, (m - student.ppf(.95, k - 1) * se, m + student.ppf(.95, k - 1) * se)


def part_2():
    W = pickle.load(open(f"{ROOT}/data/main.pkl", "rb")); real, test, twin = [], {}, {"remote": [], "hidden": [], "new": []}
    for i, (net, T, r, e) in enumerate(W):
        base = dict(country=net[:2], wave=i); n = len(e["new"]); real.append(pd.DataFrame(dict(**base, error=e["new"], cell=r["new"]["cell"])))
        for t, x in e["tests"].items():
            if len(x):
                test.setdefault(t, []).append(pd.DataFrame(dict(**base, n=n, w=r["tests"][t]["w"], error=x, cell=r["tests"][t]["cell"])))
        m = r["matched"]
        if m.any():
            twin["new"].append(pd.DataFrame(dict(country=net[:2], w=1.0, error=e["new"][m], cell=r["new"]["cell"][m])))
            for k in ("remote", "hidden"):
                times = pd.Series(r[k]["ix"].ravel()).value_counts().reindex(range(len(e[k])), fill_value=0).values / 3; twin[k].append(pd.DataFrame(dict(country=net[:2], w=times, error=e[k], cell=r[k]["cell"])))
    real = pd.concat(real); M = pd.read_csv(f"{ROOT}/results/main.csv").set_index("name"); worst, right = 0, 0
    enough = lambda q: len(q) >= 20 and q.cell.nunique() >= 5; good = [c for c, q in real.groupby("country") if enough(q)]; pct = lambda v: 100 * (math.exp(v) - 1)

    def compare(name, y, v, level, words):
        nonlocal worst, right
        m, lo, hi, (a, b) = average(y, v, level); s = M.loc[name]; worst = max(worst, abs(pct(m) - s.gap), abs(pct(lo) - s.low), abs(pct(hi) - s.high)); inside = max(abs(a), abs(b)) < math.log(1.1); off = lo > 0 or hi < 0
        verdict = words[(off, inside)] if not callable(words[(off, inside)]) else words[(off, inside)](m); right += verdict == s.verdict and len(y) == s.countries
        print(f"  {name:18s} {pct(m):+6.2f}% ({pct(lo):+.2f} to {pct(hi):+.2f}) {verdict}")
    side = lambda m: "too hopeful" if m < 0 else "too gloomy"
    for t, q in test.items():
        q = pd.concat(q); g = [gap(q[q.country == c], real[(real.country == c) & real.wave.isin(q.wave)]) for c in good]
        compare(t, *zip(*g), .99, {(True, False): side, (True, True): lambda m: "slightly " + side(m), (False, True): "right within 10%", (False, False): "unclear"})
    twin = {k: pd.concat(v) for k, v in twin.items()}; both = [c for c, q in twin["new"].groupby("country") if enough(q)]
    for name in ("new vs remote", "new vs hidden", "remote vs hidden"):
        g = []
        for c in both:
            total, u = [], []
            for k in name.split(" vs "):
                q = twin[k][twin[k].country == c]; x = q.w * q.error; A = x.sum(); total.append(A / q.w.sum()); u.append(((x - q.w * A / q.w.sum()) / A).groupby(q.cell).sum())
            u = u[0].sub(u[1], fill_value=0); g.append((math.log(total[0] / total[1]), len(u) / (len(u) - 1) * float((u ** 2).sum())))
        compare(name, *zip(*g), 1 - .05 / 3, {(True, False): "different", (True, True): "different by less than 10%", (False, True): "same", (False, False): "unclear"})
    print(f"{right} of 8 verdicts and country counts agree; largest difference in any mean or limit {worst:.4f} points")


if __name__ == "__main__":
    part_2(); part_1()
