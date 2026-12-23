"""How often would the placebo gate stop a study in which nothing is wrong? A random fifth of the old stations is played as new, so both true gaps
are zero, and every stop is a false alarm. Made-up temperature, as in rehearse.py. No reading is opened.
python temperature/rehearse_gate.py check    the numbers of placebo.py in the dress rehearsal (dress.py, world 900), by the fast way
python temperature/rehearse_gate.py          about 5 minutes; writes design/run_c/rehearsal_gate.csv"""
import os
import sys
import time
from multiprocessing import Pool
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree
ROOT = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [ROOT, f"{ROOT}/src", f"{ROOT}/explore"]
from common import SEED, networks
from gap import CELLS, LEAST, VARIOGRAMS, conclude, gate, prepare_wave, ratio, weights
from geometry import WAVES
from rehearse import DRAWS, MAP, by_cell, fields, full_years, of_draw
from targets import fixed, map_variogram, nearest_hidden
from trend import drivers
CHECKS = ("leave one out", "remote twins")


def wave(net, T, valid, worlds, real_map=False):
    """Sums of errors by cell, for all worlds: at hidden stations, at the fifth played as new, at its matched part, and at remote look-alikes."""
    i, g, X = networks()[net]; r = prepare_wave(g, X, T, np.random.default_rng([SEED, i, T]), "placebo", valid=valid, cap_test=3000, lean=True)
    if r is None:
        return None
    Y = fields(net, worlds); old, Z = r["old"], drivers(g); t = Z[old].T @ Y[old]; c = map_variogram(r, Y[:, 0], X, g) if real_map else MAP; itself = lambda st: sparse.csr_matrix((np.ones(len(st)), (np.arange(len(st)), st)), shape=(len(st), len(X)))

    def errors(q, hidden):
        K, U = fixed(Z, old, q["st"], q["nbr"], weights(X, q["st"], q["nbr"], [VARIOGRAMS[c]])[0].astype(float), hidden); return np.abs(K @ Y + U @ t)
    n, L, k = r["new"], r["tests"]["leave one out"], len(r["new"]["st"]); e = errors(n, sparse.csr_matrix((k, len(X)))); x = errors(L, itself(L["st"])); m = r["matched"]; out = dict(country=net[:2], new=k, leave=by_cell(x, k * L["w"], L["cell"]), real=by_cell(e, np.ones(k), n["cell"]), matched=int(m.sum()))
    if m.any():
        q = r["remote"]; near = old[cKDTree(X[old]).query(X[q["st"]], k=range(1, int(q["m"].max()) + 1))[1]]; out |= dict(some=by_cell(e[m], np.ones(m.sum()), n["cell"][m]), twins=by_cell(errors(q, nearest_hidden(near, q["m"], len(X))), np.bincount(q["ix"].ravel(), minlength=len(q["st"])) / q["ix"].shape[1], q["cell"]))
    return out


def rows(W, j):
    """What placebo.py writes to placebo_by_country.csv, for world j."""
    out = []
    for c in sorted({w["country"] for w in W}):
        for check, a, b, size in ((CHECKS[0], "leave", "real", "new"), (CHECKS[1], "some", "twins", "matched")):
            V = [w for w in W if w["country"] == c and w[size]]; n = sum(w[size] for w in V)
            if n:
                own = lambda k: tuple(np.concatenate(v) for v in zip(*[(w[k][0][:, j], w[k][1] * w[k][0][:, j].sum() / w[k][1].sum(), w[k][2]) for w in V]))              # expected parts wave by wave
                total = lambda k: (lambda s, share, cells: (s, share * s.sum() / n, cells))(*(np.concatenate([w[k][q] if q else w[k][0][:, j] for w in V]) for q in range(3)))      # expected parts of all waves together
                f = own if check == CHECKS[0] else total; g, v = ratio(f(a), f(b)); out.append((check, c, g, v, n, len(np.unique(np.concatenate([w["real" if check == CHECKS[0] else "some"][2] for w in V])))))
    return pd.DataFrame(out, columns=["check", "country", "gap", "var", "n", "cells"])


def passes(R):
    R = R[(R.n >= LEAST) & (R.cells >= CELLS)]; pair = [(q.gap.values, q["var"].values) for q in (R[R.check == k] for k in CHECKS)]; return [gate(p, p) for p in pair], [conclude(*p, 0.95) for p in pair]


def job(a):
    draw, net, T = a; return draw, wave(net, T, full_years(net, T, draw), tuple(of_draw(draw)))


def main():
    t0 = time.time(); jobs = [(n, T) for n, (_, g, _) in networks().items() if len(g) >= 52 for T in WAVES]
    if "check" in sys.argv[1:]:
        W = [w for n, T in jobs for w in [wave(n, T, full_years(n, T, 0), (("A", 900),), real_map=True)] if w]; ok, S = passes(rows(W, 0))
        for k, a, s in zip(CHECKS, ok, S):
            print(f"{k}: gap {100 * np.expm1(s['mean']):+.1f}% (95% interval {100 * np.expm1(s['low']):+.1f} to {100 * np.expm1(s['high']):+.1f}%), {s['countries']} countries, spread {100 * s['spread']:.1f}%, passed {a}")
        return rows(W, 0)
    with Pool(2) as pool:
        A = pool.map(job, [(d, n, T) for d in range(DRAWS) for n, T in jobs], chunksize=len(WAVES))
    print(f"waves done, {time.time() - t0:.0f} s", flush=True); out = []
    for d in range(DRAWS):
        W = [w for e, w in A if e == d and w]
        for j, (field, number) in enumerate(of_draw(d)):
            ok, S = passes(rows(W, j)); out += [dict(field=field, number=number, draw=d, check=k, passed=a, gap=100 * np.expm1(s["mean"]), low=100 * np.expm1(s["low"]), high=100 * np.expm1(s["high"]), countries=s["countries"]) for k, a, s in zip(CHECKS, ok, S)]
    D = pd.DataFrame(out); D.to_csv(f"{ROOT}/../design/run_c/rehearsal_gate.csv", index=False, float_format="%.3g"); G = D.groupby(["field", "number"]).passed.all(); print(D.groupby(["field", "check"]).agg(worlds=("passed", "size"), passed=("passed", lambda v: 100 * v.mean()), gap=("gap", "mean"), sd=("gap", "std"), low=("gap", "min"), high=("gap", "max"), countries=("countries", "mean")).round(2).to_string()); print("whole gate passed, %:", (100 * G.groupby("field").mean()).round(1).to_dict(), "all", round(100 * G.mean(), 1)); print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
