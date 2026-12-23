"""The placebo of stage 4, drawn 40 times (design/run_c/AMENDMENT-C1.md). Each time another random fifth of the old stations is played as new. Only
old stations are used. The gate passes if both gaps, averaged over the draws and then over countries, are below 2%, up or down.
python temperature/placebo_again.py check    the draw of src/placebo.py: must give its numbers
python temperature/placebo_again.py          about 20 minutes; writes results/placebo_again.csv, placebo_again_by_country.csv and placebo_again_draws.csv"""
import os
import sys
import time
from multiprocessing import Pool
import numpy as np
import pandas as pd
ROOT = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, f"{ROOT}/src")
from common import SEED, has_total, least, networks, temperature_of_old
from gap import CELLS, conclude, gate, prepare_wave, promised, three_groups
from geometry import WAVES
from trend import errors
DRAWS, CHECKS, TWO = 40, ("leave one out", "remote twins"), np.log(1.02)


def one_wave(job):
    """Errors in one placebo wave. draw 0 is the one of src/placebo.py."""
    draw, net, T = job; i, g, X = networks()[net]; r = prepare_wave(g, X, T, np.random.default_rng([SEED, i, T] + [draw] * (draw > 0)), "placebo", valid=has_total(g, T), cap_test=3000, lean=True)
    if r is None:
        return None
    e = errors(r, temperature_of_old(g, T), X, g, r["old"]); assert all(np.isfinite(v).all() for v in (e["new"], e["remote"], e["hidden"], *e["tests"].values())); slim = lambda q: q and {k: q[k] for k in ("cell", "ix", "w") if k in q}
    return net, dict(matched=r["matched"], far=r["far"], tests={k: slim(q) for k, q in r["tests"].items()}, **{k: slim(r[k]) for k in ("new", "remote", "hidden")}), e


def draw_once(draw, pool):
    """One row for each check and country, as in results/placebo_by_country.csv."""
    by, rows = {}, []
    for w in pool.imap(one_wave, [(draw, n, T) for n, (_, g, _) in networks().items() if len(g) >= 52 for T in WAVES], chunksize=len(WAVES) // 6):
        if w:
            by.setdefault(w[0][:2], []).append(w[1:])
    for c, waves in by.items():
        rows.append((draw, CHECKS[0], c, *promised(waves)["leave one out"])); g = three_groups(waves)
        if g:
            rows.append((draw, CHECKS[1], c, *g["new vs remote"]))
    return pd.DataFrame(rows, columns=["draw", "check", "country", "gap", "var", "n", "cells"])


def judge(R, need):
    """Averages over the draws for every country, then over countries, and in how many draws the first rule would have passed."""
    R = R[(R.n >= need) & (R.cells >= CELLS)]; C = R.groupby(["check", "country"]).agg(draws=("gap", "size"), gap=("gap", "mean"), sd=("gap", "std"), var=("var", "mean")).reset_index(); C = C[C.draws >= R.draw.nunique() / 2]; rows = []
    for k in CHECKS:
        q = C[C.check == k]; one = [(d.gap.values, d["var"].values) for _, d in R[R.check == k].groupby("draw")]; single = [conclude(*p, 0.95)["mean"] for p in one]; c = conclude(q.gap.values, q["var"].values, 0.95); rows.append(dict(check=k, draws=len(one), countries=c["countries"], mean=c["mean"], lowest=min(single), highest=max(single), scatter=np.std(single, ddof=1) if len(single) > 1 else np.nan, first_rule_passed=sum(gate(p, p) for p in one), passed=abs(c["mean"]) < TWO))
    return C, pd.DataFrame(rows)


def main():
    t0 = time.time(); networks()
    with Pool(2) as pool:
        if "check" in sys.argv[1:]:
            a, b = draw_once(0, pool).drop(columns="draw"), pd.read_csv(f"{ROOT}/results/placebo_by_country.csv"); q = a.merge(b, on=["check", "country"], how="outer", suffixes=("", "_saved"), indicator=True); assert (q._merge == "both").all(); print("largest difference to the saved placebo:", max(np.abs(q[c] - q[f"{c}_saved"]).max() for c in ("gap", "var", "n", "cells")), f"; {time.time() - t0:.0f} s"); return
        D = []
        for d in range(1, DRAWS + 1):
            D.append(draw_once(d, pool)); print(f"draw {d} of {DRAWS}, {time.time() - t0:.0f} s", flush=True)
    R = pd.concat(D, ignore_index=True); C, S = judge(R, least()); R.to_csv(f"{ROOT}/results/placebo_again_draws.csv", index=False, float_format="%.6g"); C.to_csv(f"{ROOT}/results/placebo_again_by_country.csv", index=False, float_format="%.6g"); S.to_csv(f"{ROOT}/results/placebo_again.csv", index=False, float_format="%.6g"); pct = lambda v: f"{100 * np.expm1(v):+.1f}%"
    for _, s in S.iterrows():
        print(f"{s.check}: average {pct(s['mean'])} over {s.draws} draws and {s.countries} countries; single draws {pct(s.lowest)} to {pct(s.highest)}, scatter {100 * s.scatter:.1f}%; the first rule would have passed in {s.first_rule_passed} of {s.draws}; below 2%: {s.passed}")
        print("  " + ", ".join(f"{c} {pct(g)}" for c, g in C[C.check == s.check][["country", "gap"]].values))
    print("GATE", "PASSED" if S.passed.all() else "FAILED: sealed values stay sealed", f"; {time.time() - t0:.0f} s"); sys.exit(0 if S.passed.all() else 1)


if __name__ == "__main__":
    main()
