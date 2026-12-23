"""Stage 4. A random fifth of the old stations is played as new. Leave one out should promise their error, and remote twins should
share it: both true gaps are zero. The gate then says whether sealed values may ever be opened.   python temperature/src/placebo.py"""
import os
import sys
import time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ROOT, by_country, least
from gap import CELLS, conclude, gate, promised, three_groups


def main():
    t0 = time.time(); rows = []; need = least()
    for c, waves in by_country("placebo").items():
        rows.append(("leave one out", c, *promised(waves)["leave one out"])); g = three_groups(waves)
        if g:
            rows.append(("remote twins", c, *g["new vs remote"]))
    R = pd.DataFrame(rows, columns=["check", "country", "gap", "var", "n", "cells"]); R["counts"] = (R.n >= need) & (R.cells >= CELLS); R.to_csv(f"{ROOT}/results/placebo_by_country.csv", index=False, float_format="%.6g")
    q = {k: g for k, g in R[R.counts].groupby("check")}; pair = [(q[k].gap.values, q[k]["var"].values) for k in ("leave one out", "remote twins")]
    S = pd.DataFrame([dict(check=k, **conclude(*p, 0.95)) for k, p in zip(("leave one out", "remote twins"), pair)]); ok = gate(*pair)
    S["passed"] = [gate(p, p) for p in pair]; S.to_csv(f"{ROOT}/results/placebo.csv", index=False, float_format="%.6g")
    for _, s in S.iterrows():
        print(f"{s.check}: gap {100 * np.expm1(s['mean']):+.1f}% (95% interval {100 * np.expm1(s.low):+.1f} to {100 * np.expm1(s.high):+.1f}%), {s.countries} countries, spread {100 * s.spread:.1f}%, passed {s.passed}")
    for k, g in R[R.counts].groupby("check"):
        print(k + ":", ", ".join(f"{c} {100 * np.expm1(y):+.1f}±{196 * np.sqrt(v):.0f}%" for c, y, v in zip(g.country, g.gap, g["var"])))
    print("GATE", "PASSED" if ok else "FAILED: sealed values stay sealed", f"; {time.time() - t0:.0f} s"); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
