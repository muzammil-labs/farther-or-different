"""After the opening, and not announced in the rules: what other ways of correcting leave one out would have promised in 2024 and 2025. All of them
were public before these years were read (EXPLORE.md, commit faceac8 of 23 December 2026).
python design/run_d/other_ways.py      Writes design/run_d/results/now/other_ways.csv"""
import os
import sys
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import next_year as n
from other_rules import rules
NAMES = {"leave one out": "leave one out as it is", "ratio": "with the ratio", "30 nearest": "errors of the 30 nearest stations", "ratio, 30 nearest": "30 nearest, with the ratio (the combined way)"}


def main():
    n.here(); W = [w for T in n.ROUNDS["now"] for w in n.state(T, True)]; rows = []
    for place, pick in (("most remote", lambda w: w["far"]), ("all new places", lambda w: np.ones(len(w["new"]["e"]), bool))):
        P = []
        for w in W:
            f = pick(w); m = int(f.sum())
            if m:
                R = rules(w, (w["places"][0][f], w["new"]["d1"][f].astype(float), w["new"]["u"][f].astype(float)), np.full(m, 1 / m)); P.append(dict(T=w["T"], m=m, real=w["new"]["e"][f].mean(), **{k: R[k][0].mean() for k in NAMES}))
        P = pd.DataFrame(P); gap = lambda q, k: 100 * ((q.m * q[k]).sum() / (q.m * q.real).sum() - 1)
        for k, name in NAMES.items():
            rows.append(dict(places=place, way=name, both_years=gap(P, k), y2024=gap(P[P["T"] == 2020], k), y2025=gap(P[P["T"] == 2021], k)))
    D = pd.DataFrame(rows); D.to_csv(f"{HERE}/results/now/other_ways.csv", index=False, float_format="%.4g"); print("Promise against the real error, in percent:"); print(D.round(1).to_string(index=False))


if __name__ == "__main__":
    main()
