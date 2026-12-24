"""EXPLORATORY, written on 24 December 2026 after the opening of the third trial. What the ratio of a test is good for, on the maps from 100 stations.
1. Do the nine tests agree once each promise is divided by its ratio? That alone says little about the truth: the variogram behind the stated uncertainty is
   chosen so that errors are proportional to it at the hidden stations. The gaps against the real error are what counts.
2. What if a mapmaker works out all nine ratios and uses the promise of the test whose ratio is nearest to 1, as it is? What if the test is fixed beforehand?
   And what if the choice goes by the distance to the nearest station, or by the uncertainty under the variogram of the map itself?
No choice was tuned: the nine tests, their settings and the ratios are those of clustered/foretell.py.
python clustered/agree.py      (after clustered/foretell.py) Writes clustered/results/agree.csv (one row for each sample and way) and clustered/results/agree_range.csv"""
import os
import sys
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import compare
from foretell import WAYS
CHOSEN, BOTH = "the test whose ratio is nearest to 1", "the same, corrected"; RIVALS = {"distance": "the test whose distances fit best", "variogram of the map": "the test whose ratio is nearest to 1 with the map's variogram"}; EIGHT = "the test whose ratio is nearest to 1, without the profile"


def add(R):
    R = R.copy(); i = np.arange(len(R))
    for by, name in (("foretold", CHOSEN), *RIVALS.items()):
        f = R[[f"{w}: {by}" for w in WAYS]].values; k = np.nanargmin(np.abs(np.log(f)), 1); R[name] = R[WAYS].values[i, k]; R[f"chosen by {by}"] = [WAYS[j] for j in k]
        if by == "foretold":
            R[BOTH] = R[name] / f[i, k]; R["chosen"] = R[f"chosen by {by}"]
    k = [w for w in WAYS if w != "profile over distance"]; f = R[[f"{w}: foretold" for w in k]].values; R[EIGHT] = R[k].values[i, np.nanargmin(np.abs(np.log(f)), 1)]
    for w in WAYS:
        R[w + ", corrected"] = R[w] / R[w + ": foretold"]
    return R


if __name__ == "__main__":
    R = add(pd.read_csv(f"{HERE}/results/foretold_maps.csv")); rows = []
    for d in R.design.unique():
        q = R[R.design == d]
        for w in [*WAYS, *(w + ", corrected" for w in WAYS), CHOSEN, BOTH, *RIVALS.values(), EIGHT]:
            rows.append(dict(design=d, way=w, **compare.average(q, w)))
    A = pd.DataFrame(rows); A.to_csv(f"{HERE}/results/agree.csv", index=False, float_format="%.5g"); T = A.set_index(["design", "way"]); out = []
    for d in R.design.unique():
        for name, ways in (("as they are", WAYS), ("corrected", [w + ", corrected" for w in WAYS])):
            g = T.loc[d].loc[ways]; q = np.log(R[R.design == d][ways].dropna()); out.append(dict(design=d, promises=name, lowest=g.gap.min(), highest=g.gap.max(), typical_gap=np.sqrt((g.gap ** 2).mean()), off_in_a_country=g.off_in_a_country.mean(), off_for_one_map=g.off_for_one_map.mean(), spread_of_the_ways_for_one_map=100 * np.expm1(np.sqrt(q.var(axis=1, ddof=1).mean()))))
    G = pd.DataFrame(out); G.to_csv(f"{HERE}/results/agree_range.csv", index=False, float_format="%.4g"); print(G.round(1).to_string(index=False)); print()
    show = lambda c: A.pivot(index="way", columns="design", values=c).loc[[*WAYS, *(w + ", corrected" for w in WAYS), CHOSEN, BOTH, *RIVALS.values(), EIGHT], R.design.unique()].round(1).to_string()
    for c in ("gap", "off_in_a_country", "off_for_one_map"):
        print(c); print(show(c)); print()
    print(T.xs(CHOSEN, level=1)[["gap", "low90", "high90", "verdict"]].round(1).to_string()); print(T.xs(BOTH, level=1)[["gap", "low90", "high90", "verdict"]].round(1).to_string()); print(R.groupby("design").chosen.value_counts(normalize=True).mul(100).round(0).unstack(0).fillna(0).to_string())
    for name in (*RIVALS.values(), EIGHT):
        print(name); print(T.xs(name, level=1)[["gap", "low90", "high90", "verdict"]].round(1).to_string())
