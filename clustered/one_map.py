"""EXPLORATORY, 24 December 2026. How far each promise is off for ONE map from 100 stations, as it is and once it is corrected by its ratio, with the closest rivals
beside it: the root mean square of ln(promise / truth), given as a factor. All five samples count alike in the last column.
python clustered/one_map.py      (after clustered/foretell.py, agree.py and rivals.py) Writes clustered/results/one_map.csv"""
import os
import sys
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from agree import CHOSEN, add
from foretell import WAYS
D = ("random", "moderate", "strong", "half", "oldest")


def miss(promise, truth, design):
    q = np.log(promise / truth) ** 2; m = q.groupby(design).mean().loc[list(D)]; return [*np.exp(np.sqrt(m)), np.exp(np.sqrt(m.mean()))]


if __name__ == "__main__":
    R, V = add(pd.read_csv(f"{HERE}/results/foretold_maps.csv")), pd.read_csv(f"{HERE}/results/rivals_maps.csv"); k = ["net", "year", "design", "draw"]; assert (R[k].values == V[k].values).all() and np.allclose(R.real, V.real, rtol=1e-4); rows = []
    for w in WAYS:
        rows += [("mean absolute error", w, "as it is", *miss(R[w], R.real, R.design)), ("mean absolute error", w, "corrected", *miss(R[w + ", corrected"], R.real, R.design))]
    rows += [("mean absolute error", CHOSEN, "as it is", *miss(R[CHOSEN], R.real, R.design))]
    for c in V:
        if c.split(",")[0] in ("leave one out", "divided", "corrected", "Pronzato and Rendas", "plain error of the model"):
            s = c.endswith("squares"); rows.append(("root mean square" if s else "mean absolute error", "rivals: " + c.replace(", squares", ""), "", *miss(V[c], V.real_square if s else V.real, V.design)))
    T = pd.DataFrame(rows, columns=["judged_on", "way", "state", *D, "all five"]); T.to_csv(f"{HERE}/results/one_map.csv", index=False, float_format="%.5g"); print(T.round(2).to_string(index=False)); q = T[T.state != ""].pivot(index="way", columns="state", values="all five").dropna(); print("nearer once corrected:", int((q["corrected"] < q["as it is"]).sum()), "of", len(q))
