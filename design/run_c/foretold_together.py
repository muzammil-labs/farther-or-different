"""What the ratio foretells for leave one out from places alone, with all waves taken together, as the verdicts take them. from_the_lists.py gives
the averages over countries. Each wave counts by its new stations here, because its promise is not known yet. No temperature is read.
python design/run_c/foretold_together.py      Writes design/run_c/foretold_together.csv"""
from multiprocessing import Pool
import numpy as np
import pandas as pd
from from_the_lists import HERE, NETS, VARIOGRAMS, WAVES, one

if __name__ == "__main__":
    with Pool(2) as p:
        R = [r for r in p.map(one, [(k, T) for k, g in NETS.items() if len(g) >= 52 for T in WAVES], chunksize=4) if r]
    size = {c: (sum(r["new"] for r in R if r["country"] == c), len(set().union(*(r["cells"] for r in R if r["country"] == c)))) for c in {r["country"] for r in R}}; R = [r for r in R if size[r["country"]][0] >= 10 and size[r["country"]][1] >= 5]; rows = []
    for use, count in (("opened later", "new"), ("most remote", "far")):
        for v, (km, nugget) in enumerate(VARIOGRAMS):
            q = [(r[count], r["out"][use, "leave one out"][v]) for r in R if r[count] and (use, "leave one out") in r["out"]]; m, x = np.array(q).T; rows.append(dict(use=use, range_km=km, nugget=nugget, waves=len(q), stations=int(m.sum()), foretold=100 * (m.sum() / (m * np.exp(-x)).sum() - 1)))
    T = pd.DataFrame(rows); T.to_csv(f"{HERE}/foretold_together.csv", index=False, float_format="%.3g"); print(T.groupby("use").foretold.agg(["min", "median", "max"]).round(1).to_string()); print(T.groupby("use")[["waves", "stations"]].first().to_string()); print("variograms that foretell less than 10% (factor 1.1) at the most remote places:", int((T[T.use == "most remote"].foretold > 100 * (1 / 1.1 - 1)).sum()), "of", len(VARIOGRAMS))
