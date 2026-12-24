"""Only stations with a nearly full year count in this study: 56% of the new and 75% of the old station-years. Are the others harder to map? Their own
rain is not looked at. Instead the new stations that did count are split by what they did three years later: a full year again, gaps, or closed.
Exploratory, written on 24 December 2026.   python checks/stations_with_gaps.py      Writes checks/stations_with_gaps.csv"""
import os
import pickle
import sys
import numpy as np
import pandas as pd
from scipy import stats as st
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, f"{ROOT}/src")
import common
from gap import overall
rows = []
for net, T, r, e in pickle.load(open(f"{ROOT}/data/main.pkl", "rb")):
    if T + 7 <= 2023:
        g = common.networks()[net][1]; s = r["new"]["st"]; full, open_ = common.has_total(g, T + 3)[s], g["last"].values[s] >= T + 7; rows.append(pd.DataFrame(dict(country=net[:2], wave=f"{net}{T}", cell=r["new"]["cell"], later=np.where(full, "full year", np.where(open_, "gaps", "closed")), error=e["new"] / e["tests"]["leave one out"].mean())))
D = pd.concat(rows); print("real error over leave-one-out's promise, by what the station did three years later"); print(D.groupby("later").error.agg(["mean", "size"]).round(3).to_string()); out = []
for c, q in D.groupby("country"):
    a, b = q[q.later == "full year"], q[q.later == "gaps"]; m = a.groupby("wave").error.mean(); b = b[b.wave.isin(m.index)]
    if len(a) >= 20 and len(b) >= 20:                                                 # within waves, so that easy and hard years weigh alike
        part = lambda k: (k.assign(z=k.error / k.error.mean() - 1).groupby("cell").z.sum() ** 2).sum() / len(k) ** 2; out.append(dict(country=c, with_gaps=len(b), ratio=np.log(b.error.mean() / np.average(m.loc[b.wave])), var=part(a) + part(b)))
O = pd.DataFrame(out); mu, se, tau, k = overall(O.ratio.values, O["var"].values); h = st.t.ppf(0.975, k - 1) * se; pct = lambda v: 100 * np.expm1(v)
O = pd.concat([O.assign(larger=pct(O.ratio)), pd.DataFrame([dict(country="average", with_gaps=O.with_gaps.sum(), ratio=mu, var=se ** 2, larger=pct(mu), low=pct(mu - h), high=pct(mu + h))])]); O.to_csv(f"{ROOT}/checks/stations_with_gaps.csv", index=False, float_format="%.4g"); print(O.round(3).to_string(index=False))
