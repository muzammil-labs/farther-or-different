"""Looked at after the opening: the maps from the 100 oldest stations by country, and how much of that sample was drawn by lot.
Where the 100th station opened in the same year as others that were left out, the order among them is random.
python clustered/after.py      (needs the yearly totals) Writes clustered/results/oldest_by_country.csv"""
import os
import sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import pandas as pd
import unread
import common
import maps
WAYS = ["leave one out", "target weighting, nine ways of hiding", "profile over distance", "ratio"]

if __name__ == "__main__":
    M = pd.read_csv(f"{HERE}/results/oldest_maps.csv"); rows = []
    for year, q in M.groupby("year"):
        rain, full = (unread.rain_of if year in unread.YEARS else maps.rain_of)(int(year))
        for net, country in zip(q.net, q.country):
            i, g, X = common.networks()[net]; at = maps.first_of_each_place(X, g["first"].values, np.where(full(g) & np.isfinite(rain(g)))[0]); f = np.sort(g["first"].values[at]); sure, cohort = (f < f[99]).sum(), (f == f[99]).sum(); rows.append(dict(country=country, last_year=f[99], by_lot=0 if sure + cohort == 100 else 100 - sure, later=100 * (f > f[99]).sum() / (len(f) - 100)))
    L = pd.DataFrame(rows); S = M.groupby("country")[["real", *WAYS]].sum(); T = (100 * (S[WAYS].div(S.real, axis=0) - 1)).join(L.groupby("country").mean()).join(M.groupby("country").agg(maps=("real", "size"), stations=("stations", "median"))); T.loc["mean over maps"] = {k: L[k].mean() for k in ("last_year", "by_lot", "later")} | dict(maps=len(M)); T.to_csv(f"{HERE}/results/oldest_by_country.csv", float_format="%.4g"); print(T.round(1).to_string()); q = T.iloc[:-1]; print("ratio nearer than leave one out in", (np.abs(np.log1p(q.ratio / 100)) < np.abs(np.log1p(q["leave one out"] / 100))).sum(), "of", len(q), "countries")
