"""Looked at after the opening:
1. the maps from the 100 oldest stations by country, and how much of that sample was drawn by lot. Where the 100th station opened in the same year as
   others that were left out, the order among them is random;
2. the same maps in the 14 unread years alone. The other 42 of the 56 years had been open, though not for such maps;
3. how much of the gauged area is empty when half of the stations are left out.
python clustered/after.py      (needs the yearly totals) Writes clustered/results/oldest_by_country.csv, oldest_in_unread_years.csv and empty_area.csv"""
import os
import sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import pandas as pd
import unread
import common
import compare
import maps
WAYS = ["leave one out", "target weighting, nine ways of hiding", "profile over distance", "ratio"]

if __name__ == "__main__":
    M = pd.read_csv(f"{HERE}/results/oldest_maps.csv"); rows = []
    for year, q in M.groupby("year"):
        rain, full = (unread.rain_of if year in unread.YEARS else maps.rain_of)(int(year))
        for net, country in zip(q.net, q.country):
            i, g, X = common.networks()[net]; at = maps.first_of_each_place(X, g["first"].values, np.where(full(g) & np.isfinite(rain(g)))[0]); f = np.sort(g["first"].values[at]); sure, cohort = (f < f[99]).sum(), (f == f[99]).sum(); rows.append(dict(country=country, last_year=f[99], by_lot=0 if sure + cohort == 100 else 100 - sure, later=100 * (f > f[99]).sum() / (len(f) - 100)))
    L = pd.DataFrame(rows); S = M.groupby("country")[["real", *WAYS]].sum(); T = (100 * (S[WAYS].div(S.real, axis=0) - 1)).join(L.groupby("country").mean()).join(M.groupby("country").agg(maps=("real", "size"), stations=("stations", "median"))); T.loc["mean over maps"] = {k: L[k].mean() for k in ("last_year", "by_lot", "later")} | dict(maps=len(M)); T.to_csv(f"{HERE}/results/oldest_by_country.csv", float_format="%.4g"); print(T.round(1).to_string()); q = T.iloc[:-1]; print("ratio nearer than leave one out in", (np.abs(np.log1p(q.ratio / 100)) < np.abs(np.log1p(q["leave one out"] / 100))).sum(), "of", len(q), "countries")
    A = compare.table(M[M.year.isin(unread.YEARS)]); A.to_csv(f"{HERE}/results/oldest_in_unread_years.csv", index=False, float_format="%.5g"); print("\nin the 14 unread years alone:", int(M.year.isin(unread.YEARS).sum()), "maps"); print(A[A.places == "all countries"][["way", "countries", "gap", "low90", "high90", "verdict"]].round(1).to_string(index=False)); V = unread.verdicts_old(M[M.year.isin(unread.YEARS)]); print(V.to_string(index=False)); rows = []
    for year in unread.YEARS:
        rain, full = unread.rain_of(year)
        for net, (i, g, X) in common.networks().items():
            at = np.where(full(g) & np.isfinite(rain(g)))[0]
            if len(at) >= maps.LEAST:
                at = maps.first_of_each_place(X, g["first"].values, at)
            if len(at) >= maps.LEAST:
                P, lat, lon = X[at], g.lat.values[at], g.lon.values[at]; ix, n = np.unique(np.floor(lat) * 1000 + np.floor(lon), return_inverse=True, return_counts=True)[1:]; a = np.cos(np.radians(np.floor(lat) + 0.5)) / n[ix]
                for k in range(maps.DRAWS):
                    c = np.random.default_rng([common.SEED, 5, i, year, 3, k]).integers(len(P)); half = np.argsort(np.linalg.norm(P - P[c], axis=1))[:len(P) // 2]; rows.append(dict(net=net, year=year, draw=k, empty_share=100 * (1 - a[half].sum() / a.sum())))
    E = pd.DataFrame(rows); E.to_csv(f"{HERE}/results/empty_area.csv", index=False, float_format="%.4g"); print(f"\nshare of the gauged area without the map's stations when half of the network is left out: mean {E.empty_share.mean():.0f}%, {E.empty_share.min():.0f} to {E.empty_share.max():.0f}% over {len(E)} maps")
