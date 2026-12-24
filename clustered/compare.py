"""Averages of clustered/maps.py: how far each promise was off, by design, averaged over countries, and how far it was off for one map.
As in the main study, a country's gap is ln(sum of promises / sum of real errors) over its maps. The years are the units for its variance.
Countries with fewer than four years do not count. Verdicts as there: right within 10% if the 90% interval lies inside a factor of 1.1, else too hopeful or
too gloomy if the 99% interval excludes zero, else unclear.
python clustered/compare.py clustered/results/maps_1906_2023.csv"""
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats as st
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/.."); sys.path.insert(0, f"{ROOT}/src")
from gap import LIMIT, overall
YEARS = 4; pct = lambda v: 100 * np.expm1(v)
WAYS = ["leave one out", "ten random folds", "200 km blocks", "distance matching", "matched folds", "target weighting", "target weighting, nine ways of hiding", "weighting by sampling intensity", "model with uneven variance", "profile over distance", "ratio, variogram of the map", "ratio", "ratio, aimed", "combined"]


def average(R, way):
    """Average gap over countries with a Hartung-Knapp interval; the variance of a country comes from its years."""
    Q = R[["country", "year", "real", way]].dropna(); g = np.log(Q[way] / Q.real); T = Q.groupby("country")[["real", way]].sum(); y = Q.groupby(["country", "year"])[["real", way]].sum(); d = y[way] / T[way].reindex(y.index, level=0) - y.real / T.real.reindex(y.index, level=0); c = d.groupby("country"); n = c.size(); k = n >= YEARS
    m, v = np.log(T[way] / T.real)[k], (n / (n - 1) * c.agg(lambda x: (x ** 2).sum()))[k]
    mu, se, tau, n = overall(m.values, np.maximum(v.values, 1e-6)); h, H = (st.t.ppf(q, n - 1) * se for q in (0.95, 0.995)); return dict(countries=n, gap=pct(mu), low90=pct(mu - h), high90=pct(mu + h), low99=pct(mu - H), high99=pct(mu + H), verdict="right within 10%" if abs(mu) + h < LIMIT else "unclear" if abs(mu) <= H else "too hopeful" if mu < 0 else "too gloomy", spread=100 * tau, off_in_a_country=pct(m.abs().mean()), off_for_one_map=pct(np.sqrt((g ** 2).mean())))


def table(R, ways=WAYS):
    rows = [dict(places=p, design=d, way=w, **average(q[q.design == d], w)) for p, q in (("all countries", R), ("without the United States", R[R.country != "US"])) for d in R.design.unique() for w in ways if w in R]; return pd.DataFrame(rows)


if __name__ == "__main__":
    R = pd.read_csv(sys.argv[1]); T = table(R); T.to_csv(sys.argv[1].replace("maps_", "gaps_"), index=False, float_format="%.5g"); print(len(R), "maps,", R.country.nunique(), "countries"); t = T.assign(text=[f"{g:+.0f} ({a:+.0f}, {b:+.0f})" for g, a, b in zip(T.gap, T.low90, T.high90)], one=[f"{a:.0f} / {b:.0f}" for a, b in zip(T.off_in_a_country, T.off_for_one_map)])
    for p, q in t.groupby("places", sort=False):
        print(f"\n{p}: gap in percent with 90% interval, {q.countries.min()} to {q.countries.max()} countries"); print(q.pivot(index="way", columns="design", values="text").loc[[w for w in WAYS if w in R], R.design.unique()].to_string()); print("\noff in a typical country / for one map, whatever the sign, in percent"); print(q.pivot(index="way", columns="design", values="one").loc[[w for w in WAYS if w in R], R.design.unique()].to_string())
