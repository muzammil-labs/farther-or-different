"""Writes the waves of the main study as three small files, so that any way of judging a map can be tried on the same truths.
python benchmark/build.py      (needs data/, that is: after src/main.py --open)
stations.csv.gz   one row for each station: number, GHCN-Daily id, latitude, longitude, height in m
rain.csv.gz       one row for each station in each wave: wave, station, new (1) or old (0), rain as ln(mm in the year + 10)
waves.csv         one row for each wave: network, last year of the old stations, year of the rain, and the variogram of the study's map
python benchmark/build.py predictors      (after environment/predictors.py build)
places.csv.gz     what is known about each station without a rain gauge: terrain, climate and greenness, 20 columns
weather.csv.gz    the weather of the year in a reanalysis for each station in each wave since 1956, 5 columns. Both for the 13 countries that count"""
import os
import pickle
import sys
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/.."); sys.path.insert(0, f"{ROOT}/src")
import common
import opened
from gap import VARIOGRAMS, weights
from geometry import split_wave


def one(net, T, r):
    """Old and new stations of a wave with their rain, and the variogram that src/gap.py chooses for it."""
    i, g, X = common.networks()[net]; old = split_wave(g, X, T, "new", None, common.has_total(g, T))[0]; new = r["new"]["st"]; y = opened.rain(g, T); q = common.saved("new", net, T)["tests"]["leave one out"]; s, nbr = q["st"][:200], q["nbr"][:200]
    c = int(np.argmin([np.mean(((weights(X, s, nbr, [v])[0] * y[nbr]).sum(1) - y[s]) ** 2) for v in VARIOGRAMS])); assert np.isfinite(y[old]).all() and np.isfinite(y[new]).all()
    return g, old, new, y, VARIOGRAMS[c]


def digits(D, n=4):
    """Numbers with n digits: enough for a predictor, and small on disk."""
    return D.apply(lambda c: c.map(lambda v: f"{v:.{n}g}"))


def predictors():
    S = pd.read_csv(f"{HERE}/stations.csv.gz").set_index("station"); R = pd.read_csv(f"{HERE}/rain.csv.gz"); W = pd.read_csv(f"{HERE}/waves.csv").set_index("wave"); P, Y = (pickle.load(open(f"{ROOT}/environment/data/{f}.pkl", "rb")) for f in ("static", "yearly")); S = S[S.id.isin(P.index)]; W = W[(W.open_by >= 1956) & W.country.isin(pd.read_csv(f"{ROOT}/results/countries_new.csv").query("tests").country)]; R = R[R.wave.isin(W.index)]
    p = P.loc[S.id]; p.index = S.index; p = p[p.index.isin(R.station)]; digits(p).to_csv(f"{HERE}/places.csv.gz"); parts = []
    for k, q in R.groupby("wave"):
        y = Y[W.rain_of[k]].loc[S.id[q.station]].reset_index(drop=True); y.insert(0, "station", q.station.values); y.insert(0, "wave", k); parts.append(y)
    D = pd.concat(parts); D[list(D.columns[2:])] = digits(D[list(D.columns[2:])]); D.to_csv(f"{HERE}/weather.csv.gz", index=False); print(len(p), "stations,", len(D), "rows,", D.wave.nunique(), "waves;", ", ".join(f"{f} {os.path.getsize(f'{HERE}/{f}') / 1e6:.1f} MB" for f in ("places.csv.gz", "weather.csv.gz")))


if __name__ == "__main__" and "predictors" in sys.argv[1:]:
    predictors()
elif __name__ == "__main__":
    number, S, R, W = {}, [], [], []
    for k, (net, T, r, e) in enumerate(pickle.load(open(f"{ROOT}/data/main.pkl", "rb")), 1):
        g, old, new, y, v = one(net, T, r); at = np.r_[old, new]
        for j in at:
            if g.id.values[j] not in number:
                number[g.id.values[j]] = len(number) + 1; S.append((len(number), g.id.values[j], g.lat.values[j], g.lon.values[j], g.elev.values[j]))
        R.append(pd.DataFrame(dict(wave=k, station=[number[a] for a in g.id.values[at]], new=np.r_[np.zeros(len(old), int), np.ones(len(new), int)], rain=y[at].round(4)))); W.append(dict(wave=k, country=net[:2], network=net, open_by=T, rain_of=T + 4, range_km=v[0], nugget_share=v[1], old=len(old), new=len(new)))
    pd.DataFrame(S, columns=["station", "id", "lat", "lon", "height"]).to_csv(f"{HERE}/stations.csv.gz", index=False, float_format="%.4f"); pd.concat(R).to_csv(f"{HERE}/rain.csv.gz", index=False, float_format="%.4f"); pd.DataFrame(W).to_csv(f"{HERE}/waves.csv", index=False)
    print(len(S), "stations,", sum(len(q) for q in R), "rows,", len(W), "waves;", ", ".join(f"{f} {os.path.getsize(f'{HERE}/{f}') / 1e6:.1f} MB" for f in ("stations.csv.gz", "rain.csv.gz", "waves.csv")))
