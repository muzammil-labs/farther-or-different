"""How good is a way of judging maps? Try it where the truth is known: at stations that opened later.

A map is made from the stations open by some year. A method sees these stations, and only the places of the new ones, and promises the map's mean
absolute error there. The score compares the promise with the error really found, over 278 waves in 15 countries, 13 of which count.

    from score import score, left_out
    def leave_one_out(old, new, predict):
        return left_out(old, 1).mean()
    print(score(leave_one_out))

old       a table of the open stations: lat, lon, height, rain, with rain as ln(mm in the year + 10). old.attrs holds the wave
new       a table of the places to judge: lat, lon, height. Their rain is not in it
predict   the map: predict(old, new) gives the rain at the places. By default the kriging of the study. Give score() another map to judge that one
A method returns one number, or one promise for each new place. If it cannot judge a map it returns nan, and that map is left out.
With score(..., predictors=True) both tables also hold 25 columns that no rain gauge has touched: terrain, sea, climate, greenness and the weather of
the year (see environment/predictors.py), for the 143 waves since 1956. forest() is a map made from them.

python benchmark/score.py        scores four methods in about a minute"""
import os
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/.."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore"]
from gap import weights
from geometry import NK, xyz
from maptests import block_of
import three_uses


def waves(countries=None, predictors=False):
    """The waves one by one: stations that were open, places of the new ones, and the rain found there later."""
    S = pd.read_csv(f"{HERE}/stations.csv.gz").set_index("station")[["lat", "lon", "height"]]; R = pd.read_csv(f"{HERE}/rain.csv.gz"); W = pd.read_csv(f"{HERE}/waves.csv").set_index("wave")
    if predictors:
        P = pd.read_csv(f"{HERE}/places.csv.gz").set_index("station"); Y = pd.read_csv(f"{HERE}/weather.csv.gz"); S = P.join(S[["lat", "lon"]]); R = R[R.wave.isin(Y.wave)].merge(Y, on=["wave", "station"], validate="one_to_one")
    for k, q in R.groupby("wave"):
        w = W.loc[k]
        if countries is None or w.country in countries:
            q = q.join(S, on="station"); old, new = (q[q.new == v].drop(columns=["wave", "station", "new"]).reset_index(drop=True) for v in (0, 1)); truth = new.pop("rain").values; old.attrs = new.attrs = dict(wave=k, **w.to_dict()); yield old, new, truth


def _krige(known, values, to, near, v):
    n = len(known); X = np.r_[known, to]; at = n + np.arange(len(to)); return np.concatenate([(weights(X, at[i:i + 4000], near[i:i + 4000], [v])[0] * values[near[i:i + 4000]]).sum(1) for i in range(0, len(to), 4000)])


def kriging(old, new):
    """The map of the study: ordinary kriging from the 16 nearest stations, with the variogram chosen for this wave."""
    A, B = xyz(old.lat, old.lon), xyz(new.lat, new.lon); v = (old.attrs["range_km"], old.attrs["nugget_share"]); return _krige(A, old.rain.values, B, cKDTree(A).query(B, k=NK)[1], v)


def forest(old, new):
    """The forest of Section 6 of the paper: a random forest on the 25 predictors, without coordinates."""
    from sklearn.ensemble import RandomForestRegressor
    use = [c for c in new if c not in ("lat", "lon")]; assert len(use) == 25, "needs predictors=True"; return RandomForestRegressor(200, min_samples_leaf=5, max_features=1 / 3, max_samples=min(3000, len(old)), random_state=0, n_jobs=-1).fit(old[use].values, old.rain.values).predict(new[use].values)


def left_out(old, m=1, sample=3000, seed=0):
    """Errors of that kriging at old stations when each is predicted without itself and its m - 1 nearest neighbours."""
    A = xyz(old.lat, old.lon); s = np.random.default_rng(seed).permutation(len(A))[:sample]; near = cKDTree(A).query(A[s], k=NK + m)[1][:, m:]; return np.abs(_krige(A, old.rain.values, A[s], near, (old.attrs["range_km"], old.attrs["nugget_share"])) - old.rain.values[s])


def folds(old, fold, predict):
    """Errors of any map at old stations, each predicted from the other folds. fold: one label for each station."""
    e = np.full(len(old), np.nan)
    for k in np.unique(fold):
        h = fold == k
        if (~h).sum() >= 2 * NK:
            train = old[~h].reset_index(drop=True); train.attrs = old.attrs; e[h] = np.abs(predict(train, old[h].drop(columns="rain")) - old.rain.values[h])
    return e[np.isfinite(e)]


def score(method, predict=kriging, places="all", countries=None, predictors=False):
    """Gap between promise and real error in percent, averaged over countries as in the paper, with 99% and 90% intervals and the verdict: right
    within 10%, too hopeful or too gloomy, or unclear. The intervals hold the chance in the real errors, not that in the promises.
    places: "all" new stations, or the most "remote" ones, farther from the nearest gauge than 90% of the old stations are from theirs."""
    items = []
    for old, new, truth in waves(countries, predictors):
        A, B = xyz(old.lat, old.lon), xyz(new.lat, new.lon); tree = cKDTree(A); keep = np.ones(len(B), bool) if places == "all" else tree.query(B)[0] > np.quantile(tree.query(A, k=2)[0][:, 1], 0.9)
        if keep.any():
            to = new[keep].reset_index(drop=True); to.attrs = new.attrs; p = np.asarray(method(old, to, predict), float)
            if not np.isfinite(p).all():
                continue
            real = np.abs(np.asarray(predict(old, to)) - truth[keep]); n = len(real); cell = np.array([f"{int(a // 3)}_{int(b // 3)}" for a, b in zip(to.lat, to.lon)]); even = np.full(n, 1 / n)
            items.append((old.attrs["country"], three_uses.parts(p, even, cell, n) if p.ndim else (np.full(1, n * float(p)), np.array(["all"]), np.ones(1)), three_uses.parts(real, even, cell, n), n, cell))
    R = three_uses.by_country(items); a = three_uses.average(R, v="var2"); word = {"same": "right within 10%", "different by less than 10%": "right within 10%", "different": "too hopeful" if a["direction"] < 0 else "too gloomy"}.get(a["verdict"], a["verdict"])
    return pd.Series(dict(gap=round(a["gap"], 1), low=round(a["low"], 1), high=round(a["high"], 1), low90=round(a["low90"], 1), high90=round(a["high90"], 1), verdict=word, countries=a["countries"], stations=a["stations"]))


EXAMPLES = {
    "leave one out": lambda old, new, predict: left_out(old, 1).mean(),
    "leave three out": lambda old, new, predict: left_out(old, 3).mean(),
    "ten random folds": lambda old, new, predict: folds(old, np.random.default_rng(0).integers(0, 10, len(old)), predict).mean(),
    "ten folds of 200 km squares": lambda old, new, predict: folds(old, (lambda b: np.random.default_rng(0).permutation(b.max() + 1)[b] % 10)(np.unique(block_of(old.lat, old.lon), return_inverse=True)[1]), predict).mean()}


if __name__ == "__main__":
    for places in ("all", "remote"):
        print(f"\nNew stations: {places}"); print(pd.DataFrame({k: score(f, places=places) for k, f in EXAMPLES.items()}).T.to_string(), flush=True)
