"""EXPLORATORY, written on 24 December 2026. What the uncertainty ratio foretells where it cannot be checked here: maps from the public gauges of Arabia, for whole
countries. It needs places only. No rain value of Arabia is read, and nothing is known about the real error there.
Stations: those of GHCN-Daily that report rain in 2023 or later (list of 11 December 2026). Places of use: random points within the borders of Natural Earth
(public domain, 1:110 million), in arabia_places.csv and arabia_borders.csv. The variogram behind the stated uncertainty cannot be chosen without rain, so all those that were chosen for the
278 waves of the study are tried, and those that REML gave. Map: ordinary kriging from the 16 nearest stations, as in the study.
python explore/arabia.py  ->  results/arabia.csv, results/arabia_networks.csv, results/arabia_most_frequent.csv, figures/paper_11_arabia.png"""
import collections
import importlib.util
import os
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); spec = importlib.util.spec_from_file_location("map_error", f"{ROOT}/tool/map_error.py"); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
AREAS = {"Saudi Arabia": (["SA"], ["SAU"]), "Oman": (["MU"], ["OMN"]), "Saudi Arabia, Oman, United Arab Emirates, Qatar and Kuwait": (["SA", "MU", "AE", "QA", "KU"], ["SAU", "OMN", "ARE", "QAT", "KWT"])}


def stations(codes):
    last = collections.defaultdict(int)
    for line in open(f"{ROOT}/data_meta/ghcnd-inventory.txt"):
        if line[:2] in codes and line[31:35] == "PRCP":
            last[line[:11]] = int(line[41:45])
    return np.array([(float(line[21:30]), float(line[12:20])) for line in open(f"{ROOT}/data_meta/ghcnd-stations.txt") if last.get(line[:11], 0) >= 2023])


def parts(X, target, nbr, map_variogram, ranges):
    """What is needed to state the uncertainty of the map under any range and nugget share, as in the tool, with ranges in km."""
    m.RANGES = tuple(ranges); _, a, q = m.krige(X, np.zeros(len(X)), target, nbr, map_variogram, 1.0); return a, q


def network(codes):
    """The gauges, their places in km, and for each its 16 nearest neighbours."""
    S = stations(codes); X = m.places(*S.T); k = np.sort(np.unique(np.round(X, 1), axis=0, return_index=True)[1]); S, X = S[k], X[k]; T = cKDTree(X); near = T.query(X, k=17)[1]; return S, X, T, np.array([[j for j in n if j != i][:16] for i, n in enumerate(near)])


def draw():
    """The factor by which the promise of leave one out would have to be multiplied at each place, under the variogram that the study chose most often."""
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; from matplotlib.colors import LinearSegmentedColormap, LogNorm; from matplotlib.path import Path; import sys
    sys.path[:0] = [f"{ROOT}/src"]; q = importlib.util.spec_from_file_location("study_figures", f"{ROOT}/src/figures.py"); f = importlib.util.module_from_spec(q); q.loader.exec_module(f); f.style()
    top = pd.read_csv(f"{ROOT}/results/exploratory_variograms_chosen.csv").groupby(["range_km", "nugget"]).size().sort_values(ascending=False); (reach, nugget), times = top.index[0], int(top.iloc[0]); P, B = pd.read_csv(f"{ROOT}/explore/arabia_places.csv"), pd.read_csv(f"{ROOT}/explore/arabia_borders.csv"); out = []
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 3.35), gridspec_kw=dict(width_ratios=[1.62, 1], wspace=0.16)); fig.subplots_adjust(left=0.06, right=0.99, top=0.9, bottom=0.27); col = LinearSegmentedColormap.from_list("promise", [f.BLUE, "#8FB3D3", "#F1F1F1", "#EBA98A", f.ORANGE]); norm = LogNorm(1 / 2.2, 2.2)
    for ax, letter, (name, codes, iso) in zip(axes, "ab", (("Saudi Arabia", ["SA"], "SAU"), ("Oman", ["MU"], "OMN"))):
        S, X, T, near = network(codes); rings = [g[["lon", "lat"]].values for _, g in B[B.country == iso].groupby("ring")]; lo, hi = np.vstack(rings).min(0), np.vstack(rings).max(0); lon, lat = np.meshgrid(np.arange(lo[0], hi[0], 0.05), np.arange(lo[1], hi[1], 0.05)); inside = np.zeros(lon.size, bool)
        for ring in rings:
            inside |= Path(ring).contains_points(np.c_[lon.ravel(), lat.ravel()])
        h = m.stated(*parts(X, X, near, (150.0, 0.3), [reach]), 0, nugget).mean(); at = lambda a, b: m.stated(*(lambda Z: parts(X, Z, T.query(Z, k=16)[1], (150.0, 0.3), [reach]))(m.places(a, b)), 0, nugget) / h
        F = np.full(lon.size, np.nan); F[inside] = at(lon.ravel()[inside], lat.ravel()[inside]); F = F.reshape(lon.shape); im = ax.pcolormesh(lon, lat, F, cmap=col, norm=norm, shading="nearest", rasterized=True); c = ax.contour(lon, lat, F, levels=[1, 1.5], colors=["#4A4A4A"], linewidths=[0.8, 0.8], linestyles=["-", "--"])
        [ax.plot(*np.vstack([ring, ring[:1]]).T, color="#4A4A4A", lw=0.7) for ring in rings]; ax.scatter(*S.T, s=13, facecolor="white", edgecolor="black", linewidth=0.8, zorder=4); ax.set_aspect(1 / np.cos(np.radians(lat.mean()))); ax.set_xlim(lo[0] - 0.5, hi[0] + 0.5); ax.set_ylim(lo[1] - 0.5, hi[1] + 0.5); ax.axis("off")
        Q = P[P.country == iso]; d = T.query(m.places(Q.lon, Q.lat))[0]; u = at(Q.lon, Q.lat); out.append((name, len(S), reach, nugget, times, u.mean(), u[d >= np.quantile(d, 0.9)].mean(), np.nanmin(F), np.nanmax(F), 100 * (u > 1.5).mean())); ax.set_title(f"{name}, {len(S)} gauges", loc="left", fontsize=9); ax.text(-0.02, 1.02, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", ha="right", va="bottom")
        ax.text(0.0, -0.01, f"on average {u.mean():.2f}×", transform=ax.transAxes, fontsize=8, va="top")
    bar = fig.add_axes([0.25, 0.135, 0.5, 0.03]); k = fig.colorbar(im, cax=bar, orientation="horizontal"); ticks = [0.5, 0.7, 1, 1.5, 2]; k.set_ticks(ticks, labels=[f"{t:g}×" for t in ticks]); k.ax.minorticks_off(); k.set_label("Error to expect, against the promise of leave one out", fontsize=8); k.ax.tick_params(labelsize=7.5); k.outline.set_linewidth(0.5)
    O = pd.DataFrame(out, columns=["area", "stations", "range_km", "nugget", "waves_that_chose_it", "whole_area", "tenth_farthest", "lowest", "highest", "percent_of_area_over_1_5"]); O.to_csv(f"{ROOT}/results/arabia_most_frequent.csv", index=False, float_format="%.4g"); print(O.to_string()); fig.savefig(f"{ROOT}/figures/paper_11_arabia.png"); return fig


if __name__ == "__main__":
    draw()
    P = pd.read_csv(f"{ROOT}/explore/arabia_places.csv"); V = {"chosen by hiding stations": pd.read_csv(f"{ROOT}/results/exploratory_variograms_chosen.csv"), "REML": pd.read_csv(f"{ROOT}/results/model_error_fits_rain.csv")}; ranges = sorted(set(np.concatenate([v.range_km for v in V.values()]))); rows, net = [], []
    share = {"SAU": 1.0, "OMN": 0.144, "ARE": 0.039, "QAT": 0.0054, "KWT": 0.0083}                       # land area against that of Saudi Arabia (2.15 million square km)
    for name, (codes, iso) in AREAS.items():
        S = stations(codes); X = m.places(*S.T); X = X[np.sort(np.unique(np.round(X, 1), axis=0, return_index=True)[1])]; Q = P[P.country.isin(iso)]; Z = m.places(Q.lon, Q.lat); w = Q.country.map(share) / Q.country.map(Q.country.value_counts()); w = (w / w.sum()).values
        T = cKDTree(X); near = T.query(X, k=17)[1]; near = np.array([[j for j in n if j != i][:16] for i, n in enumerate(near)]); far = T.query(Z, k=16)
        order = np.argsort(far[0][:, 0]); at = lambda share_: far[0][order, 0][np.searchsorted(np.cumsum(w[order]), share_)]; edge = far[0][:, 0] >= at(0.9); net.append((name, len(X), np.median(T.query(X, k=2)[0][:, 1]), at(0.5), at(0.9)))
        for r in (50.0, 150.0, 450.0):
            for g in (0.1, 0.3, 0.6):
                hid, use = parts(X, X, near, (r, g), ranges), parts(X, Z, far[1], (r, g), ranges)
                for kind, v in V.items():
                    for x in v.itertuples():
                        j = ranges.index(x.range_km); h, u = m.stated(*hid, j, x.nugget).mean(), m.stated(*use, j, x.nugget); rows += [(name, len(X), r, g, kind, x.net, x.T, h / (w * u).sum()), (f"{name}, the tenth farthest from a gauge", len(X), r, g, kind, x.net, x.T, h / np.average(u[edge], weights=w[edge]))]
    R = pd.DataFrame(rows, columns=["area", "stations", "map_range_km", "map_nugget", "variogram", "net", "T", "ratio"]); f = lambda q: pd.Series(dict(variograms=len(q), lowest=q.min(), low5=q.quantile(0.05), median=q.median(), high95=q.quantile(0.95), highest=q.max()))
    A = R.groupby(["area", "stations", "variogram", "map_range_km", "map_nugget"], sort=False).ratio.apply(f).unstack().reset_index(); A.to_csv(f"{ROOT}/results/arabia.csv", index=False, float_format="%.4g"); N = pd.DataFrame(net, columns=["area", "stations", "km_station_to_neighbour", "km_place_to_station", "km_place_to_station_tenth"]); N.to_csv(f"{ROOT}/results/arabia_networks.csv", index=False, float_format="%.4g"); print(N.to_string()); print(R.groupby("area", sort=False).ratio.agg(["min", "median", "max"]).round(3))
