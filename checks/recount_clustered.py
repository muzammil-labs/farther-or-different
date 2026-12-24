"""The harder test once more with separate code. Shares nothing with clustered/ or src/.
1. For 60 maps from the 100 oldest stations: the sample, the map, the error promised by leaving out one station and the real error over the gauged area,
   from the yearly totals. The real error is worked out exactly over all places and not from 1,500 random ones.
2. Plain means over countries of what clustered/results/ holds for every map.
python checks/recount_clustered.py      (from the repository, after clustered/unread.py open)"""
import numpy as np
import pandas as pd
from scipy import stats as st

inv = pd.read_fwf("data_meta/ghcnd-inventory.txt", colspecs=[(0, 11), (12, 20), (21, 30), (31, 35), (36, 40), (41, 45)], names=["id", "lat", "lon", "what", "first", "last"]); inv = inv[inv.what == "PRCP"].copy()
inv["net"] = [i[:2] + i[2] if i[:2] == "US" else ("CA1" if i[2] == "1" else "CAN") if i[:2] == "CA" else i[:2] for i in inv.id]
a, b = np.radians(inv.lat.values), np.radians(inv.lon.values); XYZ = 6371.0 * np.c_[np.cos(a) * np.cos(b), np.cos(a) * np.sin(b), np.sin(a)]; inv[["x", "y", "z"]] = XYZ


def rain(year):
    base = "clustered/data" if (year - 1900) % 3 else "data"; seal = "sealed" if (year - 1900) % 3 else "opened"; T = pd.read_csv(f"{base}/totals/{year}.csv").set_index("id"); S = pd.read_csv(f"{base}/{seal}/{year}.csv").set_index("id").rain_main
    T = T[(T.days_main >= 350) & (T.wet_main == 1)]; tenth = T.rain_main.fillna(S.reindex(T.index)); return np.log(tenth / 10 * (366 if pd.Timestamp(year, 12, 31).dayofyear == 366 else 365) / T.days_main + 10).dropna()


def krige(P, v, to, r, g, leave_out=False):
    """Ordinary kriging of the 16 nearest stations, one place after the other, by the equations in the textbook."""
    out = np.empty(len(to))
    for k, p in enumerate(to):
        d = np.sqrt(((P - p) ** 2).sum(1))
        if leave_out:
            d[k] = np.inf
        j = np.argsort(d)[:16]; D = np.sqrt(((P[j][:, None] - P[j][None]) ** 2).sum(2)); C = (1 - g) * np.exp(-D / r); C[np.diag_indices(16)] += g; one = np.ones(16)
        A = np.linalg.inv(C); c = (1 - g) * np.exp(-d[j] / r); out[k] = (c + one * (1 - one @ A @ c) / (one @ A @ one)) @ A @ v[j]
    return out


M = pd.read_csv("clustered/results/oldest_maps.csv"); rng = np.random.default_rng(1); rows = []; pick = M.iloc[np.sort(rng.choice(len(M), 60, replace=False))]
for q in pick.itertuples():
    y = rain(q.year); s = inv[(inv.net == q.net) & (inv["first"] < q.year)]; s = s[s.id.isin(y.index)].sort_values(["first", "id"], kind="stable"); P = s[["x", "y", "z"]].values; keep = []
    for k in range(len(s)):                                                                                                 # one station for each km, the first to open
        if not keep or np.sqrt(((P[keep] - P[k]) ** 2).sum(1)).min() > 1:
            keep.append(k)
    s = s.iloc[keep]; ties = int((s["first"] == s["first"].iloc[99]).sum() > (s["first"].iloc[:100] == s["first"].iloc[99]).sum()); old, new = s.iloc[:100], s.iloc[100:]; P, v = old[["x", "y", "z"]].values, y[old.id].values
    miss = {(r, g): krige(P, v, P, r, g, True) - v for r in (50.0, 150.0, 450.0) for g in (0.1, 0.3, 0.6)}; best = min(miss, key=lambda k: (miss[k] ** 2).mean()); e = np.abs(krige(P, v, new[["x", "y", "z"]].values, *best) - y[new.id].values)
    cell = pd.Series(e).groupby([np.floor(new.lat.values), np.floor(new.lon.values)]).mean(); w = np.cos(np.radians(np.asarray(cell.index.get_level_values(0)) + 0.5)); rows.append(dict(net=q.net, year=q.year, stations=len(s), same_count=len(s) == q.stations, ties=ties, leave_one_out=np.abs(miss[best]).mean() / getattr(q, "_15"), real=(cell.values * w).sum() / w.sum() / q.real))
R = pd.DataFrame(rows); print(f"{len(R)} maps from the 100 oldest stations; the same number of stations in {R.same_count.sum()}")
for name, q in (("no tie at the 100th station", R[R.ties == 0]), ("ties, so another draw", R[R.ties == 1])):
    if len(q):
        print(f"  {name}: {len(q)} maps. Leave one out, here against there: {q.leave_one_out.min():.3f} to {q.leave_one_out.max():.3f}. Real error: mean {q.real.mean():.3f}, {q.real.min():.3f} to {q.real.max():.3f}")

for f in ("unread", "oldest"):
    M = pd.read_csv(f"clustered/results/{f}_maps.csv"); print(f"\n{f}: plain mean over countries, percent, with the usual 90% interval of a mean"); many = M.groupby("country").year.nunique(); M = M[M.country.isin(many.index[many >= 4])]; T = {}
    for d, q in M.groupby("design", sort=False):
        S = q.groupby("country").sum(numeric_only=True); G = np.log(S[["leave one out", "200 km blocks", "distance matching", "target weighting, nine ways of hiding", "profile over distance", "ratio"]].div(S.real, axis=0)); h = st.t.ppf(0.95, len(G) - 1) * G.std() / np.sqrt(len(G)); T[f"{d} ({len(G)})"] = [f"{100 * np.expm1(m):+.1f} ({100 * np.expm1(m - k):+.1f}, {100 * np.expm1(m + k):+.1f})" for m, k in zip(G.mean(), h)]
    print(pd.DataFrame(T, index=G.columns).to_string())
