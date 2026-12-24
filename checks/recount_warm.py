"""The fourth trial once more with separate code. Shares nothing with clustered/, temperature/src/ or src/.
1. For 60 maps from the 100 oldest stations: the sample, the map (plane, elevation and kriging), the error promised by leaving out one station and the real
   error over the gauged area, from the yearly means. The real error is worked out exactly over all places and not from 1,500 random ones.
2. Plain means over countries of what clustered/results/warm_maps.csv holds for every map.
python checks/recount_warm.py      (from the repository, after clustered/warm.py open)"""
import numpy as np
import pandas as pd
from scipy import stats as st

inv = pd.read_fwf("data_meta/ghcnd-inventory.txt", colspecs=[(0, 11), (12, 20), (21, 30), (31, 35), (36, 40), (41, 45)], names=["id", "lat", "lon", "what", "first", "last"], keep_default_na=False, dtype={"id": str, "what": str}); a = inv[inv.what == "TMAX"].set_index("id"); b = inv[inv.what == "TMIN"].set_index("id")
S = a[["lat", "lon", "first", "last"]].astype(float).join(b[["first", "last"]].astype(float), rsuffix="_min", how="inner"); S["opened"] = S[["first", "first_min"]].max(axis=1); S = S[S.opened <= S[["last", "last_min"]].min(axis=1)]
up = pd.read_fwf("data_meta/ghcnd-stations.txt", colspecs=[(0, 11), (31, 37)], names=["id", "up"], dtype={"id": str}).set_index("id").up.astype(float); S["up"] = up[up > -900].reindex(S.index); S = S[S.up.notna()]; S["net"] = [i[:3] if i[:2] in ("US", "CA") else i[:2] for i in S.index]
p, q = np.radians(S.lat.values), np.radians(S.lon.values); S[["x", "y", "z"]] = 6371.0 * np.c_[np.cos(p) * np.cos(q), np.cos(p) * np.sin(q), np.sin(p)]


def warmth(year):
    T, O = (pd.read_csv(f"temperature/data/{d}/{year}.csv").set_index("id") for d in ("totals", "opened")); v = T["mean"].copy(); gap = v.isna(); v[gap] = O["mean"].reindex(v.index[gap]); return v[T.months == 12].dropna()


def predict(P, D, v, p, d, r, g):
    """The map at one place: a least-squares trend, and ordinary kriging of what it leaves over from the 16 nearest stations, by the equations in the textbook."""
    b = np.linalg.lstsq(D, v, rcond=None)[0]; e = v - D @ b; far = np.sqrt(((P - p) ** 2).sum(1)); j = np.argsort(far)[:16]; C = (1 - g) * np.exp(-np.sqrt(((P[j][:, None] - P[j][None]) ** 2).sum(2)) / r); C[np.diag_indices(16)] += g; one = np.ones(16)
    A = np.linalg.inv(C); c = (1 - g) * np.exp(-far[j] / r); return d @ b + (c + one * (1 - one @ A @ c) / (one @ A @ one)) @ A @ e[j]


M = pd.read_csv("clustered/results/warm_maps.csv"); M = M[M.design == "oldest"]; rng = np.random.default_rng(1); rows = []; pick = M.iloc[np.sort(rng.choice(len(M), 60, replace=False))]
for k in range(len(pick)):
    m = pick.iloc[k]; y = warmth(m.year); s = S[(S.net == m.net) & (S.opened < m.year)]; s = s[s.index.isin(y.index)].reset_index().sort_values(["opened", "id"], kind="stable"); P = s[["x", "y", "z"]].values; keep = []
    for i in range(len(s)):                                                                                                 # one station for each km, the first to open
        if not keep or np.sqrt(((P[keep] - P[i]) ** 2).sum(1)).min() > 1:
            keep.append(i)
    s = s.iloc[keep]; last = s.opened.iloc[99]; ties = int((s.opened == last).sum() > (s.opened.iloc[:100] == last).sum()); P = s[["x", "y", "z"]].values; east = (s.lon.values - s.lon.values[0] + 180) % 360 - 180; D = np.c_[np.ones(len(s)), s.lat.values / 10, east / 10, s.up.values / 1000]; v = y[s.id].values; n = 100
    miss = {(r, g): np.array([predict(np.delete(P[:n], i, 0), np.delete(D[:n], i, 0), np.delete(v[:n], i), P[i], D[i], r, g) - v[i] for i in range(n)]) for r in (50.0, 150.0, 450.0) for g in (0.1, 0.3, 0.6)}; best = min(miss, key=lambda c: (miss[c] ** 2).mean())
    e = np.abs([predict(P[:n], D[:n], v[:n], P[i], D[i], *best) - v[i] for i in range(n, len(s))]); new = s.iloc[n:]; cell = pd.Series(e).groupby([np.floor(new.lat.values), np.floor(new.lon.values)]).mean(); w = np.cos(np.radians(np.asarray(cell.index.get_level_values(0)) + 0.5))
    rows.append(dict(net=m.net, year=m.year, same_count=len(s) == m.stations, ties=ties, leave_one_out=np.abs(miss[best]).mean() / m["leave one out"], real=(cell.values * w).sum() / w.sum() / m.real))
R = pd.DataFrame(rows); print(f"{len(R)} maps from the 100 oldest stations; the same number of stations in {R.same_count.sum()}")
for name, q in (("no tie at the 100th station", R[R.ties == 0]), ("ties, so another draw", R[R.ties == 1])):
    if len(q):
        print(f"  {name}: {len(q)} maps. Leave one out, here against there: {q.leave_one_out.min():.4f} to {q.leave_one_out.max():.4f}. Real error: mean {q.real.mean():.3f}, {q.real.min():.3f} to {q.real.max():.3f}")

M = pd.read_csv("clustered/results/warm_maps.csv"); W = ["leave one out", "distance matching", "target weighting, nine ways of hiding", "profile over distance"]; C = {w + ", corrected": M[w] / M[w + ": foretold"] for w in ("leave one out", "target weighting, nine ways of hiding")}; M = pd.concat([M, pd.DataFrame(C)], axis=1); T = {}; print("\nplain mean over countries, percent, with the usual 90% interval of a mean")
for d, q in M.groupby("design", sort=False):
    many = q.groupby("country").year.nunique(); t = q[q.country.isin(many.index[many >= 4])].groupby("country").sum(numeric_only=True); G = np.log(t[[*W, *C]].div(t.real, axis=0)); h = st.t.ppf(0.95, len(G) - 1) * G.std() / np.sqrt(len(G)); T[f"{d} ({len(G)})"] = [f"{100 * np.expm1(m):+.1f} ({100 * np.expm1(m - k):+.1f}, {100 * np.expm1(m + k):+.1f})" for m, k in zip(G.mean(), h)]
print(pd.DataFrame(T, index=[*W, *C]).to_string())
