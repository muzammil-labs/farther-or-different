"""Station geometry for the design check. Uses GHCN-Daily station lists only: places and first/last years, no readings."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

R_EARTH = 6371.0
WAVES = list(range(1956, 2020, 3))      # cut-off years T; every value comes from the single year T + 4
NBR = 8                                 # neighbours that describe the surroundings
MAX_HIDE = 60                           # a hidden twin may lose up to this many of its nearest stations


def load_networks(folder):
    """Rain networks: country code, plus the operator letter for the US and Canada."""
    inv = pd.read_fwf(f"{folder}/ghcnd-inventory.txt", colspecs=[(0, 11), (12, 20), (21, 30), (31, 35), (36, 40), (41, 45)],
                      names=["id", "lat", "lon", "el", "first", "last"], keep_default_na=False, dtype={"id": str, "el": str})
    inv = inv[inv.el == "PRCP"].copy()
    for c in ("lat", "lon"):
        inv[c] = inv[c].astype(float)
    inv["first"] = inv["first"].astype(int)
    inv["last"] = inv["last"].astype(int)
    inv["country"] = inv.id.str[:2]
    inv["net"] = inv.country + np.where(inv.country.isin(["US", "CA"]), inv.id.str[2], "")
    return {k: g.reset_index(drop=True) for k, g in inv.groupby("net")}


def xyz(lat, lon):
    a, b = np.radians(np.asarray(lat, float)), np.radians(np.asarray(lon, float))
    return R_EARTH * np.c_[np.cos(a) * np.cos(b), np.cos(a) * np.sin(b), np.sin(a)]


def split_wave(g, X, T):
    """Existing stations (open by T) and later ones (opened in T+1..T+3), all still open in T+4; likely moves dropped."""
    f, l = g["first"].values, g["last"].values
    old = np.where((f <= T) & (l >= T + 4))[0]
    new = np.where((f > T) & (f <= T + 3) & (l >= T + 4))[0]
    if len(old) < 60 or len(new) < 20 or len(new) > len(old):
        return None
    ever = np.where(f <= T)[0]                                         # any station that ever opened before
    keep = cKDTree(X[ever]).query(X[new])[0] > 1.0
    shut = np.where((f <= T) & (l >= T - 1) & (l <= T + 4))[0]          # closed around the same time
    if len(shut):
        d, i = cKDTree(X[shut]).query(X[new])
        keep &= ~((d < 5.0) & (np.abs(l[shut][i] - f[new]) <= 1))
    new = new[keep]
    return (old, new) if len(new) >= 20 else None


def surroundings(P, Q, d, i):
    """log distance to the 1st, 3rd and 8th open neighbour, and one-sidedness (0 = surrounded, 1 = all on one side).
    P: neighbour coordinates, Q: target coordinates, d and i: distances to and rows of the NBR open neighbours."""
    v = P[i] - Q[:, None]
    v /= np.maximum(np.linalg.norm(v, axis=2, keepdims=True), 1e-9)
    return np.c_[np.log(d[:, 0] + 0.5), np.log(d[:, 2] + 0.5), np.log(d[:, 7] + 0.5), np.linalg.norm(v.mean(1), axis=1)]


def pool(X, old, rng, cap=1500):
    """Every (existing station, number hidden) pair with its surroundings after hiding."""
    C = old if len(old) <= cap else rng.choice(old, cap, replace=False)
    k = min(MAX_HIDE + NBR, len(old))
    d, i = cKDTree(X[old]).query(X[C], k=k)
    M = k - NBR + 1
    out_g, out_n = [], []
    for m in range(1, M):                                               # ranks 1..m-1 and the station itself are hidden
        out_g.append(surroundings(X[old], X[C], d[:, m:m + NBR], i[:, m:m + NBR]))
        out_n.append(old[i[:, m:m + NBR]])
    G = np.concatenate(out_g)
    return dict(station=np.tile(C, M - 1), hidden=np.repeat(np.arange(1, M), len(C)), geo=G, nbr=np.concatenate(out_n))


def later(X, old, new):
    d, i = cKDTree(X[old]).query(X[new], k=NBR)
    return dict(station=new, geo=surroundings(X[old], X[new], d, i), nbr=old[i], d1=d[:, 0])


SCALE = np.array([1.0, 1.0, 1.0, 0.7])                                  # one-sidedness counts a little less than log distance


def twins(L, P, rng, B=5, how="surroundings", caliper=0.20):
    """Rows of the pool that match each later station; -1 where fewer than 3 are good enough."""
    out = np.full((len(L["station"]), B), -1)
    if how == "nearest distance":
        o = np.argsort(P["geo"][:, 0]); s = P["geo"][o, 0]
        a = np.searchsorted(s, L["geo"][:, 0] - 0.05); b = np.searchsorted(s, L["geo"][:, 0] + 0.05)
        for j in range(len(out)):
            if b[j] - a[j] >= 3:
                pick = rng.choice(np.arange(a[j], b[j]), min(B, b[j] - a[j]), replace=False)
                out[j, :len(pick)] = o[pick]
        return out
    t = cKDTree(P["geo"] * SCALE)
    d, i = t.query(L["geo"] * SCALE, k=B * 4)
    ok = np.abs(P["geo"][i] - L["geo"][:, None])
    ok = (ok[..., :3].max(-1) <= caliper) & (ok[..., 3] <= caliper / 0.7)
    for j in range(len(out)):
        seen, got = set(), []
        for r in i[j][ok[j]]:                                           # one twin per physical station
            if P["station"][r] not in seen:
                seen.add(P["station"][r]); got.append(r)
            if len(got) == B:
                break
        if len(got) >= 3:
            out[j, :len(got)] = got
    return out
