"""Which stations are compared. Uses places and dates only, never a reading.

Every new station gets twins: old stations whose surroundings look the same.
  remote twin   an old station that already has such surroundings                      (tests that reweight stations)
  hidden twin   an old station hidden with its nearest neighbours until it looks alike  (tests that hide neighbours)"""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

R_EARTH = 6371.0
WAVES = list(range(1896, 2020, 3))      # cut-off years T; every value comes from the single year T + 4 (1900, 1903, ..., 2023)
MIN_OLD, MIN_NEW = 40, 12               # stations a wave needs
NBR, NK = 8, 16                         # neighbours that describe the surroundings; neighbours used by the map
HIDE = [2, 3, 4, 6, 8, 11, 15, 20, 27, 36, 48, 64, 85, 113, 150, 200]      # stations hidden for a hidden twin, itself included
CAL_D, CAL_S = 0.20, 0.29               # calipers: log distance, one-sidedness
SCALE = np.array([1.0, 1.0, 1.0, 0.7])
TWINS, WITHIN = 3, 500.0                # twins of each kind, and how far away they may be (km)


def load_networks(folder):
    """Networks of stations with both TMAX and TMIN and a known elevation: country code, plus the operator letter for the US and Canada. A
    station opens when the later of the two begins. Same as load_thermometers in design/run_c/from_the_lists.py."""
    inv = pd.read_fwf(f"{folder}/ghcnd-inventory.txt", colspecs=[(0, 11), (12, 20), (21, 30), (31, 35), (36, 40), (41, 45)],
                      names=["id", "lat", "lon", "el", "first", "last"], keep_default_na=False, dtype={"id": str, "el": str})
    g = inv[inv.el.isin(["TMAX", "TMIN"])].astype({"lat": float, "lon": float, "first": int, "last": int}).groupby("id")
    B = pd.DataFrame(dict(lat=g.lat.first(), lon=g.lon.first(), first=g["first"].max(), last=g["last"].min(), n=g.size()))
    B = B[(B.n == 2) & (B["first"] <= B["last"])].drop(columns="n").reset_index()
    z = pd.read_fwf(f"{folder}/ghcnd-stations.txt", colspecs=[(0, 11), (31, 37)], names=["id", "elev"], dtype={"id": str}).set_index("id").elev.astype(float)
    B["elev"] = B.id.map(z.where(z > -900)); country = B.id.str[:2]; B["net"] = country + np.where(country.isin(["US", "CA"]), B.id.str[2], "")
    return {k: q.reset_index(drop=True) for k, q in B[B.elev.notna()].groupby("net")}


def xyz(lat, lon):
    a, b = np.radians(np.asarray(lat, float)), np.radians(np.asarray(lon, float))
    return R_EARTH * np.c_[np.cos(a) * np.cos(b), np.cos(a) * np.sin(b), np.sin(a)]


def first_of_each_place(X, first, ids, km=1.0):
    """Where stations of a network lie within 1 km of each other, keep only the first to open."""
    order = np.argsort(first[ids], kind="stable"); rank = np.empty(len(ids), int); rank[order] = np.arange(len(ids)); keep = np.ones(len(ids), bool)
    a, b = cKDTree(X[ids]).query_pairs(km, output_type="ndarray").T
    late, early = np.where(rank[a] > rank[b], a, b), np.where(rank[a] > rank[b], b, a)
    for q in np.argsort(rank[late], kind="stable"):
        if keep[early[q]]:
            keep[late[q]] = False
    return ids[keep]


def split_wave(g, X, T, kind="new", rng=None, valid=None, min_old=MIN_OLD, min_new=MIN_NEW):
    """Old stations (open by T) and the ones to test, all with a value in T + 4. None if the wave does not count.
    kind  new       opened in T+1..T+3 at a new place
          swap      opened in T+1..T+3 within 5 km of a gauge that had just closed: new gauge, old place
          placebo   a random fifth of the old stations, played as new"""
    f, l = g["first"].values, g["last"].values
    has = l >= T + 4 if valid is None else valid
    old = first_of_each_place(X, f, np.where((f <= T) & has)[0]); new = np.where((f > T) & (f <= T + 3) & has)[0]
    if len(old) < min_old or len(new) < min_new or len(new) > len(old):
        return None
    if np.bincount(f[new] - T).max() > 2 / 3 * len(new):                # one year holds most openings: an archive starting
        return None
    if kind == "placebo":
        new = rng.choice(old, len(old) // 5, replace=False)
        return np.setdiff1d(old, new), new
    moved, beside, back = np.zeros((3, len(new)), bool)
    for q, (s, h) in enumerate(zip(new, cKDTree(X).query_ball_point(X[new], 5.0))):
        h = np.array([j for j in h if f[j] < f[s]], int); ended = np.abs(l[h] - f[s]) <= 1                    # stations that opened earlier; those that closed within a year of this opening
        moved[q], beside[q] = ended.any(), (np.linalg.norm(X[h] - X[s], axis=1) <= 1.0).any(); back[q] = (ended & (l[h] < T + 4) & (f[h] <= T - 5)).any()
    if kind == "swap":
        new = new[back & (cKDTree(X[old]).query(X[new])[0] > 1.0)]
        return (old, new) if len(new) else None
    new = new[~moved & ~beside]
    return (old, new) if len(new) >= min_new else None


def surroundings(P, Q, d, i):
    """Log distance to the 1st, 3rd and 8th open neighbour, and one-sidedness (0 = surrounded, 1 = all on one side)."""
    v = P[i[:, :NBR]] - Q[:, None]
    v /= np.maximum(np.linalg.norm(v, axis=2, keepdims=True), 1e-9)
    return np.c_[np.log(d[:, 0] + 0.5), np.log(d[:, 2] + 0.5), np.log(d[:, 7] + 0.5), np.linalg.norm(v.mean(1), axis=1)]


def candidates(X, old, rng=None, cap_remote=None, cap_hidden=None):
    """Every possible twin: (station, number hidden, surroundings, the 16 nearest open stations)."""
    pick = lambda n: old if n is None or len(old) <= n else rng.choice(old, n, replace=False)
    tree, out = cKDTree(X[old]), {}
    for kind, C, ranks in (("remote", pick(cap_remote), [1]), ("hidden", pick(cap_hidden), [m for m in HIDE if m + NK <= len(old)])):
        d, i = tree.query(X[C], k=ranks[-1] + NK)
        out[kind] = dict(station=np.tile(C, len(ranks)), m=np.repeat(ranks, len(C)),
                         geo=np.concatenate([surroundings(X[old], X[C], d[:, m:m + NBR], i[:, m:m + NBR]) for m in ranks]),
                         nbr=np.concatenate([old[i[:, m:m + NK]] for m in ranks]))
    return out


def targets(X, old, new):
    d, i = cKDTree(X[old]).query(X[new], k=NK)
    return dict(station=new, geo=surroundings(X[old], X[new], d, i), nbr=old[i], d1=d[:, 0])


def twins(L, P, X, within=WITHIN, B=TWINS):
    """The B different old stations closest in surroundings, inside the calipers and `within` km; -1 in the whole row if there are fewer."""
    n = len(L["station"]); out = np.full((n, B), -1); box = 1 / np.array([CAL_D, CAL_D, CAL_D, CAL_S]); tree = cKDTree(P["geo"] * box)
    for lo in range(0, n, 500):
        for j, r in enumerate(tree.query_ball_point(L["geo"][lo:lo + 500] * box, 1.0, p=np.inf), lo):
            r = np.asarray(r, int); s = P["station"][r]; ok = s != L["station"][j]
            if within:
                ok &= ((X[s] - X[L["station"][j]]) ** 2).sum(1) <= within ** 2
            r = r[ok]
            if len(r) >= B:
                r = r[np.argsort((((P["geo"][r] - L["geo"][j]) * SCALE) ** 2).sum(1), kind="stable")]
                r = r[np.sort(np.unique(P["station"][r], return_index=True)[1])][:B]
                if len(r) == B:
                    out[j] = r
    return out
