"""The map of temperature: kriging of what a simple trend leaves over. The trend is a plane in latitude and longitude plus a straight line on
elevation, fitted by least squares to the old stations of a wave.
For every hidden station the trend is fitted again without the stations that its test hides. That needs no refit: least squares only uses sums
of products, and those of the hidden stations are taken away. As kriging weights add up to one, the level of the trend drops out."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from gap import VARIOGRAMS, weights
from maptests import block_of

UP = np.triu_indices(4)


def drivers(g):
    """Level, latitude, longitude and elevation (km). Longitude is counted from the middle of the network, so that none is torn at 180 degrees."""
    a = np.radians(g.lon.values); middle = np.degrees(np.arctan2(np.sin(a).mean(), np.cos(a).mean()))
    return np.c_[np.ones(len(g)), (g.lat.values - g.lat.values.mean()) / 10, ((g.lon.values - middle + 180) % 360 - 180) / 10, g.elev.values / 1000]


def products(Z, y):
    """What least squares needs from each station: the 10 products of its drivers, and the 4 with its reading."""
    return np.c_[(Z[:, :, None] * Z[:, None])[:, UP[0], UP[1]], Z * y[:, None]]


def inverse(P):
    """What does not depend on readings: the mean of each driver, and the inverse of their centred products. A driver that hardly varies among
    the stations left gets no slope. P: sums of products, one row a fit; only the first ten are used."""
    P = np.atleast_2d(P); A = np.zeros((len(P), 4, 4)); A[:, UP[0], UP[1]] = P[:, :10]; A[:, UP[1], UP[0]] = P[:, :10]; n = A[:, 0, 0]; mean = A[:, 0, 1:] / n[:, None]
    C = A[:, 1:, 1:] - n[:, None, None] * mean[:, :, None] * mean[:, None]; scale = np.sqrt(np.maximum(np.einsum("nii->ni", C), 1e-12)); return mean, np.linalg.pinv(C / scale[:, :, None] / scale[:, None], rcond=1e-6, hermitian=True) / scale[:, :, None] / scale[:, None]


def slopes(P):
    """Coefficients from sums of products, one row a fit: level, latitude, longitude, elevation. They are linear in the readings."""
    P = np.atleast_2d(P); mean, M = inverse(P); b = np.einsum("nij,nj->ni", M, P[:, 11:] - P[:, 10:11] * mean); return np.c_[P[:, 10] / P[:, 0] - (b * mean).sum(1), b]


def of_nearest(P, X, old, tree, st, m, most=500):
    """Sums of products of the m nearest old stations of each station `st`, itself included. m: one number, or one for each station."""
    m = np.broadcast_to(m, len(st)); out = np.empty((len(st), P.shape[1]))
    for i in range(0, len(st), most):
        h = slice(i, i + most); near = tree.query(X[st[h]], k=range(1, int(m[h].max()) + 1))[1]; out[h] = np.cumsum(P[old[near]], 1)[np.arange(len(near)), m[h] - 1]
    return out


def of_blocks(P, g, old, st, km=200.0):
    """Sums of products of all old stations in the square of each station `st`."""
    b = block_of(g.lat.values, g.lon.values, km); return pd.DataFrame(P[old]).groupby(b[old]).sum().loc[b[st]].values


def miss(Z, y, st, nbr, w, B):
    """Signed error of the map at `st`: kriged part and trend, for weights w on the neighbours nbr and one fit B for each station (or one for all)."""
    return (w * y[nbr]).sum(1) - y[st] - (np.broadcast_to(B, (len(st), 4)) * ((w[:, :, None] * Z[nbr]).sum(1) - Z[st])).sum(1)


def chosen(Z, y, X, one, B, most=200):
    """Number of the map's variogram: the one with the smallest leave-one-out error at up to 200 old stations. one: the stations of leave one
    out and their neighbours; B: their fits without themselves."""
    s, n = one["st"][:most], one["nbr"][:most]; return int(np.argmin([np.mean(miss(Z, y, s, n, weights(X, s, n, [v])[0].astype(float), B[:most]) ** 2) for v in VARIOGRAMS]))


def errors(row, y, X, g, old, c=None):
    """As gap.errors, for this map: absolute errors at new stations, twins and test stations. A reading that is not known yet comes out as a
    missing error, and never enters a fit. c: number of the map's variogram, if it is not to be chosen here."""
    Z = drivers(g); P = products(Z, np.where(np.isin(np.arange(len(g)), old), y, 0.0)); whole = P[old].sum(0); tree = cKDTree(X[old]); t = row["tests"]; one = t["leave one out"]
    near = tree.query(X[one["st"]], k=min(len(old), 320))[1]; cut = (old[near] == t["distance matching"]["nbr"][:, :1]).argmax(1)       # the stations closer than the first one left
    H = {"new": np.zeros((1, 14)), "leave one out": of_nearest(P, X, old, tree, one["st"], 1), "leave three out": of_nearest(P, X, old, tree, one["st"], 3), "200 km blocks": of_blocks(P, g, old, t["200 km blocks"]["st"]) if len(t["200 km blocks"]["st"]) else np.zeros((1, 14)),
         "distance matching": of_nearest(P, X, old, tree, one["st"], cut), **{k: of_nearest(P, X, old, tree, row[k]["st"], row[k]["m"]) for k in ("remote", "hidden") if row[k]}}; B = {k: slopes(whole - h) for k, h in H.items()}

    def e(name, q, c):
        s, n = q["st"], q["nbr"]; return np.abs(miss(Z, y, s, n, weights(X, s, n, [VARIOGRAMS[c]])[0].astype(float), B[name]))
    c = chosen(Z, y, X, one, B["leave one out"]) if c is None else c; out = {k: e(k, row[k], c) if row[k] else np.empty(0) for k in ("new", "remote", "hidden")}
    out["tests"] = {k: e(k, q, c) for k, q in t.items() if k != "target weighting"}; out["tests"]["target weighting"] = out["tests"]["leave one out"]; return out
