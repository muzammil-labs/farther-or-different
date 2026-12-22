"""The map, the three gaps and how countries are combined. The design check and the real analysis both run this code."""
import numpy as np
import pandas as pd
from geometry import NK, WAVES, MIN_OLD, MIN_NEW, xyz, split_wave, candidates, targets, twins

VARIOGRAMS = [(r, g) for r in (50.0, 150.0, 450.0) for g in (0.1, 0.3, 0.6)]       # range in km, nugget share
LEAST, CELLS = 20, 5                                                               # matched stations and 3-degree cells a country needs
PAIRS = {"new vs remote": ("new", "remote"), "new vs hidden": ("new", "hidden"), "remote vs hidden": ("remote", "hidden")}


def weights(X, target, nbr):
    """Ordinary kriging weights of the 16 nearest open stations, for each of the 9 variograms."""
    P = X[nbr]; n = len(target)
    D = np.linalg.norm(P[:, :, None] - P[:, None], axis=3); d0 = np.linalg.norm(P - X[target][:, None], axis=2)
    out = np.empty((len(VARIOGRAMS), n, NK), np.float32)
    for c, (r, g) in enumerate(VARIOGRAMS):
        A = np.ones((n, NK + 1, NK + 1)); A[:, -1, -1] = 0
        A[:, :NK, :NK] = (1 - g) * np.exp(-D / r) + g * np.eye(NK)
        b = np.ones((n, NK + 1)); b[:, :NK] = (1 - g) * np.exp(-d0 / r)
        out[c] = np.linalg.solve(A, b[..., None])[:, :NK, 0]
    return out


def bundle(X, g, station, nbr):
    cell = np.array([f"{int(a // 3)}_{int(b // 3)}" for a, b in zip(g.lat.values[station], g.lon.values[station])])
    return dict(st=station, nbr=nbr, W=weights(X, station, nbr), cell=cell)


def prepare_wave(g, X, T, rng, kind="new", valid=None, cap=None, cap_remote=None, cap_hidden=None, within=None, min_old=MIN_OLD, min_new=MIN_NEW):
    """Stations, twins and map weights for one network and cut-off year. No reading is needed."""
    s = split_wave(g, X, T, kind, rng, valid, min_old, min_new)
    if s is None:
        return None
    old, new = s
    if cap and len(new) > cap:
        new = rng.choice(new, cap, replace=False)
    P = candidates(X, old, rng, cap_remote, cap_hidden); L = targets(X, old, new)
    t = {k: twins(L, P[k], X=X, within=within) for k in P}
    ok = (t["remote"][:, 0] >= 0) & (t["hidden"][:, 0] >= 0)
    if not ok.any():
        return None
    nearest = np.exp(P["remote"]["geo"][:, 0]) - 0.5
    row = dict(T=T, tried=len(new), new=bundle(X, g, new[ok], L["nbr"][ok]), far=(L["d1"] > np.quantile(nearest, 0.9))[ok])
    for k, v in t.items():
        u, ix = np.unique(v[ok], return_inverse=True)
        row[k] = dict(bundle(X, g, P[k]["station"][u], P[k]["nbr"][u]), ix=ix.reshape(v[ok].shape), m=P[k]["m"][u])
    m = len(P["remote"]["station"]); c = rng.choice(m, min(200, m), replace=False)
    row["loo"] = dict(st=P["remote"]["station"][c], nbr=P["remote"]["nbr"][c], W=weights(X, P["remote"]["station"][c], P["remote"]["nbr"][c]))
    return row


def errors(row, y):
    """Absolute errors of the map at new stations and at both kinds of twin. The variogram is chosen on old stations."""
    e = lambda q, c: np.abs((q["W"][c] * y[q["nbr"]]).sum(1) - y[q["st"]])
    c = int(np.argmin([np.mean(e(row["loo"], i) ** 2) for i in range(len(VARIOGRAMS))]))
    return {k: e(row[k], c) for k in ("new", "remote", "hidden")}


def parts(row, err, keep):
    """(errors, how often each station is used, 3-degree cell) for the chosen new stations and their twins."""
    out = {"new": (err["new"][keep], np.ones(keep.sum()), row["new"]["cell"][keep])}
    for k in ("remote", "hidden"):
        ix = row[k]["ix"][keep]
        out[k] = (err[k], np.bincount(ix.ravel(), minlength=len(err[k])) / ix.shape[1], row[k]["cell"])
    return out


def country(rows):
    """The three log ratios of mean error for one country. Variances allow for nearby stations and for twins used more than once."""
    z = {k: tuple(np.concatenate([r[k][i] for r in rows]) for i in range(3)) for k in ("new", "remote", "hidden")}
    n = len(z["new"][0]); tot = {k: (e * w).sum() for k, (e, w, _) in z.items()}
    inf = {k: pd.Series(w * (e / tot[k] - 1 / n)).groupby(c).sum() for k, (e, w, c) in z.items()}
    out = {}
    for name, (a, b) in PAIRS.items():
        u = inf[a].sub(inf[b], fill_value=0).values; G = len(u)
        out[name] = (np.log(tot[a] / tot[b]), G / max(G - 1, 1) * (u ** 2).sum(), n, len(np.unique(z["new"][2])))
    return out


def overall(y, v):
    """Random-effects mean (Paule-Mandel) with the Hartung-Knapp standard error, never smaller than the plain one."""
    k = len(y); lo, hi = 0.0, 1.0
    q = lambda t: (((y - (y / (v + t)).sum() / (1 / (v + t)).sum()) ** 2) / (v + t)).sum() - (k - 1)
    if q(0) <= 0:
        t2 = 0.0
    else:
        for _ in range(50):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if q(mid) > 0 else (lo, mid)
        t2 = (lo + hi) / 2
    w = 1 / (v + t2); mu = (w * y).sum() / w.sum()
    return mu, np.sqrt(max(1.0, (w * (y - mu) ** 2).sum() / (k - 1)) / w.sum()), np.sqrt(t2), k
