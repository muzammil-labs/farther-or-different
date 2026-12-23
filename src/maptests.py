"""Five tests of a map that people use. Each sees old stations only and promises the mean error at the new places."""
import heapq
import numpy as np
from scipy.spatial import cKDTree
from geometry import NK

TESTS = ("leave one out", "leave three out", "200 km blocks", "distance matching", "target weighting")
BLOCK, REACH = 200.0, 300               # side of a block in km; neighbours that distance matching may remove


def block_of(lat, lon, km=BLOCK):
    """The square that holds each station: rows of equal height, cut into squares of equal width."""
    row = np.floor(np.asarray(lat, float) * 111.2 / km); wide = km / (111.2 * np.cos(np.radians((row + 0.5) * km / 111.2)))
    return (row * 100000 + np.floor(np.asarray(lon, float) / wide)).astype(int)


def nearest_outside(tree, Q, mine, theirs):
    """The 16 nearest old stations outside each station's own block; -1 where there are not that many."""
    out = np.full((len(Q), NK), -1); todo = np.arange(len(Q)); k = 64
    while len(todo):
        k = min(k, tree.n); i = tree.query(Q[todo], k=k)[1]; ok = theirs[i] != mine[todo][:, None]; full = ok.sum(1) >= NK
        out[todo[full]] = np.take_along_axis(i[full], np.argsort(~ok[full], axis=1, kind="stable")[:, :NK], 1)
        todo = todo[~full]
        if k == tree.n:
            break
        k *= 4
    return out


def match_distances(D, target, limit):
    """Nearest neighbour distance matching (Mila et al. 2022). D holds each test station's distances to the others, nearest first.
    Going from short to long distances, a station's nearest neighbour is removed whenever the test already has at least as many
    stations this close as the target has. Returns how many neighbours each station loses."""
    T = np.sort(target); cut = np.zeros(len(D), int); done = 0; heap = [(D[j, 0], j) for j in range(len(D))]; heapq.heapify(heap)
    while heap:
        r, j = heapq.heappop(heap)
        if done / len(D) >= np.searchsorted(T, r, side="right") / len(T) and cut[j] < limit:
            cut[j] += 1; heapq.heappush(heap, (D[j, cut[j]], j))
        else:
            done += 1
    return cut


def rake(sample, target, parts=5, rounds=100):
    """Weights that give the sample the target's share of each fifth of every measure (raking, as in target-weighted
    cross-validation, Brenning and Suesse 2026). Missing values form a group of their own."""
    w = np.ones(len(sample[0])) / len(sample[0]); plan = []
    for s, t in zip(sample, target):
        known = t[~np.isnan(t)]; edge = np.quantile(known, np.arange(1, parts) / parts) if len(known) else []
        a, b = (np.where(np.isnan(v), parts, np.searchsorted(edge, v, side="right")) for v in (s, t))
        share = np.bincount(b, minlength=parts + 1) * (np.bincount(a, minlength=parts + 1) > 0)
        if share.sum():
            plan.append((a, share / share.sum()))
    for _ in range(rounds):
        for a, share in plan:
            have = np.bincount(a, w, minlength=parts + 1); w = w * np.divide(share, have, out=np.zeros(parts + 1), where=have > 0)[a]
            w = w / w.sum()
    return w


def five_tests(X, g, old, new, d1, rng, cap):
    """For a random sample of old stations: which 16 neighbours each test predicts from, and how the errors are weighted."""
    S = rng.choice(old, min(cap, len(old)), replace=False); tree = cKDTree(X[old]); k = min(len(old), REACH + NK + 1); d, i = tree.query(X[S], k=k)
    assert (old[i[:, 0]] == S).all()
    near, D = old[i[:, 1:]], d[:, 1:]; even = np.ones(len(S)) / len(S); lat, lon, z = g.lat.values, g.lon.values, g.elev.values
    out = {"leave one out": (S, near[:, :NK], even), "leave three out": (S, near[:, 2:2 + NK], even)}
    i = nearest_outside(tree, X[S], block_of(lat[S], lon[S]), block_of(lat[old], lon[old])); ok = i[:, 0] >= 0
    out["200 km blocks"] = (S[ok], old[i[ok]], np.ones(ok.sum()) / max(ok.sum(), 1))
    cut = match_distances(D, d1, min(D.shape[1] - NK, len(old) // 2))
    out["distance matching"] = (S, np.take_along_axis(near, cut[:, None] + np.arange(NK), 1), even)
    out["target weighting"] = (S, near[:, :NK], rake([D[:, 0], z[S]], [d1, z[new]]))
    return out
