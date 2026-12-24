"""How wrong is a station map where you will use it? One file, needs numpy, scipy and pandas.

    python map_error.py stations.csv targets.csv [--log 10] [--out expected_error.csv]

stations.csv has columns lon, lat, value. targets.csv has lon, lat: the places where the map will be used, such as a grid over the land.
--log 10 maps ln(value + 10), which suits rain in mm.

It makes a map by kriging, hides 1 to 20 stations at a time and looks at two things: how large the errors are, and how uncertain the map
says it is at the hidden stations and at the targets. If the map is as uncertain at the targets as at the hidden stations, a test's
promise can be used as it is. If not, the promise is off by that factor, and it is corrected. The variogram behind the stated uncertainty
is the one that foretells the errors of the hidden stations best. No value from the targets is needed.
As a second opinion it prints the error that the model states by itself, from a variogram fitted to the values by restricted maximum likelihood
(REML), without hiding any station. It takes errors to be normal, so for mean absolute errors it can be too high: 11 to 13% in the study of rain.
The method was found on yearly rain at 35,478 stations. In 2024 and 2025, two years read later, the same method in the code of the study promised
3% too little at the most remote new stations, where leave one out promised 42% too little (design/run_d/RESULTS-D.md). On yearly temperature the
evidence is weaker (temperature/, design/run_c/RESULTS-C.md). It has not been tested on other quantities.
On made-up maps the expected error is right on average with 200 stations or more. With 40 it is about 5% too low, where leave one out is
19% too low. The check that it prints is rough with fewer than about 200 stations."""
import argparse
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

NEAR, LEAVE = 16, (1, 2, 3, 4, 6, 8, 12, 20)                                         # stations a prediction uses; stations hidden together
RANGES = (10 / 3, 10.0, 30.0, 90.0, 270.0)                                           # in units of the usual distance to the nearest station
NUGGETS = (0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8)
MAPS = [(r, g) for r in RANGES[:3] for g in (0.1, 0.3, 0.6)]                         # the map itself: the one with the smallest leave-one-out error


def places(lon, lat):
    """Points on the globe in km."""
    a, b = np.radians(np.asarray(lat, float)), np.radians(np.asarray(lon, float)); return 6371.0 * np.c_[np.cos(a) * np.cos(b), np.cos(a) * np.sin(b), np.sin(a)]


def krige(X, y, target, nbr, variogram, unit, parts=True):
    """Ordinary kriging from the stations nbr with an exponential variogram (range in units, nugget share). Returns the prediction and what
    is needed to state its uncertainty under any other variogram: a, one column a range, and q."""
    r, g = variogram; k = nbr.shape[1]; mean, q, a = np.empty(len(target)), np.empty(len(target)), np.empty((len(target), len(RANGES)))
    for i in range(0, len(target), 2000):
        h = slice(i, i + 2000); P = X[nbr[h]]; n = len(P); D = np.linalg.norm(P[:, :, None] - P[:, None], axis=3) / unit; d = np.linalg.norm(P - target[h, None], axis=2) / unit
        A = np.ones((n, k + 1, k + 1)); A[:, -1, -1] = 0; A[:, :k, :k] = (1 - g) * np.exp(-D / r) + g * np.eye(k); w = np.linalg.solve(A, np.c_[(1 - g) * np.exp(-d / r), np.ones(n)][..., None])[:, :k, 0]; mean[h] = (w * y[nbr[h]]).sum(1); q[h] = (w ** 2).sum(1)
        for j, s in enumerate(RANGES if parts else ()):
            a[h, j] = 2 * (w * np.exp(-d / s)).sum(1) - np.einsum("ni,nij,nj->n", w, np.exp(-D / s), w)
    return mean, a, q


def stated(a, q, j, g):
    """The standard deviation of the map's error under range j and nugget share g, relative to the spread of the field."""
    return np.sqrt(np.maximum(1 - (1 - g) * a[:, j] + g * q, 1e-9))


def expected_error(lon, lat, value, lon_to, lat_to, near=30, seed=0, most=3000):
    """Returns a table with one row for each way of hiding stations, the power (how fast the errors grow with the stated uncertainty when more
    stations are hidden, for stations that did not choose the variogram: near 1 if the method fits), and the mean absolute error to expect at
    every target, from the errors of the `near` closest hidden stations."""
    X, Z, y = places(lon, lat), places(lon_to, lat_to), np.asarray(value, float); tree = cKDTree(X); need = max(LEAVE) + NEAR; gap = tree.query(X, k=2)[0][:, 1]
    assert len(y) >= need + 1, f"at least {need + 1} stations are needed"
    assert gap.min() > 1e-6, "two stations share one place: keep one of them"
    unit = np.median(gap); S = np.random.default_rng(seed).permutation(len(y))[:most]; order = tree.query(X[S], k=need)[1]; order = np.array([o[o != s][:need - 1] for o, s in zip(order, S)])
    best = min(MAPS, key=lambda v: np.mean((krige(X, y, X[S[:200]], order[:200, :NEAR], v, unit, False)[0] - y[S[:200]]) ** 2))
    H = {m: krige(X, y, X[S], order[:, m - 1:m - 1 + NEAR], best, unit) for m in LEAVE}; e = {m: np.abs(H[m][0] - y[S]) for m in LEAVE}
    V = [(j, g) for j in range(len(RANGES)) for g in NUGGETS]; U = np.array([[stated(*H[m][1:], *v) for m in LEAVE] for v in V]); E = np.array([e[m] for m in LEAVE])
    def choose(part):
        """The variogram that foretells the errors of these hidden stations best (log score for errors with a Laplace distribution), and its scale."""
        w = U[:, :, part].reshape(len(V), -1); c = (E[:, part].ravel() / w).mean(1); i = np.argmin(np.log(c) + np.log(w).mean(1)); return i, c[i]
    i = choose(np.ones(len(S), bool))[0]; v = V[i]; u = dict(zip(LEAVE, U[i])); foretold = np.empty_like(E)
    for fold in range(5):                                                            # each fifth of the stations is judged by the variogram that the others choose
        part = np.arange(len(S)) % 5 == fold; k, c = choose(~part); foretold[:, part] = c * U[k][:, part]
    at = stated(*krige(X, y, Z, tree.query(Z, k=NEAR)[1], best, unit)[1:], *v)
    T = pd.DataFrame([(m, e[m].mean(), u[m].mean() / at.mean(), e[m].mean() / u[m].mean() * at.mean()) for m in LEAVE], columns=["stations hidden together", "promised error", "uncertainty there / at the targets", "corrected for the targets"])
    power = np.polyfit(np.log(foretold.mean(1)), np.log(E.mean(1)), 1)[0]; z = e[1] / u[1]; return T, power, z[cKDTree(X[S]).query(Z, k=min(near, len(S)))[1]].mean(1) * at


def own_error(lon, lat, value, lon_to, lat_to, seed=0, most=1000):
    """What the model states by itself, with no station hidden: the mean absolute and the root mean square error at the targets, from the exponential
    variogram that REML fits to the values of at most `most` stations. The map is the same as above."""
    X, Z, y = places(lon, lat), places(lon_to, lat_to), np.asarray(value, float); tree = cKDTree(X); gap = tree.query(X, k=2)[0][:, 1]; unit = np.median(gap); S = np.random.default_rng(seed).permutation(len(y)); near = tree.query(X[S[:200]], k=NEAR + 1)[1]; near = np.array([a[a != s][:NEAR] for a, s in zip(near, S)])
    best = min(MAPS, key=lambda v: np.mean((krige(X, y, X[S[:200]], near, v, unit, False)[0] - y[S[:200]]) ** 2)); s = S[:most]; D = np.linalg.norm(X[s][:, None] - X[s][None], axis=2) / unit; n = len(s); fits = []
    for j, r in enumerate(RANGES):
        E = np.exp(-D / r)
        for g in NUGGETS:
            L = np.linalg.cholesky((1 - g) * E + g * np.eye(n)); a, b = np.linalg.solve(L, np.c_[np.ones(n), y[s]]).T; v = (b @ b - (a @ b) ** 2 / (a @ a)) / (n - 1); fits.append(((n - 1) * np.log(v) + 2 * np.log(np.diag(L)).sum() + np.log(a @ a), j, g, v))
    _, j, g, v = min(fits); u = np.sqrt(v) * stated(*krige(X, y, Z, tree.query(Z, k=NEAR)[1], best, unit)[1:], j, g); return np.sqrt(2 / np.pi) * u.mean(), np.sqrt((u ** 2).mean())


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument("stations"); p.add_argument("targets"); p.add_argument("--log", type=float); p.add_argument("--out", default="expected_error.csv"); o = p.parse_args()
    A, B = pd.read_csv(o.stations).dropna(subset=["lon", "lat", "value"]), pd.read_csv(o.targets); y = A.value if o.log is None else np.log(A.value + o.log); T, power, local = expected_error(A.lon, A.lat, y, B.lon, B.lat); unit = "" if o.log is None else ", in log units (0.1 is about 10%)"
    model = own_error(A.lon, A.lat, y, B.lon, B.lat); print(T.round(3).to_string(index=False)); print(f"\nMean absolute error to expect at the targets: {local.mean():.3g} on average, {np.quantile(local, 0.1):.3g} at the easiest tenth and {np.quantile(local, 0.9):.3g} at the hardest{unit}")
    print(f"Second opinion, the error that the model states by itself: {model[0]:.3g} on average (root mean square {model[1]:.3g})")
    far = ". This is far from 1: do not trust the correction" if len(A) >= 200 else ". This is far from 1, but with fewer than 200 stations that is often chance"
    print(f"Check on stations that did not choose the variogram: hiding more of them raises the error with the power {power:.2f} of the stated uncertainty" + (" (1 is ideal)" if 0.7 <= power <= 1.4 else far)); B.assign(expected_error=local).to_csv(o.out, index=False); print(f"One value for each target is in {o.out}")


if __name__ == "__main__":
    main()
