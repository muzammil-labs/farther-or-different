"""The tool on made-up maps: the error it expects at far-away targets must be close to the error that is really made there."""
import os
import sys
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tool"))
import map_error
from map_error import MAPS, NEAR, expected_error, krige, places


def world(rng, n=700, m=500):
    """Stations crowded in the west, targets everywhere, and a made-up field with an exponential covariance (range 150 km, nugget 0.1)."""
    lon = np.r_[rng.uniform(0, 4, n * 3 // 4), rng.uniform(4, 12, n - n * 3 // 4)]; lat = rng.uniform(40, 47, n); lon_to, lat_to = rng.uniform(4, 12, m), rng.uniform(40, 47, m); X = places(np.r_[lon, lon_to], np.r_[lat, lat_to])
    C = 0.9 * np.exp(-np.linalg.norm(X[:, None] - X[None], axis=2) / 150) + 0.1 * np.eye(n + m); y = np.linalg.cholesky(C) @ rng.standard_normal(n + m); return lon, lat, y[:n], lon_to, lat_to, y[n:], X


def test_expected_error_is_close_where_leave_one_out_is_not():
    rng = np.random.default_rng(3); plain, tool = [], []
    for _ in range(12):
        lon, lat, y, lon_to, lat_to, truth, X = world(rng); T, power, local = expected_error(lon, lat, y, lon_to, lat_to); n = len(y); near = cKDTree(X[:n]).query(X[n:], k=NEAR)[1]; real = np.abs(krige(X[:n], y, X[n:], near, (150.0, 0.1), 1.0, False)[0] - truth).mean()
        plain.append(np.log(T["promised error"][0] / real)); tool.append(np.log(local.mean() / real))
    assert np.mean(plain) < -0.1 and abs(np.mean(tool)) < 0.06, (np.mean(plain), np.mean(tool))


def test_size_of_the_network_does_not_matter():
    """The same stations on a map ten times smaller must give the same answer. An earlier version had ranges in km and failed here."""
    lon, lat, y, lon_to, lat_to, _, _ = world(np.random.default_rng(5)); small = lambda v, c: c + (np.asarray(v) - c) / 10; a, b = expected_error(lon, lat, y, lon_to, lat_to), expected_error(small(lon, 6.0), small(lat, 43.5), y, small(lon_to, 6.0), small(lat_to, 43.5))
    assert abs(np.log(a[2].mean() / b[2].mean())) < 0.03 and 0.8 < a[1] < 1.25 and 0.8 < b[1] < 1.25, (a[2].mean(), b[2].mean(), a[1], b[1])


def own_error(lon, lat, y, lon_to, lat_to, truth):
    """The error that the tool's own map makes at the targets."""
    X, Z = places(lon, lat), places(lon_to, lat_to); tree = cKDTree(X); unit = np.median(tree.query(X, k=2)[0][:, 1]); S = np.random.default_rng(0).permutation(len(y))[:200]; near = tree.query(X[S], k=NEAR + 1)[1]; near = np.array([a[a != b][:NEAR] for a, b in zip(near, S)])
    best = min(MAPS, key=lambda v: np.mean((krige(X, y, X[S], near, v, unit, False)[0] - y[S]) ** 2)); return np.abs(krige(X, y, Z, tree.query(Z, k=NEAR)[1], best, unit, False)[0] - truth).mean()


def test_small_networks_lean_little():
    """With 40 stations single answers scatter by 18%. On average the tool is about 5% too hopeful, and leave one out 19% (300 made-up maps)."""
    plain, tool = [], []
    for k in range(80):
        lon, lat, y, lon_to, lat_to, truth, _ = world(np.random.default_rng([19, k]), 40, 150); T, _, local = expected_error(lon, lat, y, lon_to, lat_to); real = own_error(lon, lat, y, lon_to, lat_to, truth); plain.append(np.log(T["promised error"][0] / real)); tool.append(np.log(local.mean() / real))
    assert -0.12 < np.mean(tool) < 0.03 and np.mean(plain) < np.mean(tool) - 0.07, (np.mean(plain), np.mean(tool))


def test_stated_uncertainty_is_the_textbook_formula():
    from map_error import RANGES, stated
    rng = np.random.default_rng(1); X = np.c_[rng.uniform(0, 100, (40, 2)), np.zeros(40)]; Z = np.array([[50.0, 50.0, 0.0]]); nbr = np.argsort(np.linalg.norm(X - Z, axis=1))[None, :NEAR]; r, g = RANGES[1], 0.1; _, a, q = krige(X, rng.standard_normal(40), Z, nbr, (r, g), 10.0)
    D = np.linalg.norm(X[nbr[0]][:, None] - X[nbr[0]][None], axis=2) / 10; C = (1 - g) * np.exp(-D / r) + g * np.eye(NEAR); c = (1 - g) * np.exp(-np.linalg.norm(X[nbr[0]] - Z, axis=1) / 10 / r); s = np.linalg.solve(np.block([[C, np.ones((NEAR, 1))], [np.ones((1, NEAR)), np.zeros((1, 1))]]), np.r_[c, 1])
    assert np.isclose(stated(a, q, 1, g)[0] ** 2, 1 - s[:-1] @ c - s[-1])


def test_the_second_opinion_is_right_when_the_model_is():
    """In made-up normal fields the error that the model states by itself is right on average, for mean absolute and for root mean square errors."""
    a, b = [], []
    for k in range(12):
        lon, lat, y, lon_to, lat_to, truth, X = world(np.random.default_rng([29, k]), 300, 300); m, r = map_error.own_error(lon, lat, y, lon_to, lat_to); X, Z = places(lon, lat), places(lon_to, lat_to); near = cKDTree(X).query(Z, k=NEAR)[1]; e = krige(X, y, Z, near, (150.0, 0.1), 1.0, False)[0] - truth; a.append(np.log(m / np.abs(e).mean())); b.append(np.log(r / np.sqrt((e ** 2).mean())))
    assert abs(np.mean(a)) < 0.08 and abs(np.mean(b)) < 0.08, (np.mean(a), np.mean(b))
