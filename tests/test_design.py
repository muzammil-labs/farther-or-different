"""Checks that need no rainfall: no hidden value leaks into a prediction, twins match, weights are right. Run: python -m pytest -q"""
import os
import sys
import numpy as np
import pytest
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
from geometry import CAL_D, CAL_S, NK, load_networks, xyz, split_wave, candidates, targets, twins
from gap import VARIOGRAMS, PAIRS, weights, prepare_wave, errors, parts, country, overall


@pytest.fixture(scope="module")
def case():
    g = load_networks(os.path.join(ROOT, "data_meta"))["AS"]; X = xyz(g.lat, g.lon); T = 1971
    old, new = split_wave(g, X, T)
    row = prepare_wave(g, X, T, np.random.default_rng(1), cap=400, cap_hidden=1500)
    return g, X, T, old, new, row


def test_no_new_station_is_ever_a_neighbour(case):
    *_, old, new, row = case
    for k in ("new", "remote", "hidden", "loo"):
        assert np.isin(row[k]["nbr"], old).all() and not np.isin(row[k]["nbr"], new).any()


def test_hidden_values_never_reach_the_prediction(case):
    g, X, T, old, new, row = case; rng = np.random.default_rng(2); y = rng.normal(size=len(g)); q = row["hidden"]
    pred = (q["W"][4] * y[q["nbr"]]).sum(1)
    for j in rng.choice(len(q["st"]), 200, replace=False):
        hid = old[np.argsort(np.linalg.norm(X[old] - X[q["st"][j]], axis=1), kind="stable")[:q["m"][j]]]
        assert q["st"][j] in hid
        z = y.copy(); z[hid] += 1000
        assert abs((q["W"][4][j] * z[q["nbr"][j]]).sum() - pred[j]) < 1e-6
    r = row["remote"]
    assert not (r["nbr"] == r["st"][:, None]).any()


def test_twins_match_and_are_three_different_stations(case):
    g, X, T, old, new, _ = case; rng = np.random.default_rng(3); P = candidates(X, old, rng, None, 1500); L = targets(X, old, new)
    for k in P:
        t = twins(L, P[k]); ok = t[:, 0] >= 0; d = np.abs(P[k]["geo"][t[ok]] - L["geo"][ok][:, None])
        assert d[..., :3].max() <= CAL_D and d[..., 3].max() <= CAL_S
        assert all(len(set(s)) == 3 for s in P[k]["station"][t[ok]])


def test_weights_match_a_direct_solution(case):
    g, X, T, old, new, row = case; q = row["new"]
    for j in range(100):
        for c in (0, 4, 8):
            r, s = VARIOGRAMS[c]; P = X[q["nbr"][j]]; A = np.ones((NK + 1, NK + 1)); A[-1, -1] = 0
            for a in range(NK):
                for b in range(NK):
                    A[a, b] = (1 - s) * np.exp(-np.linalg.norm(P[a] - P[b]) / r) + (s if a == b else 0)
            w = np.linalg.solve(A, np.r_[(1 - s) * np.exp(-np.linalg.norm(P - X[q["st"][j]], axis=1) / r), 1])[:NK]
            assert np.abs(w - q["W"][c][j]).max() < 1e-5
    assert np.abs(q["W"].sum(2) - 1).max() < 1e-4


def test_gaps_add_up_and_follow_the_errors(case):
    g, *_, row = case; y = np.random.default_rng(4).normal(size=len(g)); e = errors(row, y); keep = np.ones(len(e["new"]), bool)
    a = country([parts(row, e, keep)]); e["new"] = e["new"] * 1.15; b = country([parts(row, e, keep)])
    assert abs(a["new vs hidden"][0] - a["new vs remote"][0] - a["remote vs hidden"][0]) < 1e-9
    assert abs(b["new vs remote"][0] - a["new vs remote"][0] - np.log(1.15)) < 1e-6 and abs(b["remote vs hidden"][0] - a["remote vs hidden"][0]) < 1e-9
    assert set(a) == set(PAIRS)


def test_average_over_countries_on_a_known_case():
    y = np.array([.10, .20, .00, .15, .05]); mu, se, t, k = overall(y, np.full(5, 1e-4))
    assert abs(mu - y.mean()) < 1e-6 and abs(se - y.std(ddof=1) / np.sqrt(5)) < 1e-4 and k == 5
