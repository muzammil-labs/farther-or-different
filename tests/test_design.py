"""Checks that need no rainfall: no hidden value leaks into a prediction, twins match, weights are right. Run: python -m pytest -q"""
import os
import sys
import numpy as np
import pytest
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
from geometry import CAL_D, CAL_S, NK, WITHIN, load_networks, xyz, split_wave, candidates, targets, twins
from maptests import TESTS, block_of, match_distances, rake
from gap import VARIOGRAMS, PAIRS, prepare_wave, errors, promised, three_groups, overall, conclude, gate


@pytest.fixture(scope="module")
def case():
    g = load_networks(os.path.join(ROOT, "data_meta"))["AS"]; X = xyz(g.lat, g.lon); T = 1971
    old, new = split_wave(g, X, T)
    row = prepare_wave(g, X, T, np.random.default_rng(1), cap=400, cap_hidden=1500, cap_test=500)
    return g, X, T, old, new, row


def test_no_new_station_is_ever_a_neighbour(case):
    *_, old, new, row = case
    for q in [row["new"], row["remote"], row["hidden"], *row["tests"].values()]:
        assert np.isin(q["nbr"], old).all() and not np.isin(q["nbr"], new).any() and not (q["nbr"] == q["st"][:, None]).any()


def test_hidden_values_never_reach_the_prediction(case):
    g, X, T, old, new, row = case; rng = np.random.default_rng(2); y = rng.normal(size=len(g)); q = row["hidden"]
    pred = (q["W"][4] * y[q["nbr"]]).sum(1)
    for j in rng.choice(len(q["st"]), 200, replace=False):
        hid = old[np.argsort(np.linalg.norm(X[old] - X[q["st"][j]], axis=1), kind="stable")[:q["m"][j]]]
        assert q["st"][j] in hid
        z = y.copy(); z[hid] += 1000
        assert abs((q["W"][4][j] * z[q["nbr"][j]]).sum() - pred[j]) < 1e-6


def test_twins_match_and_are_three_different_stations(case):
    g, X, T, old, new, _ = case; rng = np.random.default_rng(3); P = candidates(X, old, rng, None, 1500); L = targets(X, old, new)
    for k in P:
        t = twins(L, P[k], X); ok = t[:, 0] >= 0; d = np.abs(P[k]["geo"][t[ok]] - L["geo"][ok][:, None])
        assert d[..., :3].max() <= CAL_D and d[..., 3].max() <= CAL_S
        s = P[k]["station"][t[ok]]; assert all(len(set(q)) == 3 for q in s)
        assert np.linalg.norm(X[s] - X[new[ok]][:, None], axis=2).max() <= WITHIN and ok.mean() > 0.3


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


def test_old_stations_are_at_least_1_km_apart(case):
    _, X, _, old, _, _ = case
    d = np.linalg.norm(X[old][:, None] - X[old][None, :400], axis=2); assert np.sort(d[d > 0])[0] > 1.0


def test_blocks_hide_the_whole_block(case):
    g, *_, row = case; q = row["tests"]["200 km blocks"]; b = block_of(g.lat.values, g.lon.values)
    assert (b[q["nbr"]] != b[q["st"]][:, None]).all() and len(q["st"]) > 400
    here = np.where(b == b[q["st"][0]])[0]; lat, lon = g.lat.values[here], g.lon.values[here]
    assert np.ptp(lat) * 111.2 <= 200.1 and np.ptp(lon) * 111.2 * np.cos(np.radians(np.abs(lat).max())) <= 200.1


def test_distance_matching_copies_the_target_distances():
    rng = np.random.default_rng(5); D = np.sort(rng.uniform(0, 100, (800, 60)), axis=1); target = rng.gamma(4, 4, 500)
    cut = match_distances(D, target, 40); got = np.sort(D[np.arange(800), cut]); grid = np.quantile(target, np.linspace(.05, .95, 19))
    assert np.abs(np.searchsorted(got, grid) / 800 - np.searchsorted(np.sort(target), grid) / 500).max() < 0.03
    assert (match_distances(D, D[:, 0], 40) <= 1).all()                                 # nothing to match, almost nothing removed


def test_raking_gives_the_target_shares():
    rng = np.random.default_rng(6); s = [rng.normal(size=900), rng.normal(size=900)]; t = [rng.normal(.5, 1, 400), rng.normal(-.3, 1, 400)]; s[1][:90] = np.nan; t[1][:80] = np.nan
    w = rake(s, t)
    for a, b in zip(s, t):
        e = np.nanquantile(b, [.2, .4, .6, .8]); share = lambda v, u: np.bincount(np.where(np.isnan(v), 5, np.searchsorted(e, v, side="right")), u, minlength=6)
        assert np.abs(share(a, w) - share(b, np.ones(400) / 400)).max() < 0.005


def test_gaps_follow_the_errors(case):
    g, *_, row = case; y = np.random.default_rng(4).normal(size=len(g)); e = errors(row, y); a, p = three_groups([(row, e)]), promised([(row, e)])
    more = {**e, "new": e["new"] * 1.15}; b, q = three_groups([(row, more)]), promised([(row, more)])
    assert set(a) == set(PAIRS) and set(p) == set(TESTS)
    assert abs(a["new vs hidden"][0] - a["new vs remote"][0] - a["remote vs hidden"][0]) < 1e-9
    assert abs(b["new vs remote"][0] - a["new vs remote"][0] - np.log(1.15)) < 1e-6 and abs(b["remote vs hidden"][0] - a["remote vs hidden"][0]) < 1e-9
    assert all(abs(p[t][0] - q[t][0] - np.log(1.15)) < 1e-6 for t in TESTS)


def test_average_verdict_and_gate_on_known_cases():
    y = np.array([.10, .20, .00, .15, .05]); mu, se, t, k = overall(y, np.full(5, 1e-4))
    assert abs(mu - y.mean()) < 1e-6 and abs(se - y.std(ddof=1) / np.sqrt(5)) < 1e-4 and k == 5
    v = np.full(8, 1e-4); z = np.linspace(-.005, .005, 8)
    assert conclude(z, v, .99)["verdict"] == "same" and conclude(z + .3, v, .99)["verdict"] == "different"
    assert conclude(z + .05, v, .99)["verdict"] == "different by less than 10%" and conclude(z * 60, v, .99)["verdict"] == "unclear"
    assert conclude(z[:5], v[:5], .99)["verdict"] == "not enough data"
    assert gate((z, v), (z, v)) and not gate((z + .1, v), (z, v)) and not gate((z[:5], v[:5]), (z, v))


def test_a_lean_row_gives_the_same_errors(case):
    g, X, T, *_ = case; y = np.random.default_rng(7).normal(size=len(g)); a, b = (prepare_wave(g, X, T, np.random.default_rng(8), cap=200, cap_hidden=500, cap_test=300, lean=q) for q in (False, True))
    p, q = errors(a, y), errors(b, y, X)
    assert b["new"]["W"] is None and all(np.allclose(p[k], q[k], atol=1e-6) for k in ("new", "remote", "hidden")) and all(np.allclose(p["tests"][k], q["tests"][k], atol=1e-6) for k in TESTS)
