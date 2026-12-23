"""Checks the code of stage 7 against direct calculations, on real places and made-up rain. Nothing real is read but places and day counts."""
import os
import sys
import numpy as np
import pytest
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
from common import has_total, networks, saved
from gap import VARIOGRAMS, prepare_wave, weights
from geometry import WITHIN, candidates, split_wave, targets, twins
from maptests import block_of
from opened import made_up
from secondary import FOLDS, forest_errors, matching, trend_errors, twins_alike_in_height

pytestmark = pytest.mark.skipif(not os.path.isdir(f"{ROOT}/data/waves/new"), reason="needs stages 1 and 2")


@pytest.fixture(scope="module")
def wave():
    net, T = "SW", 1959; i, g, X = networks()[net]; ok = has_total(g, T) & g.elev.notna().values; r = prepare_wave(g, X, T, np.random.default_rng(3), "new", valid=ok, lean=True)
    return g, X, T, ok, r, *split_wave(g, X, T, "new", None, ok), made_up(X, i)


def test_the_line_is_the_one_a_refit_would_give(wave):
    g, X, T, ok, r, old, new, y = wave; e = trend_errors(r, y, X, g, old); x = g.elev.values / 1000; b = block_of(g.lat.values, g.lon.values); t = r["tests"]
    far = lambda j: np.linalg.norm(X[old] - X[j], axis=1)

    def direct(j, near, hidden, c):
        keep = np.setdiff1d(old, hidden); slope, level = np.polyfit(x[keep], y[keep], 1); w = weights(X, np.array([j]), near[None], [VARIOGRAMS[c]])[0][0].astype(float)
        return abs(level + slope * x[j] + (w * (y[near] - level - slope * x[near])).sum() - y[j])
    hide = {"leave one out": lambda q, k: [q["st"][k]], "leave three out": lambda q, k: old[np.argsort(far(q["st"][k]))[:3]], "200 km blocks": lambda q, k: old[b[old] == b[q["st"][k]]],
            "distance matching": lambda q, k: old[far(q["st"][k]) < np.linalg.norm(X[q["nbr"][k, 0]] - X[q["st"][k]]) - 1e-9]}
    L = t["leave one out"]; errors_by_c = [np.array([direct(L["st"][k], L["nbr"][k], [L["st"][k]], c) for k in range(min(200, len(L["st"])))]) for c in range(9)]; c = int(np.argmin([(v ** 2).mean() for v in errors_by_c]))
    assert np.allclose(errors_by_c[c], e["tests"]["leave one out"][:200], atol=2e-5)
    pick = np.random.default_rng(1)
    for name, h in hide.items():
        for k in pick.choice(len(t[name]["st"]), 25, replace=False):
            assert abs(direct(t[name]["st"][k], t[name]["nbr"][k], h(t[name], k), c) - e["tests"][name][k]) < 2e-5, name
    for k in pick.choice(len(r["hidden"]["st"]), 25, replace=False):
        s = r["hidden"]["st"][k]; assert abs(direct(s, r["hidden"]["nbr"][k], old[np.argsort(far(s))[:r["hidden"]["m"][k]]], c) - e["hidden"][k]) < 2e-5
    for k in range(min(25, len(new))):
        assert abs(direct(r["new"]["st"][k], r["new"]["nbr"][k], [], c) - e["new"][k]) < 2e-5


def test_no_held_out_value_reaches_the_forest(wave):
    g, X, T, ok, r, old, new, y = wave; run = lambda z: forest_errors(z, X, g, old, new, np.random.default_rng(5))[1]["tests"]; a = run(y); b = block_of(g.lat.values, g.lon.values)[old]; j = 17
    one, square = y.copy(), y.copy(); one[old[j]] += 100; square[old[b == b[j]]] += 100
    for name, z in zip(FOLDS, (one, square)):                       # if the forest cannot see the change, the error moves by exactly 100
        v = run(z)[name][j]; assert min(abs(abs(100 - v) - a[name][j]), abs(abs(v - 100) - a[name][j])) < 1e-9, name


def test_twins_at_a_similar_height(wave):
    g, X, T, ok, r, old, new, y = wave; L, P, z = targets(X, old, new), candidates(X, old), g.elev.values
    for k in P:
        assert (twins_alike_in_height(L, P[k], X, z=z, reach=1e9) == twins(L, P[k], X, WITHIN)).all()
        t = twins_alike_in_height(L, P[k], X, z=z); m = t[:, 0] >= 0; assert m.any() and np.abs(z[P[k]["station"][t[m]]] - z[new[m]][:, None]).max() <= 200


def test_changed_matching_ends_with_the_call(wave):
    import gap, geometry
    before = geometry.CAL_D, geometry.CAL_S, gap.twins
    with matching(0.5, wave[0].elev.values):
        assert geometry.CAL_D == before[0] / 2 and gap.twins is not before[2]
    assert (geometry.CAL_D, geometry.CAL_S, gap.twins) == before


def test_ages_use_the_same_new_stations():
    folder = f"{ROOT}/data/rehearsal"
    if not os.path.isdir(f"{folder}/age 0"):
        pytest.skip("needs a rehearsal")
    import pickle
    n = 0
    for f in os.listdir(f"{folder}/age 0"):
        a, b, c = (pickle.load(open(f"{folder}/age {k}/{f}", "rb")) for k in (0, 3, 6)); assert (a is None) == (b is None) == (c is None)
        if a:
            assert (a[0]["new"]["cell"] == b[0]["new"]["cell"]).all() and (a[0]["new"]["cell"] == c[0]["new"]["cell"]).all(); n += 1
    assert n > 0
