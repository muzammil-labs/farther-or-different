"""Checks the map of the temperature study against direct refits, on real thermometer places and made-up readings. No temperature is read."""
import os
import sys
import numpy as np
import pytest
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/temperature/src", f"{ROOT}/design/run_c", f"{ROOT}/explore"]
pytestmark = pytest.mark.skipif(not os.path.exists(f"{ROOT}/data_meta/ghcnd-inventory.txt"), reason="needs the station lists")


def made_up(g, X, seed=0):
    """Colder to the north and higher up, with a smooth field and a local part."""
    r = np.random.default_rng(seed); w = r.normal(size=(200, 3)) / 400; f = np.sqrt(2 / 200) * np.cos(X @ w.T + r.uniform(0, 2 * np.pi, 200)).sum(1)
    return 12 - 0.8 * (g.lat.values - g.lat.values.mean()) - 6.0 * g.elev.values / 1000 + f + 0.35 * r.normal(size=len(g))


@pytest.fixture(scope="module", params=[("SW", 1959), ("USS", 1980), ("RS", 1935)])
def wave(request):
    from from_the_lists import NETS
    from gap import prepare_wave
    from geometry import WAVES, split_wave, xyz
    net, T = request.param; g = NETS[net]; X = xyz(g.lat, g.lon); T = next(t for t in sorted(WAVES, key=lambda t: abs(t - T)) if split_wave(g, X, t)); return g, X, prepare_wave(g, X, T, np.random.default_rng(3), "new", lean=True), *split_wave(g, X, T), made_up(g, X)


def test_errors_are_those_of_a_direct_refit(wave):
    from gap import VARIOGRAMS, weights
    from maptests import block_of
    from trend import errors
    g, X, r, old, new, y = wave; y = y.copy(); truth = y[new].copy(); e = errors(r, y, X, g, old); b = block_of(g.lat.values, g.lon.values, 200.0); t = r["tests"]; far = lambda j: np.linalg.norm(X[old] - X[j], axis=1); lon = np.radians(g.lon.values)
    east = np.degrees(np.angle(np.exp(1j * (lon - np.angle(np.exp(1j * lon).mean()))))); F = np.c_[np.ones(len(g)), g.lat.values, east, g.elev.values]                       # other units on purpose: least squares does not mind

    def direct(j, near, hidden, c):
        keep = np.setdiff1d(old, hidden); beta = np.linalg.lstsq(F[keep], y[keep], rcond=None)[0]; w = weights(X, np.array([j]), near[None], [VARIOGRAMS[c]])[0][0].astype(float); return abs(F[j] @ beta + (w * (y[near] - F[near] @ beta)).sum() - y[j])
    L = t["leave one out"]; by = [np.array([direct(L["st"][k], L["nbr"][k], [L["st"][k]], c) for k in range(min(200, len(L["st"])))]) for c in range(9)]; c = int(np.argmin([(v ** 2).mean() for v in by])); assert np.allclose(by[c], e["tests"]["leave one out"][:200], atol=1e-4)
    hide = {"leave three out": lambda q, k: old[np.argsort(far(q["st"][k]))[:3]], "200 km blocks": lambda q, k: old[b[old] == b[q["st"][k]]], "distance matching": lambda q, k: old[far(q["st"][k]) < np.linalg.norm(X[q["nbr"][k, 0]] - X[q["st"][k]]) - 1e-9]}; pick = np.random.default_rng(1)
    for name, h in hide.items():
        for k in pick.choice(len(t[name]["st"]), min(25, len(t[name]["st"])), replace=False):
            if len(old) - len(h(t[name], k)) >= 30:                                      # with very few stations left the two ways to solve a singular fit may differ
                assert abs(direct(t[name]["st"][k], t[name]["nbr"][k], h(t[name], k), c) - e["tests"][name][k]) < 1e-3, (name, k)
    for kind in ("remote", "hidden"):
        for k in pick.choice(len(r[kind]["st"]), min(25, len(r[kind]["st"])), replace=False) if r[kind] else ():
            s, m = r[kind]["st"][k], r[kind]["m"][k]
            if len(old) - m >= 30:
                assert abs(direct(s, r[kind]["nbr"][k], old[np.argsort(far(s))[:m]], c) - e[kind][k]) < 1e-3, kind
    assert np.allclose([direct(j, n, [], c) for j, n in zip(r["new"]["st"][:25], r["new"]["nbr"][:25])], e["new"][:25], atol=1e-3)
    y[new] = np.nan; hidden = errors(r, y, X, g, old); assert np.isnan(hidden["new"]).all() and all(np.allclose(hidden["tests"][k], e["tests"][k]) for k in e["tests"]) and np.isfinite(truth).all()    # sealed readings change nothing and stay sealed


def test_a_network_across_180_degrees_is_not_torn():
    import pandas as pd
    from trend import drivers
    g = pd.DataFrame(dict(lat=[60.0, 61, 62, 63], lon=[170.0, 178, -178, -170], elev=[0.0, 1, 2, 3])); assert np.allclose(np.diff(drivers(g)[:, 2]), [0.8, 0.4, 0.8])
