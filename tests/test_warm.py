"""The fourth trial: the map with a trend. No promise may know the temperature at the places of use, the stated uncertainty is the real one where the
assumptions hold, and without a trend everything is as in the third trial."""
import os
import sys
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/clustered"]
import foretell
import maps
import warm
from geometry import xyz


def network(n=600, seed=5):
    rng = np.random.default_rng(seed); lat, lon = 40 + 10 * rng.random(n), 5 + 14 * rng.random(n); z = rng.gamma(1.5, 300, n); X = xyz(lat, lon); D = np.linalg.norm(X[:, None] - X[None], axis=2); C = 0.95 * np.exp(-D / 450) + 0.05 * np.eye(n); return rng, X, lat, lon, z, C


def sample(X, lat, lon, design, k=0):
    rng = np.random.default_rng(k); s = maps.draw(design, X, maps.groups(X), rng); u, cells = maps.places_of_use(lat, lon, np.setdiff1d(np.arange(len(X)), s), rng, 400); return s, u


def test_no_promise_sees_the_truth():
    rng, X, lat, lon, z, C = network(); y = 20 - 0.6 * lat - 0.006 * z + np.linalg.cholesky(C) @ rng.standard_normal(len(X))
    for design in maps.DESIGNS:
        s, u = sample(X, lat, lon, design); other = y + 50; other[s] = y[s]; a, b = (warm.warm_map(X, lat, lon, z, q, s, u, 1e6, np.random.default_rng(1)) for q in (y, other)); assert all(a.pop(k) != b.pop(k) for k in ("real", "real_square")) and all(np.isclose(a[k], b[k], rtol=1e-9, equal_nan=True) for k in a), design


def test_without_a_trend_it_is_the_third_test():
    rng, X, lat, lon, z, C = network(); y = np.linalg.cholesky(C) @ rng.standard_normal(len(X)); flat = np.c_[np.ones(len(X)), np.zeros((len(X), 3))]
    for design in maps.DESIGNS:
        s, u = sample(X, lat, lon, design); a = warm.warm_map(X, lat, lon, z, y, s, u, 1e6, np.random.default_rng(2), flat); b = foretell.rehearse(X, lat, lon, z, y, s, u, 1e6, np.random.default_rng(2)); assert all(np.isclose(a[k], b[k], rtol=2e-3, equal_nan=True) for k in b if k in a), [(k, a[k], b[k]) for k in b if k in a and not np.isclose(a[k], b[k], rtol=2e-3, equal_nan=True)]


def test_the_weights_make_the_map_and_its_uncertainty():
    rng, X, lat, lon, z, C = network(); s, u = sample(X, lat, lon, "half"); Z = warm.trend.drivers(warm.pd.DataFrame(dict(lat=lat, lon=lon, elev=z))); Y = np.linalg.cholesky(C) @ rng.standard_normal((len(X), 1500)); v = (150.0, 0.3)
    for target, hide in ((u[:60], None), (s, np.linalg.norm(X[s][:, None] - X[s][None], axis=2) < 200)):
        ok = np.ones(len(target), bool) if hide is None else (~hide).sum(1) >= warm.NK; target, hide = target[ok], None if hide is None else hide[ok]; q = warm.predict(X, Z, s, Y[:, 0], target, hide, v); E = q["weight"] @ Y[s] - Y[target]; assert np.allclose(q["weight"].sum(1), 1) and np.allclose(E[:, 0], q["r"]) and (hide is None or not q["weight"][hide].any())
        assert np.allclose(E.std(1) / warm.stated(q, (450.0, 0.05)), 1, atol=0.12) and abs((E.std(1) / warm.stated(q, (450.0, 0.05))).mean() - 1) < 0.01


def test_a_trend_is_taken_out():
    rng, X, lat, lon, z, C = network(); y = np.linalg.cholesky(C) @ rng.standard_normal(len(X)); s, u = sample(X, lat, lon, "strong"); a, b = (warm.warm_map(X, lat, lon, z, q, s, u, 1e6, np.random.default_rng(3)) for q in (y, y + 8 - 0.5 * lat + 0.2 * lon - 0.006 * z)); assert all(np.isclose(a[k], b[k], rtol=1e-6) for k in a)


def test_the_rivals_with_a_trend():
    """Under the assumptions of the model every estimate that uses it is right on average, also with a trend in the data."""
    rng, X, lat, lon, z, C = network(400); G = np.linalg.cholesky(C); s, u = sample(X, lat, lon, "half"); R = warm.pd.DataFrame([warm.warm_map(X, lat, lon, z, 20 - 0.6 * lat - 0.006 * z + 0.7 * G @ rng.standard_normal(len(X)), s, u, 1e6, np.random.default_rng(k)) for k in range(60)]); square = lambda c: np.sqrt((R[c] ** 2).mean()); f = lambda a, b: a / b - 1
    assert abs(f(R.corrected.mean(), R.real.mean())) < 0.08 and abs(f(R["plain error of the model, REML"].mean(), R.real.mean())) < 0.08 and abs(f(square("Pronzato and Rendas, squares"), square("real_square"))) < 0.1 and abs(f(square("plain error of the model, REML, squares"), square("real_square"))) < 0.08 and f(R["leave one out"].mean(), R.real.mean()) < -0.15


def test_the_words_of_the_verdicts():
    """Made-up promises with a known fault give the words that the rules ask for."""
    from foretell import WAYS
    def words(fault, spread=0.02):
        rng = np.random.default_rng(6); rows = []
        for d in warm.FIVE:
            for c in range(8):
                for t in range(6):
                    k = np.exp(0.1 * rng.standard_normal()); q = dict(country=f"C{c}", year=t, design=d, real=1.0, real_square=1.2, corrected=np.exp(fault + spread * rng.standard_normal())); q.update({w: 0.6 * k for w in WAYS}); q.update({f"{w}: {x}": 0.6 * np.exp(-fault) for w in WAYS for x in ("foretold", "variogram of the map", "distance")}); q.update({w: 1.2 for w in warm.SQUARES}); q.update({w: 1.0 for w in ("divided, REML", "corrected, REML", "plain error of the model, REML")}); rows.append(q)
        v, T = warm.verdicts(warm.pd.DataFrame(rows)); return v
    v = words(0.0); assert (v.outcome[v.prediction != "setting"] == "holds").all() and (v.outcome[v.prediction == "setting"] == "as expected").all() and len(v) == 13
    v = words(-0.6); assert (v.outcome[v.prediction.isin(["G1", "G2"])] == "fails").all()


def test_the_guard_sees_the_borrowed_modules():
    used = {os.path.relpath(f, warm.ROOT) for f in (os.path.abspath(getattr(m, "__file__", None) or "/") for m in list(sys.modules.values())) if f.startswith(warm.ROOT + os.sep)}; assert {"temperature/src/trend.py", "temperature/src/geometry.py", "clustered/warm.py", "clustered/rivals.py", "clustered/agree.py", "clustered/foretell.py"} <= used
