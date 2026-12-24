"""Stage 7. Secondary results and robustness checks, in the order of sections 12 and 13 of the pre-registration.
python src/secondary.py --rehearse [--every 6]   on made-up rain, opens nothing
python src/secondary.py                          after stage 6 has opened the seal"""
import argparse
import contextlib
import functools
import os
import pickle
import sys
import time
from multiprocessing import Pool
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gap
import geometry
from common import FULL, ROOT, SEED, has_total, least, networks, saved, waves_of
from gap import CELLS, LEVEL_PAIRS, VARIOGRAMS, bundle, conclude, errors, prepare_wave, ratio, weights
from geometry import CAL_D, CAL_S, TWINS, WAVES, WITHIN, split_wave, xyz
from maptests import TESTS, block_of, five_tests, nearest_outside
from opened import HARDER, made_up, overall_table, per_country, rain

BASE = dict(kind="new", rule="main", full=FULL, lag=0, ages=False, unit="log", within=WITHIN, shrink=1.0, height=False, merged=False, model="kriging", use="tests")
SAVED = ("remote", "swap", "blocks", "mm")                                  # these start from the stations saved in stage 2
VARIANTS = {"remote": {}, "swap": dict(kind="swap"), "age 0": dict(ages=True), "age 3": dict(ages=True, lag=3), "age 6": dict(ages=True, lag=6), "anywhere": dict(within=0), "height": dict(height=True),
            "trend": dict(model="trend"), "forest": dict(model="forest"), "blocks": {}, "mm": dict(unit="mm"), "spatial": dict(rule="spatial"), "long": dict(rule="long"),
            "330 days": dict(full=330), "360 days": dict(full=360), "calipers": dict(shrink=0.5), "one network": dict(merged=True)}
FOLDS, BLOCKS = ("ten random folds", "ten folds of blocks"), ("100 km blocks", "200 km blocks", "400 km blocks")
names_of = lambda v: FOLDS if v == "forest" else BLOCKS if v == "blocks" else TESTS


@functools.lru_cache(None)
def joined():
    """All operators of a country as one network: only the US and Canada have several."""
    out = {}
    for i, c in enumerate(("CA", "US")):
        g = pd.concat([g for k, (_, g, _) in networks().items() if k[:2] == c], ignore_index=True); out[c] = (1000 + i, g, xyz(g.lat, g.lon))
    return out


def twins_alike_in_height(L, P, X, within=WITHIN, B=TWINS, z=None, reach=200.0):
    """geometry.twins, with one more rule: elevations must agree within 200 m."""
    n = len(L["station"]); out = np.full((n, B), -1); box = 1 / np.array([CAL_D, CAL_D, CAL_D, CAL_S]); tree = cKDTree(P["geo"] * box)
    for j in range(n):
        r = np.asarray(tree.query_ball_point(L["geo"][j] * box, 1.0, p=np.inf), int); s, me = P["station"][r], L["station"][j]
        r = r[(s != me) & (((X[s] - X[me]) ** 2).sum(1) <= within ** 2) & (np.abs(z[s] - z[me]) <= reach)]
        if len(r) >= B:
            r = r[np.argsort((((P["geo"][r] - L["geo"][j]) * geometry.SCALE) ** 2).sum(1), kind="stable")]; r = r[np.sort(np.unique(P["station"][r], return_index=True)[1])][:B]
            if len(r) == B:
                out[j] = r
    return out


@contextlib.contextmanager
def matching(shrink, z):
    """Narrower calipers, or twins at a similar height, for the calls inside."""
    before = geometry.CAL_D, geometry.CAL_S, gap.twins; geometry.CAL_D, geometry.CAL_S = CAL_D * shrink, CAL_S * shrink
    if z is not None:
        gap.twins = functools.partial(twins_alike_in_height, z=z)
    try:
        yield
    finally:
        geometry.CAL_D, geometry.CAL_S, gap.twins = before


def trend_errors(r, y, X, g, old):
    """Kriging of what a straight line on elevation leaves over. For every station the line is fitted without the stations its test
    hides, by taking their sums away. As the weights add up to one, only the slope of the line matters."""
    x = g.elev.values / 1000; sums = np.stack([np.ones(len(g)), x, y, x * x, x * y], 1); whole = sums[old].sum(0); tree = cKDTree(X[old]); b = block_of(g.lat.values, g.lon.values)

    def slope(hidden):
        n, sx, sy, sxx, sxy = (whole - hidden).T; d = sxx - sx * sx / n
        return np.divide(sxy - sx * sy / n, d, out=np.zeros(len(d)), where=d > 1e-9)

    def nearest(q, m):                                                      # sums of a station and its m - 1 nearest
        m = np.broadcast_to(m, len(q["st"])); i = tree.query(X[q["st"]], k=range(1, int(m.max()) + 1))[1]; return np.cumsum(sums[old[i]], 1)[np.arange(len(m)), m - 1]

    t = r["tests"]; S = t["leave one out"]["st"]; near = tree.query(X[S], k=min(len(old), 320))[1]; cut = (old[near] == t["distance matching"]["nbr"][:, :1]).argmax(1)
    square = pd.DataFrame(sums[old]).groupby(b[old]).sum()
    H = {"new": np.zeros((len(r["new"]["st"]), 5)), "leave one out": nearest(t["leave one out"], 1), "leave three out": nearest(t["leave three out"], 3),
         "200 km blocks": square.loc[b[t["200 km blocks"]["st"]]].values, "distance matching": nearest(t["distance matching"], cut), **{k: nearest(r[k], r[k]["m"]) for k in ("remote", "hidden") if r[k]}}
    B = {k: slope(h) for k, h in H.items()}

    def e(name, q, c, k=None):
        s, n = q["st"][:k], q["nbr"][:k]; w = weights(X, s, n, [VARIOGRAMS[c]])[0]; return np.abs((w * y[n]).sum(1) + B[name][:k] * (x[s] - (w * x[n]).sum(1)) - y[s])
    c = int(np.argmin([np.mean(e("leave one out", t["leave one out"], i, 200) ** 2) for i in range(len(VARIOGRAMS))]))
    out = {k: e(k, r[k], c) if r[k] else np.empty(0) for k in ("new", "remote", "hidden")}; out["tests"] = {k: e(k, q, c) for k, q in t.items() if k != "target weighting"}
    out["tests"]["target weighting"] = out["tests"]["leave one out"]; return out


def forest_errors(y, X, g, old, new, rng):
    """A random forest on position, elevation and the 8 nearest values, tested by ten random folds and by ten folds of whole 200 km
    squares. The 8 values always come from training stations, and never from the station itself."""
    from sklearn.ensemble import RandomForestRegressor
    P = np.c_[g.lat, g.lon, g.elev].astype(float); seed = int(rng.integers(2 ** 31))

    def predict(train, target):
        tree = cKDTree(X[train]); near = lambda s, own: y[train[tree.query(X[s], k=8 + own)[1][:, own:]]]
        m = RandomForestRegressor(200, min_samples_leaf=5, max_features=1 / 3, max_samples=min(3000, len(train)), random_state=seed, n_jobs=1).fit(np.c_[P[train], near(train, 1)], y[train])
        return np.abs(m.predict(np.c_[P[target], near(target, 0)]) - y[target])

    b = block_of(g.lat.values[old], g.lon.values[old]); size = np.zeros(10); fold = np.empty(len(old), int)
    for u in rng.permutation(np.unique(b)):                                 # squares in random order, each to the smallest fold so far
        f = int(size.argmin()); fold[b == u] = f; size[f] += (b == u).sum()
    out = {}
    for name, f in zip(FOLDS, (rng.permutation(len(old)) % 10, fold)):
        e = np.full(len(old), np.nan)
        for k in np.unique(f):
            if (f != k).sum() >= 40:                                        # as many as a wave needs
                e[f == k] = predict(old[f != k], old[f == k])
        out[name] = e
    cell = bundle(X, g, old, None, True)["cell"]; ok = {k: ~np.isnan(e) for k, e in out.items()}
    r = dict(new=dict(cell=bundle(X, g, new, None, True)["cell"]), tests={k: dict(cell=cell[o], w=np.ones(o.sum()) / max(o.sum(), 1)) for k, o in ok.items()}, matched=np.zeros(len(new), bool), far=np.zeros(len(new), bool), remote=None, hidden=None)
    return r, dict(new=predict(old, new), tests={k: e[ok[k]] for k, e in out.items()}, remote=np.empty(0), hidden=np.empty(0))


def one(job):
    """One variant in one wave. Saved at once, so that a stopped run goes on where it was."""
    name, net, T, rehearse = job; v = {**BASE, **VARIANTS[name]}; path = f"{ROOT}/data/{'rehearsal' if rehearse else 'runB'}/{name}/{net}_{T}.pkl"
    if os.path.exists(path):
        return net, T, pickle.load(open(path, "rb"))
    i, g, X = (joined() if v["merged"] else networks())[net]; rng = np.random.default_rng([SEED, i, T]); lat, lon, z, first = (g[c].values for c in ("lat", "lon", "elev", "first")); r = None
    if name in SAVED:
        r = saved(v["kind"], net, T)
        if name in ("remote", "blocks"):
            old = split_wave(g, X, T, "new", None, has_total(g, T))[0]; new, far = r["new"], r["far"]
        if name == "remote":
            r = None
            if far.any():
                q = bundle(X, g, new["st"][far], new["nbr"][far], True); d1 = np.linalg.norm(X[q["nbr"][:, 0]] - X[q["st"]], axis=1)
                r = dict(new=q, remote=None, hidden=None, matched=np.zeros(far.sum(), bool), far=far[far], tests={k: dict(bundle(X, g, s, n, True), w=w) for k, (s, n, w) in five_tests(X, g, old, q["st"], d1, rng, 3000).items()})
        if name == "blocks":
            S = r["tests"]["leave one out"]["st"]; tree = cKDTree(X[old]); r = {**r, "tests": {"leave one out": r["tests"]["leave one out"]}}
            for k in BLOCKS:
                km = float(k.split()[0]); n = nearest_outside(tree, X[S], block_of(lat[S], lon[S], km), block_of(lat[old], lon[old], km)); ok = n[:, 0] >= 0; r["tests"][k] = dict(bundle(X, g, S[ok], old[n[ok]], True), w=np.ones(ok.sum()) / max(ok.sum(), 1))
    else:
        valid = has_total(g, T, v["rule"], v["full"]); count = True
        if v["ages"]:                                                       # the same new stations in all three years, on waves that count in all three
            each = [has_total(g, T + k) for k in (0, 3, 6)] if T + 10 <= 2023 else []; count = bool(each)
            if count:
                stay = np.logical_and.reduce(each); each = [np.where(first <= T, a, stay) for a in each]; count = all(split_wave(g, X, T, "new", None, a) is not None for a in each); valid = each[v["lag"] // 3]
        if v["model"] != "kriging":
            valid = valid & ~np.isnan(z)
        s = split_wave(g, X, T, "new", None, valid) if count else None
        if s is not None and v["model"] != "forest":
            with matching(v["shrink"], z if v["height"] else None):
                r = prepare_wave(g, X, T, rng, "new", valid=valid, cap_test=3000, within=v["within"], lean=True)
        elif s is not None:
            r = "forest"
    out = None
    if r is not None:
        y = made_up(X, i, v["unit"]) if rehearse else rain(g, T, v["lag"], v["rule"], v["unit"])
        if v["model"] == "forest":
            r, e = forest_errors(y, X, g, *s, rng)
        else:
            e = trend_errors(r, y, X, g, s[0]) if v["model"] == "trend" else errors(r, y, X)
        if rehearse and v["kind"] == "new":
            e["new"] = e["new"] * HARDER[v["lag"]]
        assert all(np.isfinite(a).all() for a in (e["new"], e["remote"], e["hidden"], *e["tests"].values())), job
        slim = lambda q: q and {k: q[k] for k in ("cell", "ix", "w") if k in q}
        out = dict(matched=r["matched"], far=r["far"], tests={k: slim(q) for k, q in r["tests"].items()}, **{k: slim(r[k]) for k in ("new", "remote", "hidden")}), e
    os.makedirs(os.path.dirname(path), exist_ok=True); pickle.dump(out, open(path + ".part", "wb")); os.replace(path + ".part", path)
    return net, T, out


def run(name, rehearse, every, pool):
    """All waves of one variant: country -> [(stations, errors)]."""
    kind = VARIANTS[name].get("kind", "new"); nets = joined() if name == "one network" else {n: q for n, q in networks().items() if len(q[1]) >= 52}
    jobs = waves_of(kind) if name in SAVED else [(n, T) for n in nets for T in WAVES]; by = {}
    for net, T, out in pool.imap(one, [(name, n, T, rehearse) for n, T in jobs if not rehearse or (T - WAVES[0]) // 3 % every == 0], chunksize=1):
        if out is not None:
            by.setdefault(net[:2], []).append(out)
    return by


def without_twins(W):
    """New stations that have no twins: how many, how remote, and their error against that of the matched ones."""
    D = pd.concat([pd.DataFrame(dict(country=n[:2], T=T, km=r["km"], matched=r["matched"], error=e["new"], cell=r["new"]["cell"])) for n, T, r, e in W]); rows = []
    for c, q in D.groupby("country"):
        a, b = q[~q.matched], q[q.matched]
        if min(len(a), len(b)) >= least() and min(a.cell.nunique(), b.cell.nunique()) >= CELLS:
            rows.append((c, *ratio(*((s.error.values / len(s), np.full(len(s), s.error.mean() / len(s)), s.cell.values) for s in (a, b))), len(a), len(b)))      # corrected on 24 December 2026: means, not sums
    G = pd.DataFrame(rows, columns=["country", "gap", "var", "without", "with"]); near = pd.cut(D.km, [0, 5, 10, 20, 50, 1e9], labels=["under 5", "5-10", "10-20", "20-50", "over 50 km"]).rename("distance")
    return G, D.groupby([near, "matched"], observed=True).agg(stations=("error", "size"), km=("km", "median"), error=("error", "mean")).reset_index()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--rehearse", action="store_true"); ap.add_argument("--every", type=int, default=1); ap.add_argument("--only", nargs="*"); a = ap.parse_args(); t0 = time.time()
    out = f"{ROOT}/data/rehearsal" if a.rehearse else f"{ROOT}/results"; assert a.rehearse or os.path.exists(f"{ROOT}/results/opened.json"), "stage 6 comes first"
    W = pickle.load(open(f"{ROOT}/data/{'rehearsal/' if a.rehearse else ''}main.pkl", "rb")); by, need = {}, least()
    for net, T, r, e in W:
        by.setdefault(net[:2], []).append((r, e, T))
    plain = {c: [(r, e) for r, e, _ in w] for c, w in by.items()}; main_rows = per_country(plain, TESTS); tables, rows = [], []

    def add(section, label, R, parts=("test", "look-alikes")):
        R = R[R.part.isin(parts)]; T = overall_table(R, need); tables.append(T.assign(section=section, analysis=label)); rows.append(R.assign(section=section, analysis=label))
        print(f"{section:5s} {label:38s}", " ".join(f"{x:+.0f}" if x == x else "-" for x in T.gap), f"  {time.time() - t0:.0f} s", flush=True)

    add("main", "main result", main_rows)
    with Pool(2) as pool:
        go = lambda name, **k: per_country(run(name, a.rehearse, a.every, pool), names_of(name), **k); wanted = lambda n: a.only is None or n in a.only
        if wanted("remote"):
            R = pd.concat([go("remote", groups=False), per_country(plain, (), far=True)]); add("12.1", "remote new stations only", R)
        for name, section, label, parts in (("swap", "12.2", "new gauges at old places", None), ("age 0", "12.3", "year 1 to 3 after opening", None), ("age 3", "12.3", "same stations 3 years on", None), ("age 6", "12.3", "same stations 6 years on", None),
                                            ("anywhere", "12.4", "twins from anywhere in the network", ("look-alikes",)), ("height", "12.4", "twins within 200 m of elevation", ("look-alikes",)),
                                            ("trend", "12.5", "kriging with a trend on elevation", None), ("blocks", "12.6", "block size", ("test",)),
                                            ("mm", "13", "rain in mm, not logs", None), ("spatial", "13", "spatial check obeyed", None), ("long", "13", "long-record checks ignored", None), ("330 days", "13", "330 days", None), ("360 days", "13", "360 days", None),
                                            ("calipers", "13", "calipers halved", ("look-alikes",))):
            if wanted(name):
                add(section, label, go(name), parts or ("test", "look-alikes"))
        if wanted("one network"):
            R = go("one network"); add("13", "all operators as one network", pd.concat([R, main_rows[~main_rows.country.isin(R.country.unique())]]))
        add("13", "RMSE instead of mean error", per_country(plain, TESTS, squared=True)); add("13", "waves from 1956 only", per_country({c: [(r, e) for r, e, T in w if T >= 1956] for c, w in by.items()}, TESTS))
        if wanted("forest"):
            add("12.5", "random forest", go("forest", groups=False), ("test",))
    S = pd.concat(tables).sort_values("section", key=lambda s: s.map({k: i for i, k in enumerate(["main", "12.1", "12.2", "12.3", "12.4", "12.5", "12.6", "13"])}), kind="stable")
    S.loc[S.section.str.startswith("12"), "verdict"] = ""                                      # secondary results carry no verdict
    S[["section", "analysis", *[c for c in S if c not in ("section", "analysis")]]].to_csv(f"{out}/secondary.csv", index=False, float_format="%.5g"); pd.concat(rows).to_csv(f"{out}/secondary_by_country.csv", index=False, float_format="%.6g")
    M = overall_table(main_rows, need).set_index(["part", "name"]); L = pd.concat([overall_table(main_rows[main_rows.country != c], need).assign(left_out=c) for c in sorted(main_rows[main_rows.n >= need].country.unique())])
    L["main_verdict"] = [M.verdict[k] for k in zip(L.part, L.name)]; L.to_csv(f"{out}/leave_one_country_out.csv", index=False, float_format="%.5g")
    G, D = without_twins(W); D.to_csv(f"{out}/without_twins.csv", index=False, float_format="%.4g"); G.to_csv(f"{out}/without_twins_by_country.csv", index=False, float_format="%.5g"); c = conclude(G.gap.values, G["var"].values, LEVEL_PAIRS)
    print("verdicts that change when one country is left out:", ", ".join(f"{q['name']} without {q.left_out}: {q.verdict}" for _, q in L[L.verdict != L.main_verdict].iterrows()) or "none")
    print(f"12.7 new stations without twins: {int((~np.concatenate([r['matched'] for _, _, r, _ in W])).sum())}; error against matched ones {100 * np.expm1(c['mean']):+.0f}% ({100 * np.expm1(c['low']):+.0f} to {100 * np.expm1(c['high']):+.0f}), {c['countries']} countries; {time.time() - t0:.0f} s" + ("  [REHEARSAL]" if a.rehearse else ""))


if __name__ == "__main__":
    main()
