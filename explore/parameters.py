"""EXPLORATORY, written after the true errors were opened. Changes every fixed number of the design that no pre-registered check
varied, one at a time, and works out the five tests and the look-alikes again. Each setting runs on a changed copy of src/, so the
frozen code stays as it is. Writes results/parameters.csv.   python explore/parameters.py"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

DRIVER = r'''
import json, os, sys
from multiprocessing import Pool
import numpy as np
from common import SEED, has_total, networks
from gap import VARIOGRAMS, bundle, errors, prepare_wave
from geometry import WAVES, split_wave, targets
from maptests import TESTS, five_tests
from opened import overall_table, per_country, rain
O = dict(cap=3000, both=False, offset=10.0, seed=SEED, need=20); O.update(json.loads(sys.argv[1]))

def one(job):
    net, T = job; i, g, X = networks()[net]; rng = np.random.default_rng([O["seed"], i, T]); ok = has_total(g, T)
    if O["both"]:
        r = prepare_wave(g, X, T, rng, "new", valid=ok, cap_test=O["cap"], lean=True)
        if r is None: return None
    else:
        s = split_wave(g, X, T, "new", None, ok)
        if s is None: return None
        old, new = s; L = targets(X, old, new); r = dict(new=bundle(X, g, new, L["nbr"], True), tests={k: dict(bundle(X, g, q, n, True), w=w) for k, (q, n, w) in five_tests(X, g, old, new, L["d1"], rng, O["cap"]).items()}, remote=None, hidden=None, matched=np.zeros(len(new), bool), far=np.zeros(len(new), bool))
    y = np.log(rain(g, T, unit="mm") + O["offset"]); e = errors(r, y, X); slim = lambda q: q and {k: q[k] for k in ("cell", "ix", "w") if k in q}
    return net, dict(matched=r["matched"], far=r["far"], tests={k: slim(q) for k, q in r["tests"].items()}, **{k: slim(r[k]) for k in ("new", "remote", "hidden")}), e

if __name__ == "__main__":
    by, n = {}, 0
    with Pool(2) as pool:
        for q in pool.imap_unordered(one, [(n, T) for n, (_, g, _) in networks().items() if len(g) >= 26 for T in WAVES], chunksize=4):
            if q: by.setdefault(q[0][:2], []).append(q[1:]); n += len(q[2]["new"])
    overall_table(per_country(by, TESTS, groups=O["both"]), O["need"]).assign(new_stations=n).to_csv(sys.argv[2], index=False)
'''
G, M, P, C = "geometry.py", "maptests.py", "gap.py", "common.py"
S = lambda *subs, **o: (subs, o)
SETTINGS = {
    "as registered": S(both=True),
    "8 neighbours in the map (16)": S((G, "NBR, NK = 8, 16", "NBR, NK = 8, 8"), both=True), "32 neighbours": S((G, "NBR, NK = 8, 16", "NBR, NK = 8, 32"), both=True),
    "one fixed variogram, 150 km and 0.3 (best of 9)": S((P, "for r in (50.0, 150.0, 450.0) for g in (0.1, 0.3, 0.6)", "for r in (150.0,) for g in (0.3,)"), both=True),
    "best of 42 variograms": S((P, "for r in (50.0, 150.0, 450.0) for g in (0.1, 0.3, 0.6)", "for r in (25.0, 50.0, 100.0, 200.0, 400.0, 800.0) for g in (0.02, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8)"), both=True),
    "variogram chosen on 1000 stations (200)": S((P, "e(loo, i, 200)", "e(loo, i, 1000)")),
    "ln(mm + 1) (+ 10)": S(offset=1.0, both=True), "ln(mm + 50)": S(offset=50.0, both=True),
    "same place within 0.2 km (1 km)": S((G, "ids, km=1.0", "ids, km=0.2"), (G, "axis=1) <= 1.0)", "axis=1) <= 0.2)")), "same place within 3 km": S((G, "ids, km=1.0", "ids, km=3.0"), (G, "axis=1) <= 1.0)", "axis=1) <= 3.0)")),
    "moved gauge within 1 km only (5 km)": S((G, "query_ball_point(X[new], 5.0)", "query_ball_point(X[new], 1.0)")), "moved gauge within 10 km": S((G, "query_ball_point(X[new], 5.0)", "query_ball_point(X[new], 10.0)")),
    "waves with 20 old and 6 new stations (40, 12)": S((G, "MIN_OLD, MIN_NEW = 40, 12", "MIN_OLD, MIN_NEW = 26, 6")), "waves with 100 old and 30 new": S((G, "MIN_OLD, MIN_NEW = 40, 12", "MIN_OLD, MIN_NEW = 100, 30")),
    "no archive rule (two thirds)": S((G, "2 / 3 * len(new)", "2 * len(new)")), "archive rule at one half": S((G, "2 / 3 * len(new)", "1 / 2 * len(new)")),
    "another random sample": S(seed=1), "a third random sample": S(seed=2), "1000 test stations a wave (3000)": S(cap=1000),
    "weighting on thirds (fifths)": S((M, "target, parts=5", "target, parts=3")), "weighting on tenths": S((M, "target, parts=5", "target, parts=10")), "weighting on distance only": S((M, "rake([D[:, 0], z[S]], [d1, z[new]])", "rake([D[:, 0]], [d1])")),
    "blocks moved by half a block": S((M, "row = np.floor(np.asarray(lat, float) * 111.2 / km)", "row = np.floor(np.asarray(lat, float) * 111.2 / km + 0.5)"), (M, "np.floor(np.asarray(lon, float) / wide)", "np.floor(np.asarray(lon, float) / wide + 0.5)")),
    "variance over 1-degree cells (3)": S((P, "{int(a // 3)}_{int(b // 3)}", "{int(a // 1)}_{int(b // 1)}"), both=True), "variance over 6-degree cells": S((P, "{int(a // 3)}_{int(b // 3)}", "{int(a // 6)}_{int(b // 6)}"), (P, "LEAST, CELLS, COUNTRIES = 20, 5, 6", "LEAST, CELLS, COUNTRIES = 20, 3, 6"), both=True),
    "countries with 10 new stations (20)": S(need=10, both=True), "countries with 100 new stations": S(need=100, both=True),
    "one twin of each kind (3)": S((G, "TWINS, WITHIN = 3, 500.0", "TWINS, WITHIN = 1, 500.0"), both=True), "ten twins": S((G, "TWINS, WITHIN = 3, 500.0", "TWINS, WITHIN = 10, 500.0"), both=True),
    "twins within 250 km (500)": S((G, "TWINS, WITHIN = 3, 500.0", "TWINS, WITHIN = 3, 250.0"), both=True), "calipers doubled": S((G, "CAL_D, CAL_S = 0.20, 0.29", "CAL_D, CAL_S = 0.40, 0.58"), both=True)}


def main():
    out, t0 = [], time.time(); done = f"{ROOT}/data/explore/parameters"; os.makedirs(done, exist_ok=True)
    for name, (subs, options) in SETTINGS.items():
        keep = f"{done}/{''.join(ch if ch.isalnum() else '_' for ch in name)}.csv"
        if not os.path.exists(keep):
            with tempfile.TemporaryDirectory() as t:
                shutil.copytree(f"{ROOT}/src", f"{t}/src", ignore=shutil.ignore_patterns("__pycache__"))
                for d in ("data", "data_meta", "results", "design"):
                    os.symlink(f"{ROOT}/{d}", f"{t}/{d}")
                for f, a, b in subs:
                    s = open(f"{t}/src/{f}").read(); assert s.count(a) == 1, (name, a, s.count(a)); open(f"{t}/src/{f}", "w").write(s.replace(a, b))
                open(f"{t}/src/driver.py", "w").write(DRIVER); p = subprocess.run([sys.executable, "driver.py", json.dumps(options), keep], cwd=f"{t}/src", env={**os.environ, "PYTHONPATH": f"{t}/src", "OPENBLAS_NUM_THREADS": "1"}, capture_output=True, text=True)
                assert p.returncode == 0, (name, p.stderr[-800:])
        q = pd.read_csv(keep); out.append(q.assign(setting=name)); v = q.set_index("name")
        print(f"{name:50s} " + " ".join(f"{x:+5.1f}" for x in v.gap) + f"  {int(q.new_stations.iloc[0])} new, {v.countries.iloc[0]} countries  {time.time() - t0:.0f} s", flush=True)
    R = pd.concat(out); R[["setting", *[c for c in R if c != "setting"]]].to_csv(f"{ROOT}/results/parameters.csv", index=False, float_format="%.4g")


if __name__ == "__main__":
    main()
