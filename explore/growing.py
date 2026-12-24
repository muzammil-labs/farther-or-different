"""EXPLORATORY, written on 24 December 2026, after a reader's question. The pre-registration drops waves with more new than old stations, and
the first drafts of the paper did not say so. Which waves did that rule alone remove? What did the five tests promise there, and did the
ratio foretell it? What would the main result be with these waves?
The rule is taken out of a copy of split_wave (src/geometry.py). All else is the code of the study.
python explore/growing.py    Writes results/growing_networks.csv and results/growing_networks_averages.csv"""
import inspect
import json
import os
import shutil
import subprocess
import sys
import tempfile
import numpy as np
import pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore"]
import gap
import geometry
import parameters
import targets
from common import SEED, has_total, networks
from gap import VARIOGRAMS, weights
from opened import rain
from three_uses import chosen_on_old_stations, stated
RULE = " or len(new) > len(old)"; FIVE = {"leave 1 out": "leave one out", "leave 3 out": "leave three out", "200 km blocks": "200 km blocks", "distance matching": "distance matching", "target weighting": "target weighting"}


def without_the_rule():
    code = inspect.getsource(geometry.split_wave); assert code.count(RULE) == 1; space = dict(vars(geometry)); exec(code.replace(RULE, ""), space); return space["split_wave"]


def wave(net, T, split):
    """One wave as in the main study and in explore/targets.py: every way of hiding, the new stations and the parts of the stated uncertainty."""
    i, g, X = networks()[net]; ok = has_total(g, T); y = rain(g, T); keep = gap.split_wave, targets.split_wave, targets.saved; gap.split_wave = targets.split_wave = split; r = gap.prepare_wave(g, X, T, np.random.default_rng([SEED, i, T]), "new", valid=ok, cap_test=3000, lean=True); targets.saved = lambda *_: r
    S, N = (r["tests"]["leave one out"][k][:200] for k in ("st", "nbr")); c = int(np.argmin([np.mean(((weights(X, S, N, [v])[0] * y[N]).sum(1) - y[S]) ** 2) for v in VARIOGRAMS])); w = targets.one((net, T, c)); gap.split_wave, targets.split_wave, targets.saved = keep; return w


def rows(w):
    v = chosen_on_old_stations(w); n = w["new"]; real, u = np.abs(n["e"]).astype(float).mean(), stated(n, v).mean(); out = []
    for key, name in FIVE.items():
        q = w["aim"]["all"].get(key) or w["tests"][key]; p, h = q["w"] @ np.abs(q["e"]).astype(float), q["w"] @ stated(q, v); out.append(dict(net=w["net"], T=w["T"], old=w["old"], new=len(n["e"]), km_new=np.median(n["d1"]), km_old=np.median(w["tests"]["leave 1 out"]["d1"]), test=name, real=real, promised=p, found=100 * (p / real - 1), foretold=100 * (h / u - 1), left=100 * (p / real * u / h - 1)))
    return out


def averages():
    """The five tests and the look-alikes as registered, with these waves: explore/parameters.py on a changed copy of src/."""
    with tempfile.TemporaryDirectory() as t:
        shutil.copytree(f"{ROOT}/src", f"{t}/src", ignore=shutil.ignore_patterns("__pycache__"))
        for d in ("data", "data_meta", "results", "design"):
            os.symlink(f"{ROOT}/{d}", f"{t}/{d}")
        s = open(f"{t}/src/geometry.py").read(); assert s.count(RULE) == 1; open(f"{t}/src/geometry.py", "w").write(s.replace(RULE, "")); open(f"{t}/src/driver.py", "w").write(parameters.DRIVER)
        p = subprocess.run([sys.executable, "driver.py", json.dumps(dict(both=True)), f"{t}/out.csv"], cwd=f"{t}/src", env={**os.environ, "PYTHONPATH": f"{t}/src", "OPENBLAS_NUM_THREADS": "1"}, capture_output=True, text=True); assert p.returncode == 0, p.stderr[-800:]; return pd.read_csv(f"{t}/out.csv")


if __name__ == "__main__":
    split = without_the_rule(); found = []
    for net, (i, g, X) in networks().items():
        if len(g) >= 26:
            for T in geometry.WAVES:
                ok = has_total(g, T)
                if geometry.split_wave(g, X, T, "new", None, ok) is None and split(g, X, T, "new", None, ok) is not None:
                    found.append((net, T))
    R = pd.DataFrame([r for net, T in found for r in rows(wave(net, T, split))]); R.to_csv(f"{ROOT}/results/growing_networks.csv", index=False, float_format="%.5g"); print(R.round(2).to_string(index=False))
    check = rows(wave("US1", 2010, geometry.split_wave)); print("\nThe same code on a wave of the study, US1 2010:"); print(pd.DataFrame(check).round(3).to_string(index=False)); M = pd.read_csv(f"{ROOT}/results/main_by_wave.csv", keep_default_na=False); print(M[(M.net == "US1") & (M["T"].astype(int) == 2010)].to_string(index=False))
    A = averages(); A.to_csv(f"{ROOT}/results/growing_networks_averages.csv", index=False, float_format="%.5g"); print("\nThe registered averages with these waves"); print(A.round(1).to_string(index=False))
