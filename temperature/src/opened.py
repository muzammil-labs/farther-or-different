"""What the last stage shares: opening the seal, the temperature of every station afterwards, made-up temperature for rehearsals, and the tables."""
import functools
import hashlib
import json
import os
import subprocess
import time
import numpy as np
import pandas as pd
from common import ROOT, least, networks, temperature_of_old
from gap import CELLS, LEVEL_PAIRS, LEVEL_TESTS, PAIRS, conclude, ratio, three_groups
from geometry import WAVES

HARDER = {0: 1.15, 3: 1.08, 6: 1.0}                             # rehearsal: how much harder new places are 0, 3 and 6 years on


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def ready():
    """Everything that must hold before the seal is opened. Returns the commit."""
    git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True, check=True).stdout.strip()
    again = f"{ROOT}/results/placebo_again.csv"                     # Amendment 1: the placebo drawn 40 times decides, where there is one
    assert pd.read_csv(again if os.path.exists(again) else f"{ROOT}/results/placebo.csv").passed.all(), "the gate has not passed"
    assert git("status", "--porcelain") == "", "something is not committed"
    for f in ("checksums.txt", "promises.sha256", "c_foretold.sha256"):
        for line in open(f"{ROOT}/results/{f}"):
            code, path = line.split(); assert sha(f"{ROOT}/{path}") == code, f"{path} does not match its checksum"
    return git("rev-parse", "HEAD")


def open_seal():
    """Opens the sealed files, once: copies them to data/opened/ and notes when, and at which commit."""
    note = f"{ROOT}/results/opened.json"; assert not os.path.exists(note), "the seal was opened before"
    commit = ready(); os.makedirs(f"{ROOT}/data/opened", exist_ok=True)      # the note comes last, so an opening that was interrupted can be finished
    if subprocess.run(["git", "-C", ROOT, "rev-parse", "-q", "--verify", "refs/tags/run-c-frozen"], capture_output=True).returncode:
        subprocess.run(["git", "-C", ROOT, "tag", "run-c-frozen"], check=True)
    for T in WAVES:
        pd.read_csv(f"{ROOT}/data/sealed/{T + 4}.csv").to_csv(f"{ROOT}/data/opened/{T + 4}.csv", index=False)
    json.dump(dict(opened=time.strftime("%Y-%m-%d %H:%M:%S %Z"), commit=commit), open(note, "w"))


@functools.lru_cache(4)
def opened(T):
    return pd.read_csv(f"{ROOT}/data/opened/{T + 4}.csv", index_col="id")


def temperature(g, T):
    """Mean of year T + 4 in degrees Celsius at every station with a full year: old ones from the open file, new ones from the opened file."""
    y = temperature_of_old(g, T); return np.where(np.isnan(y), opened(T)["mean"].reindex(g.id).astype(float).values, y)


def smooth(X, rng, km, matern=False, m=1000):
    """A random field with standard deviation 1 at the places X. Its correlation falls as exp(-d / km), or for `matern` as that of a Matern field
    with smoothness 3/2: smoother close by. Sum of m random waves."""
    k = (rng.normal(size=(m, 3)) / np.sqrt(rng.chisquare(3, (m, 1)) / 3 if matern else rng.chisquare(1, (m, 1))) / km).astype(np.float32); turn = rng.uniform(0, 2 * np.pi, m).astype(np.float32)
    return np.concatenate([np.sqrt(2 / m) * np.cos(X[i:i + 2000].astype(np.float32) @ k.T + turn).sum(1) for i in range(0, len(X), 2000)])


def made_up(net, number=0, world="A"):
    """Made-up yearly means for one network, the same in all its waves, because the pattern of mean temperature hardly changes from year to
    year. Colder to the north and higher up, a smooth field, a local part, and a few stations that are plain wrong. Nothing real is read.
    world  A  exponential field, range between 100 and 1,000 km
           C  Matern field with smoothness 3/2
           D  as A, but temperature falls by 4 degrees per km of height in the west of the network and by 8 in the east"""
    i, g, X = networks()[net]; rng = np.random.default_rng([77, "ACD".index(world), number, i]); a = np.radians(g.lon.values); east = np.angle(np.exp(1j * (a - np.angle(np.exp(1j * a).mean()))))
    fall = 4 + 4 * (east - east.min()) / max(np.ptp(east), 1e-9) if world == "D" else 6.0
    return (12 - 0.8 * (g.lat.values - g.lat.values.mean()) - fall * g.elev.values / 1000 + smooth(X, rng, np.exp(rng.uniform(np.log(100), np.log(1000))), world == "C")
            + 0.35 * rng.normal(size=len(g)) + (rng.random(len(g)) < 0.005) * rng.choice([-4, 4], len(g)))


def promised_by(waves, names):
    """gap.promised for any list of tests. A wave without weights, or without stations, is left out for that test."""
    out = {}
    for t in names:
        test, real = [], []
        for r, e in waves:
            x, w, n = e["tests"][t], r["tests"][t]["w"], len(e["new"])
            if len(x) and n and np.isfinite(w).all():
                test.append((n * w * x, n * w * (w @ x), r["tests"][t]["cell"])); real.append((e["new"], np.full(n, e["new"].mean()), r["new"]["cell"]))
        if test:
            test, real = (tuple(np.concatenate(v) for v in zip(*q)) for q in (test, real)); out[t] = (*ratio(test, real), len(real[0]), len(np.unique(real[2])))
    return out


def per_country(by, names, far=False, groups=True, squared=False):
    """One row per country and outcome: gap, variance, stations, cells. `squared` compares root mean squared errors."""
    rows = []
    for c, waves in sorted(by.items()):
        if squared:
            waves = [(r, {k: ({t: x ** 2 for t, x in v.items()} if k == "tests" else v ** 2) for k, v in e.items()}) for r, e in waves]
        rows += [("test", t, c, *v) for t, v in promised_by(waves, names).items()] + [("look-alikes", t, c, *v) for t, v in ((three_groups(waves, far) or {}) if groups else {}).items()]
    R = pd.DataFrame(rows, columns=["part", "name", "country", "gap", "var", "n", "cells"])
    return R.assign(gap=R.gap / 2, var=R["var"] / 4) if squared else R


def in_words(part, c):
    """The verdict of section 7 for a test, of section 8 for a pair of groups."""
    if part != "test" or c["verdict"] in ("unclear", "not enough data"):
        return c["verdict"]
    side = "too hopeful" if c["direction"] < 0 else "too gloomy"
    return {"different": side, "different by less than 10%": f"slightly {side}", "same": "right within 10%"}[c["verdict"]]


def overall_table(R, need=None):
    """Average over countries for every outcome, in percent, with interval, verdict, spread and the interval for one more country."""
    need = need or least(); R = R[(R.n >= need) & (R.cells >= CELLS)]; out = []; pct = lambda v: 100 * np.expm1(v)
    for (part, name), q in R.groupby(["part", "name"], sort=False):
        c = conclude(q.gap.values, q["var"].values, LEVEL_TESTS if part == "test" else LEVEL_PAIRS); row = dict(part=part, name=name, countries=len(q), stations=int(q.n.sum()), verdict=in_words(part, c))
        if "mean" in c:
            row |= dict(gap=pct(c["mean"]), low=pct(c["low"]), high=pct(c["high"]), spread=100 * c["spread"], next_low=pct(c["next_low"]), next_high=pct(c["next_high"]))
        out.append(row)
    return pd.DataFrame(out, columns=["part", "name", "countries", "stations", "gap", "low", "high", "verdict", "spread", "next_low", "next_high"])


def reading(T):
    """The reading that section 8 gives to the three pairs."""
    v = T[T.part == "look-alikes"].set_index("name").verdict; differs = [k for k in PAIRS if v.get(k, "").startswith("different")]
    if any(v.get(k, "unclear") in ("unclear", "not enough data") for k in PAIRS):
        return "no claim about: " + ", ".join(k for k in PAIRS if v.get(k, "unclear") in ("unclear", "not enough data")) + (f"; different: {', '.join(differs)}" if differs else "")
    return {(): "new places are only farther away", ("new vs remote", "new vs hidden"): "new places are different, in a way their surroundings do not show",
            ("new vs hidden", "remote vs hidden"): "hiding neighbours does not imitate a remote place", ("new vs remote", "remote vs hidden"): "old remote stations are not like new ones",
            tuple(PAIRS): "all three differ: order and sizes are reported"}.get(tuple(differs), f"only one pair differs: {', '.join(differs)}, no reading beyond its size")
