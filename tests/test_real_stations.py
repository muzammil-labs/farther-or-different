"""Stage 3. Two checks on the real station set, after stages 1 and 2: the seal holds, and made-up rain still gives the numbers of the
pre-registration (section 11) on the stations that are left. No real amount of rain is read."""
import os
import sys
from multiprocessing import Pool
import numpy as np
import pandas as pd
import pytest
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path[:0] = [os.path.join(ROOT, "src"), os.path.join(ROOT, "design")]
from common import KINDS, has_total, least, networks, saved, waves_of
from gap import CELLS, conclude, errors, promised
from geometry import CAL_D, CAL_S, WAVES, WITHIN
from maptests import TESTS
from prepare import around
from simulate import field

pytestmark = pytest.mark.skipif(not os.path.isdir(f"{ROOT}/data/waves/new"), reason="needs stages 1 and 2")
WORLDS = 20
TABLE = {"leave one out": (-2, -11, -15), "leave three out": (3, -6, -11), "200 km blocks": (12, 2, -2), "distance matching": (-1, -10, -14), "target weighting": (-1, -10, -14)}


def test_no_sealed_amount_in_any_open_file():
    first = pd.concat([g for _, g, _ in networks().values()]).set_index("id")["first"]; seal = pd.read_csv(f"{ROOT}/results/seal_list.csv.gz").groupby("year").id.agg(set)
    for T in WAVES:
        y = T + 4; o = pd.read_csv(f"{ROOT}/data/totals/{y}.csv", index_col="id"); hidden = seal.get(y, set()); amounts = [c for c in o if c.startswith("rain")]
        assert hidden == set(first.index[first.between(T + 1, T + 3)])
        assert o.index[o.group == "new"].isin(list(hidden)).all() and (o.group[o.index.isin(list(hidden))] == "new").all()
        assert len(amounts) == 3 and o.loc[o.group != "old", amounts].isna().all().all() and (first[o.index[o.group == "old"]] <= T).all()
        assert set(pd.read_csv(f"{ROOT}/data/sealed/{y}.csv", usecols=["id"]).id) <= hidden


def test_no_script_before_stage_6_opens_the_sealed_files():
    for f in ("geometry", "maptests", "gap", "common", "prepare", "placebo", "promise"):
        assert "sealed/" not in open(f"{ROOT}/src/{f}.py").read() and '"sealed"' not in open(f"{ROOT}/src/{f}.py").read()


def test_every_saved_wave_keeps_the_rules():
    """New stations are never neighbours, every station has a valid total, twins are three different stations within reach and inside the calipers."""
    for kind in KINDS:
        for net, T in waves_of(kind):
            _, g, X = networks()[net]; r = saved(kind, net, T); new = r["new"]["st"]; ok = has_total(g, T); L, _ = around(X, r["new"]); opened = g["first"].values
            for q in [r["new"], r["remote"], r["hidden"], *r["tests"].values()]:
                if q:
                    assert ok[q["st"]].all() and ok[q["nbr"]].all() and (opened[q["nbr"]] <= T).all() and not np.isin(q["nbr"], new).any() and not (q["nbr"] == q["st"][:, None]).any()
            assert kind == "placebo" or ((opened[new] > T) & (opened[new] <= T + 3)).all()
            if kind == "new":                                       # no moved gauge: no earlier station within 1 km, none within 5 km that closed within a year (Amendment 1)
                for n in new:
                    d = np.linalg.norm(X - X[n], axis=1); early = opened < opened[n]
                    assert not (early & (d <= 1)).any() and not (early & (d <= 5) & (abs(g["last"].values - opened[n]) <= 1)).any()
            for k in ("remote", "hidden"):
                if r[k]:
                    m = r["matched"]; ix = r[k]["ix"]; far = np.linalg.norm(X[r[k]["st"][ix]] - X[new[m]][:, None], axis=2); d = np.abs(around(X, r[k])[0][ix] - L[m][:, None])
                    assert far.max() <= WITHIN + 1e-6 and d[..., :3].max() <= CAL_D + 1e-6 and d[..., 3].max() <= CAL_S + 1e-6 and all(len(set(v)) == 3 for v in r[k]["st"][ix])
            assert kind == "swap" or np.isfinite(r["tests"]["target weighting"]["w"]).all()


def one_country(job):
    """What the five tests promise against the error found, in 20 worlds of made-up rain, on one country's saved waves."""
    c, waves = job; rows = [(net, saved("new", net, T)) for net, T in waves]; out = []
    for i in range(WORLDS):
        y = {net: field(networks()[net][2], np.random.default_rng([i, networks()[net][0]]), 1.0) for net, _ in waves}
        out += [(i, c, t, *v) for t, v in promised([(r, errors(r, y[net], networks()[net][2])) for net, r in rows]).items()]
    return out


def test_made_up_rain_gives_the_numbers_of_the_pre_registration():
    by = {}
    for net, T in waves_of("new"):
        by.setdefault(net[:2], []).append((net, T))
    with Pool(2) as pool:
        R = pd.DataFrame([r for part in pool.imap_unordered(one_country, sorted(by.items(), key=lambda j: -len(j[1]))) for r in part], columns=["world", "country", "test", "gap", "var", "n", "cells"])
    R = R[(R.n >= least()) & (R.cells >= CELLS)]
    mean = pd.Series({k: conclude(q.gap.values, q["var"].values, 0.99)["mean"] for k, q in R.groupby(["world", "test"])}).groupby(level=1).agg(["mean", "std"])
    got = {t: [100 * np.expm1(mean["mean"][t] - np.log(x)) for x in (1, 1.10, 1.15)] for t in TESTS}
    pd.DataFrame(got, index=["only farther", "10% worse", "15% worse"]).T.round(1).assign(pre_registered=[TABLE[t] for t in TESTS], sd_of_one_world=[round(100 * mean["std"][t], 1) for t in TESTS]).to_csv(f"{ROOT}/results/made_up_rain_real_stations.csv", index_label="test")
    for t in TESTS:
        assert np.abs(np.subtract(got[t], TABLE[t])).max() <= 3, (t, got[t], TABLE[t])
