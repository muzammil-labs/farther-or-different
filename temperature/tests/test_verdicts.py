"""Checks verdicts.py on hand-made cases with known outcomes, and on the finished rain study.   python -m pytest temperature/tests"""
import os
import sys
import numpy as np
import pandas as pd
import pytest
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..")); RAIN = os.path.abspath(os.path.join(ROOT, "..")); sys.path[:0] = [ROOT, f"{ROOT}/src", f"{ROOT}/explore"]
from verdicts import TEN, cases, verdict


def study(power=1.0, power_se=0.1, share=1.0, remote_se=0.05, foretold=-0.25, stations=1500, level=0.0, level_se=0.02, new=13000):
    return cases((power, power_se, new), dict(gap=share * foretold, var=remote_se ** 2, foretold=foretold, stations=stations), dict(gap=0.05 + level, var=level_se ** 2, foretold=0.05, stations=new))


words = lambda **kw: {name: verdict(name, c) for name, c in study(**kw).items()}


def test_all_three_hold_when_everything_is_as_foretold():
    assert words() == dict(C1="holds", C2="holds", C3="holds")


@pytest.mark.parametrize("kw, word", [(dict(power=1.2), "holds"), (dict(power=0.0), "fails"), (dict(power=0.45), "fails"), (dict(power=1.6), "fails"), (dict(power=0.8, power_se=0.25), "unclear"), (dict(power=0.45, power_se=0.3), "unclear"), (dict(power=0.75, power_se=0.05), "holds"), (dict(new=999), "no verdict")])
def test_c1_needs_a_power_near_1(kw, word):
    assert words(**kw)["C1"] == word


@pytest.mark.parametrize("kw, word", [(dict(share=0.0), "fails"), (dict(share=0.9), "holds"), (dict(share=0.3), "fails"), (dict(share=0.9, remote_se=0.12), "unclear"), (dict(share=0.3, remote_se=0.2), "unclear"), (dict(share=1.7), "fails"), (dict(foretold=-0.09), "no verdict"), (dict(stations=99), "no verdict")])
def test_c2_can_fail_and_needs_something_to_foretell(kw, word):
    assert words(**kw)["C2"] == word


@pytest.mark.parametrize("kw, word", [(dict(level=0.05), "holds"), (dict(level=-0.15), "fails"), (dict(level=0.12), "fails"), (dict(level=0.05, level_se=0.05), "unclear"), (dict(level=-0.12, level_se=0.08), "unclear")])
def test_c3_compares_with_the_foretold_gap(kw, word):
    assert words(**kw)["C3"] == word


def test_every_case_gets_exactly_one_word_and_a_wider_band_never_hurts():
    rng = np.random.default_rng(1)
    for _ in range(500):
        S = study(power=rng.uniform(-0.5, 2), power_se=rng.uniform(0.01, 0.6), share=rng.uniform(-0.5, 2), remote_se=rng.uniform(0.01, 0.2), level=rng.uniform(-0.3, 0.3), level_se=rng.uniform(0.005, 0.1)); assert {verdict(k, c) for k, c in S.items()} <= {"holds", "fails", "unclear"}
        for k, c in S.items():
            order = [verdict(k, c, b) for b in (0.05, 0.2, 0.5, 1.0, 3.0)]; assert order == sorted(order, key=("fails", "unclear", "holds").index)
    c = dict(value=0.0, low=-0.2, high=0.2, stations=5000); assert verdict("C3", dict(c, low90=-0.0953, high90=0.0953)) == "holds" and verdict("C3", dict(c, low90=-0.0954, high90=0.0)) == "unclear"      # 10% is a factor of 1.1 either way: ln 1.1 = 0.0953


def test_one_slope_finds_the_power_and_ignores_the_level_of_a_country():
    from variograms import one_slope
    rng = np.random.default_rng(3); n = 6000; c = rng.integers(0, 4, n); x = rng.normal(0, 0.4, n); wave = rng.integers(0, 30, n); cell = rng.integers(0, 300, n)
    for power in (0.0, 0.5, 1.0):
        D = pd.DataFrame(dict(c=[f"c{i}" for i in c], wave=[f"w{i}" for i in wave], cell=[f"k{i}" for i in cell], base=2.0, x=x, e=2.0 * np.exp([0.3, -0.2, 0.0, 0.5])[c] * np.exp(power * x) * rng.exponential(1, n))); b, s = one_slope(D); assert abs(b - power) < 3 * s and 0.02 < s < 0.06


@pytest.mark.skipif(not os.path.exists(f"{RAIN}/data/explore/targets.pkl"), reason="needs the rain study's own files")
def test_the_rain_study_gets_what_the_pre_registration_states():
    import on_rain
    J = on_rain.main(); assert {k: verdict(k, c) for k, c in J.items()} == dict(C1="holds", C2="holds", C3="holds")
    assert [round(J["C1"][k], 2) for k in ("value", "low90", "high90")] == [1.03, 0.95, 1.11] and [round(J["C2"][k], 2) for k in ("value", "low90", "high90")] == [0.99, 0.76, 1.23] and [round(100 * np.expm1(J["C3"][k]), 1) for k in ("value", "low90", "high90")] == [-1.2, -3.7, 1.3]
    assert round(100 * np.expm1(J["C2"]["foretold"]), 1) == -31.4 and round(100 * np.expm1(J["C2"]["gap"]), 1) == -31.3


WORDS = ("holds", "fails", "unclear", "no verdict")


def test_every_outcome_has_one_reading_and_it_is_the_one_in_the_rules():
    from verdicts import PLACES, RATIO, reading
    text = open(f"{ROOT}/../design/run_c/PREREGISTRATION-C.md").read(); assert all(v in text for v in (*RATIO.values(), *PLACES.values()))
    for a in WORDS[:3]:
        for b in WORDS:
            for c in WORDS[:3]:
                r = {"C1 and C2 hold": a == b == "holds", "C1 fails, or C2 fails while C3 does not": a == "fails" or b == "fails" and c != "fails", "one holds": (a == "holds") != (b == "holds") and "fails" not in (a, b) or a == "holds" and b == c == "fails"}
                assert sum(r.values()) <= 1 and reading(a, b, c) == ("carries over" if r["C1 and C2 hold"] else "does not carry over" if r["C1 fails, or C2 fails while C3 does not"] else "supported" if r["one holds"] else "no answer"), (a, b, c)


def test_the_unread_years_of_rain_are_read_by_the_same_rule():
    from verdicts import reading
    s = open(f"{ROOT}/../design/run_d/next_year.py").read(); s = s[s.index("def reading("):]; space = {}; exec(s[:s.index("\n\n\n")], space)
    like = {"carries over": "it foretells", "supported": "supported", "does not carry over": "it fitted the years", "no answer": "no answer"}; assert all(space["reading"](a, b, c).startswith(like[reading(a, b, c)]) for a in WORDS for b in WORDS for c in WORDS)
