"""The shared benchmark: it gives the errors of the study, never shows the new rain to a method, and scores a true promise as right."""
import os
import sys
import numpy as np
import pandas as pd
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore", f"{ROOT}/benchmark"]
import score as S

SOME = ["IN", "SW"]


def test_same_errors_as_the_study():
    B = pd.read_csv(f"{ROOT}/results/main_by_wave.csv").set_index(["net", "T"]); n = 0
    for old, new, truth in S.waves(SOME):
        r = B.loc[(old.attrs["network"], old.attrs["open_by"])]; n += 1
        assert "rain" not in new and len(new) == r.new_stations and abs(np.abs(S.kriging(old, new) - truth).mean() / r.real - 1) < 1e-3
    assert n == len(B[B.country.isin(SOME)])


def test_leaving_out_is_the_same_as_a_fold_of_one():
    old, new, truth = next(S.waves(["SW"])); few = old.iloc[:60].reset_index(drop=True); few.attrs = old.attrs
    assert np.allclose(np.sort(S.left_out(few, 1)), np.sort(S.folds(few, np.arange(len(few)), S.kriging)), atol=1e-5)


def test_a_promise_twice_too_high(monkeypatch):
    monkeypatch.setattr("three_uses.conclude", lambda y, v, level: dict(countries=max(len(y), 3), mean=np.mean(y), low=np.mean(y) - 0.01, high=np.mean(y) + 0.01, spread=0.0, verdict="different", direction=int(np.sign(np.mean(y)))))
    errors = iter([np.abs(S.kriging(o, n) - t).mean() for o, n, t in S.waves(SOME)]); r = S.score(lambda old, new, predict: 2 * next(errors), countries=SOME)
    assert abs(r.gap - 100) < 1e-6 and r.verdict == "too gloomy"


def test_predictors_and_forest():
    old, new, truth = next(S.waves(["SW"], predictors=True)); assert new.shape[1] == 27 and list(new) == [c for c in old if c != "rain"] and not old.isna().any().any() and not new.isna().any().any()
    e = np.abs(S.forest(old, new) - truth).mean(); plain = np.abs(old.rain.mean() - truth).mean(); assert old.attrs["open_by"] >= 1956 and e < plain
