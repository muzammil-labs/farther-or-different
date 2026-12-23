"""The six predictions of PREREGISTRATION-C.md, applied to the finished rain study: what would they have said there? Reads results/ and
data/explore/targets.pkl. Prints only.      python design/run_c/verdicts_on_rain.py"""
import os
import sys
import numpy as np
import pandas as pd
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."); sys.path[:0] = [f"{ROOT}/src", f"{ROOT}/explore"]
from three_uses import average, load
from variograms import new_stations
from gap import LEVEL_PAIRS
MARGIN = np.log(1.1); FIVE, TWO = ("leave 1 out", "leave 3 out", "200 km blocks", "distance matching", "target weighting"), ("all", "area")
ln, read = lambda percent: np.log1p(percent / 100), lambda name: pd.read_csv(f"{ROOT}/results/{name}.csv")


def verdict(cases, margin=MARGIN):
    """holds: every 90% interval lies inside the margin. fails: some gap is larger than the margin and its wide interval excludes zero."""
    if any(c["countries"] < 6 for c in cases):
        return "no verdict"
    if all(max(abs(ln(c["low90"])), abs(ln(c["high90"]))) < margin for c in cases):
        return "holds"
    return "fails" if any(abs(ln(c["gap"])) > margin and not c["low"] <= 0 <= c["high"] for c in cases) else "unclear"


def main():
    U = read("exploratory_uses_by_country"); one = lambda use, test: U[(U.use == use) & (U.setting == test)]; say = lambda name, word, cases: print(name, word + ";", "; ".join(f"{c['gap']:+.1f} ({c['low90']:+.1f} to {c['high90']:+.1f})" for c in cases))
    c = [average(one(u, t).assign(gap=lambda q: q.gap - q.rule), level=0.995, v="var2") for u in TWO for t in FIVE]; say("C1", verdict(c), c)
    p = new_stations(load()); level = max(abs(ln(p["level_low"])), abs(ln(p["level_high"]))) < MARGIN
    fails = not p["power_low"] <= 1 <= p["power_high"] or abs(ln(p["level"])) > MARGIN and not p["level_low"] <= 0 <= p["level_high"]
    print("C2", "holds" if 0.7 < p["power_low"] <= 1 <= p["power_high"] < 1.3 and level else "fails" if fails else "unclear", {k: round(float(v), 2) for k, v in p.items()})
    c = [average(one(u, t), level=0.99, v="var2") for u, t in (("all", "leave 1 out"), ("all", "distance matching"), ("all", "target weighting"), ("area", "leave 1 out"))]; say("C3", verdict(c), c)
    P = read("main_by_country"); c = [average(q, level=LEVEL_PAIRS, v="var") for _, q in P[P.part == "look-alikes"].groupby("name")]; say("C4", verdict(c), c)
    E = read("exploratory_uses_error_bars"); s = E[(E.test == "leave one out, corrected") & E.use.isin(TWO)].inside; print("C5", "holds" if s.between(85, 95).all() else "fails" if (s < 80).any() else "unclear", [round(v, 1) for v in s])
    K = read("exploratory_rules"); c = K[(K.rule == "ratio, 30 nearest") & K.use.isin(TWO)].to_dict("records"); say("C6", verdict(c), c)


if __name__ == "__main__":
    main()
