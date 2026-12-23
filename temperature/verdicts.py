"""The three predictions of design/run_c/PREREGISTRATION-C.md: holds, fails, unclear or no verdict, with the numbers behind each.
  C1  growth        real errors at new places grow with the stated uncertainty to the power 1
  C2  most remote   leave one out is as much too hopeful at the most remote places as the ratio foretells: share of that gap found, 1
  C3  level         corrected by the ratio, leave one out is right for all new places: gap minus foretold gap, 0
All waves are taken together. Each prediction names a value and has a band around it, settled by the rehearsal.
holds: the 90% interval lies inside the band. fails: the estimate lies outside the band and its wide interval excludes the value.
python temperature/verdicts.py      after main.py --open and targets.py --opened. Writes results/c_verdicts.csv"""
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats as st
ROOT = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [ROOT, f"{ROOT}/src", f"{ROOT}/explore"]
from common import networks
from three_uses import load, together
from variograms import growth, new_places, one_slope
from foretold import same, table, together_rule
TEN = np.log(1.1); VALUE, BANDS, WIDE = dict(C1=1, C2=1, C3=0), dict(C1=0.5, C2=0.6, C3=TEN), dict(C1=0.975, C2=0.975, C3=0.95)      # C1 and C2 share a false-alarm rate of 5%
ENOUGH = dict(C1=1000, C2=100, C3=1000)                                              # new stations that a verdict needs
RATIO = {"carries over": "The ratio foretells how errors grow with isolation for a second quantity, on largely the same places", "supported": "Supported, not settled",
         "does not carry over": "The ratio does not carry over to temperature", "no answer": "No answer. The networks are too thin"}
PLACES = {"holds": "New places are as hard to map as old ones. This says nothing for the ratio", "fails": "New places differ from old ones for temperature. The look-alikes show whether their surroundings explain it"}


def cases(slope, remote, everywhere):
    """slope: from variograms.one_slope, with the number of new stations. remote, everywhere: from three_uses.together."""
    f = remote["foretold"]; out = {}
    for name, x, s, n in (("C1", *slope), ("C2", remote["gap"] / f, np.sqrt(remote["var"]) / abs(f), remote["stations"]), ("C3", everywhere["gap"] - everywhere["foretold"], np.sqrt(everywhere["var"]), everywhere["stations"])):
        a, b = (st.norm.ppf((1 + q) / 2) * s for q in (0.9, WIDE[name])); out[name] = dict(value=x, low90=x - a, high90=x + a, low=x - b, high=x + b, stations=int(n))
    out["C2"] |= dict(foretold=f, gap=remote["gap"]); out["C3"] |= dict(foretold=everywhere["foretold"], gap=everywhere["gap"]); return out


def verdict(name, c, band=None):
    band, value = BANDS[name] if band is None else band, VALUE[name]
    if c["stations"] < ENOUGH[name] or name == "C2" and abs(c["foretold"]) < TEN:
        return "no verdict"
    if value - band < c["low90"] and c["high90"] < value + band:
        return "holds"
    return "fails" if abs(c["value"] - value) > band and not c["low"] <= value <= c["high"] else "unclear"


def reading(C1, C2, C3):
    """What section 7 of the pre-registration makes of the three words, for the ratio."""
    if C1 == "fails" or C2 == "fails" and C3 != "fails":
        return "does not carry over"
    if C2 == "fails":                                                                # C2 also moves with the level, so C1 alone decides
        return "supported" if C1 == "holds" else "no answer"
    return ("no answer", "supported", "carries over")[(C1 == "holds") + (C2 == "holds")]


def of_waves(W):
    D = new_places(W); return cases((*one_slope(D), len(D)), together(W, remote=True), together(W))


def main():
    W, F = load(), pd.read_csv(f"{ROOT}/results/c_foretold.csv"); d = same(table(W), F); assert d < 1e-5, f"these are not the foretold gaps that were written down: {d}"
    J = of_waves(W); assert abs(J["C2"]["foretold"] - together_rule(F, "remote")) < 1e-5 and abs(J["C3"]["foretold"] - together_rule(F, "all")) < 1e-5; percent = lambda v: f"{100 * np.expm1(v):+.1f}%"; rows = []
    for name, c in J.items():
        word = verdict(name, c); rows.append(dict(prediction=name, verdict=word, band=BANDS[name], **c)); print(f"{name} {word}: {c['value']:+.3f}, 90% interval {c['low90']:+.3f} to {c['high90']:+.3f}, band {VALUE[name]} +- {BANDS[name]:.3g}; {c['stations']} stations" + (f"; leave one out foretold {percent(c['foretold'])}, found {percent(c['gap'])}" if "gap" in c else ""))
    pd.DataFrame(rows).to_csv(f"{ROOT}/results/c_verdicts.csv", index=False, float_format="%.8g"); words = {r["prediction"]: r["verdict"] for r in rows}
    print(f"About the ratio: {RATIO[reading(**words)]}.\nAbout the level: {PLACES.get(words['C3'], 'No claim')}.")
    print("Without a verdict: the power"); D = new_places(W); ids = {k: g.id.values for k, (_, g, _) in networks().items()}; S = pd.read_csv(f"{ROOT}/../results/seal_list.csv.gz"); known = set(zip(S.year, S.id)); D["rain"] = [(T + 4, ids[n][s]) in known for n, T, s in zip(D.net, D["T"], D.st)]
    for text, q in (("at places also new in the rain study", D[D.rain]), ("at places not new in the rain study", D[~D.rain]), ("outside North America", D[~D.c.isin(["US", "CA", "MX"])])):
        b, s = one_slope(q); print(f"   {text}: {b:.2f} (90% interval {b - 1.645 * s:.2f} to {b + 1.645 * s:.2f}), {len(q)} stations")
    names, rows = growth(D); print("   by country:", ", ".join(f"{c} {b[1]:.2f} +- {1.645 * np.sqrt(v[1]):.2f}" for c, (b, v) in zip(names, rows)))


if __name__ == "__main__":
    main()
