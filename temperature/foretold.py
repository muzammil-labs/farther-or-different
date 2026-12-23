"""Writes down, before the opening, how far each test should be off if the ratio is right, and what the combined way promises.
For every wave, use of the map and test: the mean stated uncertainty at the hidden stations (with the weights of the test) and at the places of
use, the foretold gap ln(first / second), and the promise of the test. The row "combined" is the mean promise of the combined way: errors of the
30 nearest hidden stations, each divided by the uncertainty there, times the uncertainty at the place.
python temperature/foretold.py           before the opening (after targets.py): results/c_foretold.csv and its checksum
python temperature/foretold.py --check   after it (after targets.py --opened): the same numbers must come out again"""
import hashlib
import os
import sys
import numpy as np
import pandas as pd
ROOT = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [ROOT, f"{ROOT}/src", f"{ROOT}/explore"]
from three_uses import AIMED, BLOCKS, LEAVE, USES, load, use
from other_rules import rules
FIVE, KEYS = ("leave 1 out", "leave 3 out", "200 km blocks", "distance matching", "target weighting"), ["net", "T", "use", "test"]


def table(W):
    rows = []
    for w in W:
        n, a, r = w["new"], w["area"], w["reach"]
        for name in USES:
            g = use(w, name)
            if g is None:
                continue
            m, u, f = g[1], g[2], w["far"] if name == "remote" else np.ones(len(n["st"]), bool); key = dict(country=w["net"][:2], net=w["net"], T=w["T"], use=name, new_stations=m, places=u)
            for t in LEAVE + BLOCKS + AIMED:
                q = w["aim"].get(name, {}).get(t) if t in AIMED else w["tests"].get(t)
                if q is not None and len(q["e"]) and np.isfinite(q["w"]).all():
                    h = q["w"] @ q["u"]; rows.append(dict(key, test=t, hidden=h, foretold=np.log(h / u), promised=q["w"] @ q["e"]))
            to = (w["places"][1][r], a["d1"][r].astype(float), a["u"][r].astype(float)) if name == "area" else (w["places"][0][f], n["d1"][f].astype(float), n["u"][f].astype(float)); k = len(to[1])
            rows.append(dict(key, test="combined", promised=rules(w, to, np.full(k, 1 / k))["ratio, 30 nearest"][1].sum()))
    return pd.DataFrame(rows)[["country", *KEYS, "new_stations", "hidden", "places", "foretold", "promised"]]


def same(new, saved):
    """Largest relative difference to the saved table. Fails if rows are missing or added."""
    a, b = (q.set_index(KEYS)[["new_stations", "hidden", "places", "promised"]].sort_index() for q in (new, saved)); assert a.index.equals(b.index), "not the rows that were written down"
    assert (a.isna() == b.isna()).all().all(); return float(np.nanmax(np.abs(a / b - 1).values))


def country_rule(F):
    """Foretold gap for each country, use and test, waves weighted by their new stations, as three_uses.py averages it."""
    F = F[F.test != "combined"]; return F.assign(x=F.foretold * F.new_stations).groupby(["country", "use", "test"])[["x", "new_stations"]].sum().pipe(lambda q: q.x / q.new_stations)


def together_rule(F, use):
    """Foretold gap of leave one out for one use, all waves together, as together() in three_uses.py defines it."""
    q = F[(F.use == use) & (F.test == "leave 1 out")]; return np.log((q.new_stations * q.promised).sum() / (q.new_stations * q.promised * q.places / q.hidden).sum())


def main():
    path = f"{ROOT}/results/c_foretold.csv"
    if "--check" in sys.argv[1:]:
        d = same(table(load()), pd.read_csv(path)); assert d < 1e-5, d; print(f"the saved foretold gaps and promises come out again (largest difference {d:.0e})"); return
    F = table(load(file="before")); F.to_csv(path, index=False, float_format="%.8g"); code = hashlib.sha256(open(path, "rb").read()).hexdigest(); open(f"{ROOT}/results/c_foretold.sha256", "w").write(f"{code}  results/c_foretold.csv\n")
    C = country_rule(F).unstack("use"); print("Foretold gap in percent, plain mean over countries (lowest and highest country)")
    print(C.groupby("test").agg(lambda q: f"{100 * np.expm1(q.mean()):+.0f} ({100 * np.expm1(q.min()):+.0f} to {100 * np.expm1(q.max()):+.0f})").loc[list(FIVE), list(USES)].to_string()); print(f"All waves together, leave one out: {100 * np.expm1(together_rule(F, 'all')):+.0f}% at all new places, {100 * np.expm1(together_rule(F, 'remote')):+.0f}% at the most remote ones; {F.groupby(['net', 'T']).ngroups} waves; c_foretold.csv {code}")


if __name__ == "__main__":
    main()
