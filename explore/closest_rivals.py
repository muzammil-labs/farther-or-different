"""EXPLORATORY, 24 December 2026, after a strict reader of draft 13. Two rivals that the comparison of promises had left out, in the eight settings with new stations.
  target weighting, buffered   the errors of nine ways of hiding (each station alone or with its neighbours, 1 to 40 stations in all), weighted so that distance to the nearest
                               station and elevation are spread like those of the places of use. This is the form that Brenning and Suesse (2026) propose. The registered
                               method weights the errors of leave one out only.
  error profile                a rising step function of the same errors over the distance to the nearest station, read at the places of use (Etherington 2020; Brenning 2023)
For the maps from 100 stations both had been worked out in the third and fourth trial (clustered/foretell.py, clustered/warm.py). Each is also divided by its own ratio.
python explore/closest_rivals.py rain | temperature | next      Writes results/closest_rivals_rain.csv, ..._temperature.csv and ..._next.csv"""
import os
import sys
import numpy as np
import pandas as pd
ROOT = os.path.abspath(f"{os.path.dirname(os.path.abspath(__file__))}/.."); WHAT = sys.argv[1] if len(sys.argv) > 1 else sys.exit(__doc__)
sys.path[:0] = [f"{ROOT}/temperature/src", f"{ROOT}/temperature/explore"] if WHAT == "temperature" else [f"{ROOT}/src", f"{ROOT}/explore", f"{ROOT}/design/run_d"]
from maptests import rake
from other_rules import rising
from three_uses import LEAVE, two_way
WAYS = ("target weighting, buffered", "error profile")


def height(w):
    from common import networks
    return networks()[w["net"]][1].elev.values.astype(float)


def nine(w, d, z):
    """Weights on the errors of the nine ways of hiding, for both rivals. d, z: distance to the nearest station and elevation at the places of use (z may be missing)."""
    T = [w["tests"][t] for t in LEAVE if t in w["tests"]]; e, u, x = (np.concatenate([np.asarray(t[k], float) for t in T]) for k in ("e", "u", "d1")); e = np.abs(e); s = np.concatenate([t["st"] for t in T]); cell = np.array([w["cell"][int(k)] for k in s]); h = height(w)[s]
    a = rake([x] + ([h] if z is not None else []), [d] + ([z] if z is not None else [])); _, k, block, size = rising(x, e, d); b = (np.bincount(k, minlength=len(size)) / len(d) / size)[block]; return e, u, cell, dict(zip(WAYS, (a, b)))


def by_use(W, use, name):
    """For every wave: country, the promises of both rivals as they are and divided, and the real errors."""
    for w in W:
        g = use(w, name)
        if g is None:
            continue
        v, m, u = g[:3]; n = w["new"]; f = w["far"] if name == "remote" else np.ones(len(n["e"]), bool); r = w["reach"] if name == "area" else None; d = (w["area"]["d1"][r] if name == "area" else n["d1"][f]).astype(float); z = None if name == "area" else height(w)[n["st"][f]]; e, uh, cell, q = nine(w, d, z); k = v > 0
        for way, s in q.items():
            if np.isfinite(s).all():
                for tag, c in (("", 1.0), (", divided", u / (s @ uh))):
                    yield way + tag, w["net"][:2], (m * s * e * c, cell, s), (m * v * np.abs(n["e"]), n["cell"], v), int(k.sum()), n["cell"][k]


def main():
    rows = []
    if WHAT == "next":
        import next_year as n
        n.here(); W = [w for T in n.ROUNDS["now"] for w in n.state(T, True)]
        def use(w, name):
            f = w["far"] if name == "remote" else np.ones(len(w["new"]["e"]), bool); m = int(f.sum()); return (f / m, m, w["new"]["u"][f].mean()) if m else None
        for name in ("all", "remote"):
            items = {}
            for way, _, a, b, _, _ in by_use(W, use, name):
                items.setdefault(way, []).append((a[0], a[1], b[0], b[1], a[2], b[2]))
            for way, P in items.items():
                g, _, v = two_way(P); h = 1.6448536 * np.sqrt(v); rows.append(dict(use=name, way=way, gap=100 * np.expm1(g), low90=100 * np.expm1(g - h), high90=100 * np.expm1(g + h)))
    else:
        from three_uses import USES, average, by_country, load, use
        W = load()
        for name in USES:
            items = {}
            for way, *x in by_use(W, use, name):
                items.setdefault(way, []).append(tuple(x))
            for way, i in items.items():
                rows.append(dict(use=name, way=way, **average(by_country(i), v="var2")))
    R = pd.DataFrame(rows); R.to_csv(f"{ROOT}/results/closest_rivals_{WHAT}.csv", index=False, float_format="%.5g"); print(R[[c for c in ("use", "way", "countries", "gap", "low", "high", "low90", "high90", "verdict") if c in R]].round(1).to_string(index=False))


if __name__ == "__main__":
    main()
