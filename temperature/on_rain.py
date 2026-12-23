"""The three predictions applied to the finished rain study: what would they have said there? Reads data/explore/targets.pkl and the results of the
rain study and changes nothing.   python temperature/on_rain.py"""
import os
import sys
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__)); RAIN = os.path.abspath(f"{ROOT}/.."); sys.path[:0] = [ROOT, f"{ROOT}/src", f"{ROOT}/explore"]
import three_uses
from verdicts import BANDS, VALUE, of_waves, verdict


def main():
    own = three_uses.ROOT, three_uses.out; three_uses.ROOT, three_uses.out = RAIN, f"{RAIN}/results"                 # the same functions, on the files of the rain study
    try:
        return of_waves(three_uses.load())
    finally:
        three_uses.ROOT, three_uses.out = own


if __name__ == "__main__":
    for name, c in main().items():
        print(f"{name} {verdict(name, c)}: {c['value']:+.3f} ({c['low90']:+.3f} to {c['high90']:+.3f}), band {VALUE[name]} +- {BANDS[name]:.3g}, {c['stations']} stations" + (f"; leave one out foretold {100 * np.expm1(c['foretold']):+.1f}%, found {100 * np.expm1(c['gap']):+.1f}%" if "gap" in c else ""))
