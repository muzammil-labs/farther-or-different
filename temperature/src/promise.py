"""Stage 5. Writes down the error that each test promises at the new places, before anyone looks at the real one.   python temperature/src/promise.py"""
import hashlib
import os
import sys
import time
from multiprocessing import Pool
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ROOT, wave_errors, waves_of
from maptests import TESTS


def main():
    t0 = time.time(); rows = []; path = f"{ROOT}/results/promises.csv"
    with Pool(2) as pool:
        for net, T, r, e in pool.imap(wave_errors, [("new", n, T) for n, T in waves_of("new")]):
            for t in TESTS:
                x, w = e["tests"][t], r["tests"][t]["w"]; rows.append((net[:2], net, T, len(e["new"]), t, len(x), w @ x if len(x) else np.nan))
    P = pd.DataFrame(rows, columns=["country", "net", "T", "new_stations", "test", "test_stations", "promised"]); P.to_csv(path, index=False, float_format="%.6g")
    code = hashlib.sha256(open(path, "rb").read()).hexdigest(); open(f"{ROOT}/results/promises.sha256", "w").write(f"{code}  results/promises.csv\n")
    C = pd.read_csv(f"{ROOT}/results/countries_new.csv", index_col="country"); P = P[P.country.isin(C.index[C.tests]) & P.promised.notna()]
    A = P.assign(x=P.promised * P.new_stations).groupby(["test", "country"])[["x", "new_stations"]].sum(); A = (A.x / A.new_stations).unstack(0)[list(TESTS)]
    D = np.log(A.div(A["leave one out"], axis=0)); A.to_csv(f"{ROOT}/results/promises_by_country.csv", float_format="%.5g")
    print(f"{len(A)} countries. Promise compared with leave one out, average over countries (lowest and highest country):")
    for t in TESTS[1:]:
        print(f"  {t}: {100 * np.expm1(D[t].mean()):+.1f}% ({100 * np.expm1(D[t].min()):+.0f} {D[t].idxmin()}, {100 * np.expm1(D[t].max()):+.0f} {D[t].idxmax()})")
    print(f"promises.csv {code}; {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
