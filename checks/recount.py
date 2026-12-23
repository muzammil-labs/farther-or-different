"""An independent recount of stage 1. Rebuilds days and totals of random station-years from the per-station files, with plain Python
instead of mawk and arrays. Only stations open since before 1897 are used: they are never new, so nothing sealed is read.
Prints how many agree, never an amount.   python checks/recount.py"""
import csv
import datetime as dt
import gzip
import io
import os
import urllib.request
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); URL = "https://noaa-ghcn-pds.s3.amazonaws.com/csv.gz/by_station"
KEEP = {"main": {"", "S"}, "spatial": {""}, "long": {"", "S", "G", "O"}}


def recount(station, year):
    with urllib.request.urlopen(f"{URL}/{station}.csv.gz", timeout=120) as f:
        text = io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(f.read())), "ascii")
    day = {"PRCP": {}, "MDPR": {}, "DAPR": {}}
    for r in csv.reader(text):
        if r[1][:4] == str(year) and r[2] in day:
            _, d, el, v, m, q, s = r[:7]
            if s in "S2" and s or (s == "W" and station[:2] != "US") or (m and m in "PHI") or int(v) < 0:
                continue
            day[el][dt.date(int(d[:4]), int(d[4:6]), int(d[6:]))] = (int(v), q)
    out = {}
    for rule, ok in KEEP.items():
        rain = {d: v for d, (v, q) in day["PRCP"].items() if q in ok}; days, total, last = len(rain), sum(rain.values()), None
        for d in sorted(day["MDPR"]):
            if d in day["DAPR"] and day["MDPR"][d][1] in ok and day["DAPR"][d][1] in ok and day["DAPR"][d][0] >= 1:
                n = day["DAPR"][d][0]; period = {d - dt.timedelta(i) for i in range(n)}
                if not period & set(rain) and not (last and last in period):
                    days += n; total += day["MDPR"][d][0]
                last = d
        out[rule] = (days, total)
    return out


def main():
    first = pd.read_fwf(f"{ROOT}/data_meta/ghcnd-inventory.txt", colspecs=[(0, 11), (31, 35), (36, 40)], names=["id", "el", "first"], keep_default_na=False)
    old = set(first.id[(first.el == "PRCP") & (first["first"].astype(int) <= 1896)]); pick = []
    for y in range(1900, 2024, 3):
        o = pd.read_csv(f"{ROOT}/data/totals/{y}.csv"); pick.append(o[o.id.isin(old) & (o.days_main > 0)].assign(year=y))
    P = pd.concat(pick); P["c"] = P.id.str[:2]; multi = P[P.c.isin(["AS", "US", "SF", "CA"])]
    S = pd.concat([P.sample(frac=1, random_state=1).groupby("c").head(4), multi.sample(24, random_state=2)]).drop_duplicates(["id", "year"])
    with ThreadPoolExecutor(8) as pool:
        got = list(pool.map(lambda r: recount(r.id, r.year), S.itertuples()))
    same = [all((getattr(r, f"days_{k}"), getattr(r, f"rain_{k}")) == g[k] for k in KEEP) for r, g in zip(S.itertuples(), got)]
    print(f"{sum(same)} of {len(S)} station-years agree exactly under all three rules, in {S.c.nunique()} countries, {S.year.min()} to {S.year.max()}")
    for r, g, ok in zip(S.itertuples(), got, same):
        if not ok:
            print(f"  differs: {r.id} {r.year}: days {[getattr(r, f'days_{k}') for k in KEEP]} against {[g[k][0] for k in KEEP]}, totals equal {[getattr(r, f'rain_{k}') == g[k][1] for k in KEEP]}")


if __name__ == "__main__":
    main()
