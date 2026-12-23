"""Stage 1. Yearly mean temperatures from the GHCN-Daily yearly files, read as a stream and never saved.
Means of stations that opened 1 to 3 years before a file's year go straight to data/sealed/. In the open are only the number of their complete
months and, for old stations, their means.   python temperature/src/totals.py"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import time
from multiprocessing import Pool
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geometry import WAVES, load_networks

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
URL = "https://noaa-ghcn-pds.s3.amazonaws.com/csv.gz/by_year"
DAYS, MONTHS = 25, 12                              # days a month needs, complete months a year needs
LISTS = {"ghcnd-inventory.txt": "6d5df5bb5c4f204591afa00e528df531f914fc48dff797c5540259c62801143c", "ghcnd-stations.txt": "c0269123866a93632092b211a78aa8263a48ebcf8636e361b80351d1b6822056"}      # 11 December 2026
KEEP = r"""
BEGIN { FS = ","; split("0 31 59 90 120 151 181 212 243 273 304 334", before, " "); el["TMAX"] = 0; el["TMIN"] = 1 }
FNR == NR { split($0, a, " "); ix[a[1]] = a[2]; next }
$3 in el {
  rows++
  if (!($1 in ix)) { unlisted++; next }
  if ($7 == "S" || $7 == "2" || ($7 == "W" && substr($1, 1, 2) != "US")) { source++; next }
  if ($4 + 0 == -9999 || ($6 != "" && $6 != "S")) { failed++; next }
  m = substr($2, 5, 2) + 0; y = substr($2, 1, 4) + 0; leap = (y % 4 == 0 && (y % 100 || y % 400 == 0))
  print ix[$1], before[m] + substr($2, 7, 2) - 1 + (leap && m > 2), el[$3], $4
}
END { printf "%d %d %d %d", rows, unlisted, source, failed > COUNTS }
"""


def days_in(year):
    return 366 if year % 4 == 0 and (year % 100 or year % 400 == 0) else 365


def group_of(first, year):
    """old: opened by T = year - 4.  new: opened in T+1..T+3, sealed.  other: opened this year or later, not used."""
    return np.where(first <= year - 4, "old", np.where(first <= year - 1, "new", "other"))


def average(rows, n, year):
    """Complete months and mean temperature (degrees Celsius) of every station. rows: chunks of station, day, element (0 highest, 1 lowest),
    tenths of a degree. A day counts with both readings, a month with 25 such days, a year with 12 such months."""
    N, none = days_in(year), -32768; t = np.full((2, n, N), none, np.int16); seen = 0
    for c in rows:
        s, d, e, v = (c[k].to_numpy() for k in "sdev"); t[e, s, d] = v; seen += len(c)                              # a repeated day: the last row counts
    both = (t != none).all(0); day = np.where(both, t.sum(0, dtype=np.int32), 0); start = np.r_[0, np.cumsum([31, 28 + (N == 366), 31, 30, 31, 30, 31, 31, 30, 31, 30])]
    days, total = np.add.reduceat(both, start, axis=1, dtype=np.int32), np.add.reduceat(day, start, axis=1); full = days >= DAYS; months = full.sum(1)
    mean = np.where(full, total / np.maximum(days, 1) / 20, 0).sum(1) / 12; return months, np.where(months >= MONTHS, mean, np.nan), dict(kept=seen, repeated=int(seen - (t != none).sum()), days_with_one_reading=int((t != none).sum() - 2 * both.sum()))


def one_year(job):
    year, base, out, ids, first = job; done = f"{out}/done/{year}.json"
    if os.path.exists(done):
        return json.load(open(done))
    for attempt in range(4):
        with tempfile.TemporaryDirectory() as t:
            open(f"{t}/keep.awk", "w").write(KEEP); open(f"{t}/ids", "w").write("".join(f"{s} {i}\n" for i, s in enumerate(ids)))
            p = subprocess.Popen(["bash", "-c", f"set -o pipefail; curl -sS --fail -D {t}/head {base}/{year}.csv.gz | tee >(sha256sum > {t}/sha) >(wc -c > {t}/bytes) | zcat | mawk -v COUNTS={t}/counts -f {t}/keep.awk {t}/ids -"], stdout=subprocess.PIPE)
            try:
                months, mean, note = average(pd.read_csv(p.stdout, sep=" ", header=None, names=list("sdev"), dtype=np.int32, chunksize=4_000_000), len(ids), year); ok = p.wait() == 0
            except (pd.errors.ParserError, pd.errors.EmptyDataError):
                p.kill(); p.wait(); ok = False
            for _ in range(50):                                                 # the two side processes may end a moment later
                if ok and not (os.path.getsize(f"{t}/sha") and os.path.getsize(f"{t}/bytes")):
                    time.sleep(0.1)
            if ok:
                head = {k.lower(): v.strip() for k, v in (r.split(":", 1) for r in open(f"{t}/head") if ":" in r)}; size = int(open(f"{t}/bytes").read())
                if int(head["content-length"]) == size:
                    note = dict(year=year, bytes=size, last_modified=head.get("last-modified", ""), sha256=open(f"{t}/sha").read().split()[0],
                                **dict(zip(("rows", "not_in_list", "source_dropped", "failed_dropped"), map(int, open(f"{t}/counts").read().split()))), **note); break
        time.sleep(5 * (attempt + 1))
    else:
        raise RuntimeError(f"{year}: the file could not be read in full")
    g = group_of(first, year); full = months >= MONTHS
    pd.DataFrame({"id": ids, "mean": mean})[(g == "new") & full].to_csv(f"{out}/sealed/{year}.csv", index=False)
    pd.DataFrame({"id": ids, "group": g, "months": months, "mean": np.where(g == "old", mean, np.nan)})[months > 0].to_csv(f"{out}/totals/{year}.csv", index=False)      # means of old stations only
    note |= {f"{k}_{w}": int(((g == k) & u).sum()) for k in ("old", "new") for w, u in (("any", months > 0), ("full", full))}
    json.dump(note, open(done, "w")); return note


def our_lists(folder):
    """The station lists of 11 December 2026 decide which stations count, and no later ones."""
    for f, code in LISTS.items():
        assert hashlib.sha256(open(f"{folder}/{f}", "rb").read()).hexdigest() == code, f"{f} is not the list of 11 December 2026"


def arguments(words=None):
    """Folders are those of the temperature study, wherever this is started."""
    ap = argparse.ArgumentParser(); ap.add_argument("--base", default=URL); ap.add_argument("--meta", default=f"{ROOT}/../data_meta"); ap.add_argument("--data", default=f"{ROOT}/data"); ap.add_argument("--results", default=f"{ROOT}/results"); return ap.parse_args(words)


def main():
    a = arguments(); t0 = time.time(); years = [T + 4 for T in WAVES]
    if a.base == URL:                              # tests bring their own lists and files
        our_lists(a.meta)
    for d in ("totals", "sealed", "done"):
        os.makedirs(f"{a.data}/{d}", exist_ok=True)
    os.makedirs(a.results, exist_ok=True); inv = pd.concat(load_networks(a.meta).values()); ids, first = inv.id.values, inv["first"].values
    seal = pd.concat([pd.DataFrame({"year": y, "id": ids[group_of(first, y) == "new"]}) for y in years]); seal.to_csv(f"{a.results}/seal_list.csv.gz", index=False)
    print(f"{len(ids)} stations; {len(seal)} station-years go to the sealed file, listed before the first download", flush=True)
    with Pool(2) as pool:
        R = pd.DataFrame(pool.imap(one_year, [(y, a.base, a.data, ids, first) for y in years]))
    R.to_csv(f"{a.results}/sources.csv", index=False); files = [f"{a.data}/{d}/{y}.csv" for d in ("sealed", "totals") for y in years]
    open(f"{a.results}/checksums.txt", "w").writelines(f"{hashlib.sha256(open(f, 'rb').read()).hexdigest()}  {os.path.relpath(f, ROOT)}\n" for f in files)      # as opened.ready() reads them
    for f in files[:len(years)]:
        os.chmod(f, 0o444)
    os.chmod(f"{a.data}/sealed", 0o555); R["years"] = pd.cut(R.year, [0, 1929, 1959, 1989, 2099], labels=["1900-1929", "1930-1959", "1960-1989", "1990-2023"])
    G = R.groupby("years", observed=True)[["old_any", "old_full", "new_any", "new_full"]].sum(); G.loc["all"] = G.sum(); G["old_share"] = (100 * G.old_full / G.old_any).round(1); G["new_share"] = (100 * G.new_full / G.new_any).round(1)
    print(G.to_string()); s = R[["rows", "not_in_list", "source_dropped", "failed_dropped", "kept", "repeated", "days_with_one_reading"]].sum()
    print(f"{R.bytes.sum() / 1e9:.2f} GB, {s.rows / 1e6:.0f} million readings. Dropped: source {100 * s.source_dropped / s.rows:.1f}%, failed a check {100 * s.failed_dropped / s.rows:.2f}%, not in the list {s.not_in_list}")
    print(f"repeated readings {s.repeated}; days with only one of the two readings {s.days_with_one_reading}; {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
