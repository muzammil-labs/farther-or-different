"""Stage 1. Yearly rain totals from the GHCN-Daily yearly files, read as a stream and never saved.
Totals of stations that opened 1 to 3 years before a file's year go straight to data/sealed/. Only their days covered, and
whether they had any rain, are kept in the open.   python src/totals.py"""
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

URL = "https://noaa-ghcn-pds.s3.amazonaws.com/csv.gz/by_year"
RULES = {"main": 1, "spatial": 0, "long": 2}       # worst quality class kept: 0 no flag, 1 failed only the spatial check, 2 failed only a check that needs a long record (G, O)
KEEP = r"""
BEGIN { FS = ","; split("0 31 59 90 120 151 181 212 243 273 304 334", before, " "); el["PRCP"] = 1; el["MDPR"] = 2; el["DAPR"] = 3 }
FNR == NR { split($0, a, " "); ix[a[1]] = a[2]; next }
$3 in el {
  rows++
  if (!($1 in ix)) { unlisted++; next }
  if ($7 == "S" || $7 == "2" || ($7 == "W" && substr($1, 1, 2) != "US")) { source++; next }
  if ($5 == "P" || $5 == "H" || $5 == "I") { unread++; next }
  q = $6 == "" ? 0 : $6 == "S" ? 1 : ($6 == "G" || $6 == "O") ? 2 : 3
  if (q == 3 || $4 + 0 < 0) { failed++; next }
  m = substr($2, 5, 2) + 0; y = substr($2, 1, 4) + 0; leap = (y % 4 == 0 && (y % 100 || y % 400 == 0))
  print ix[$1], before[m] + substr($2, 7, 2) - 1 + (leap && m > 2), el[$3], $4, q
}
END { printf "%d %d %d %d %d", rows, unlisted, source, unread, failed > COUNTS }
"""


def days_in(year):
    return 366 if year % 4 == 0 and (year % 100 or year % 400 == 0) else 365


def group_of(first, year):
    """old: opened by T = year - 4.  new: opened in T+1..T+3, sealed.  other: opened this year or later, not used."""
    return np.where(first <= year - 4, "old", np.where(first <= year - 1, "new", "other"))


def add_up(rows, n, year):
    """Days covered and rain (tenths of a millimetre) of every station under each rule. rows: chunks of station, day, element, value, class."""
    N = days_in(year); rain = np.zeros((n, N), np.int32); kind = np.full((n, N), 9, np.int8); multi, seen, twice = {2: [], 3: []}, 0, 0
    for c in rows:
        s, d, e, v, q = (c[k].to_numpy() for k in "sdevq"); day = e == 1
        twice += int((kind[s[day], d[day]] != 9).sum()); rain[s[day], d[day]] = v[day]; kind[s[day], d[day]] = q[day]; seen += len(c)
        for k in multi:
            multi[k].append(c[e == k])
    M, L = (pd.concat(multi[k]).drop_duplicates(["s", "d"]) for k in (2, 3)); M = M.merge(L[["s", "d", "v", "q"]], on=["s", "d"], suffixes=("", "_len"))
    M = M[M.v_len >= 1].sort_values(["s", "d"]); out, dropped = {}, {}
    for name, worst in RULES.items():
        have = kind <= worst; m = M[(M.q <= worst) & (M.q_len <= worst)]; s, d, k = m.s.values, m.d.values, m.v_len.values
        upto = np.c_[np.zeros(n, int), have.cumsum(1)]; clash = upto[s, d + 1] - upto[s, np.maximum(d - k + 1, 0)] > 0        # a daily amount inside the period
        clash[1:] |= (s[1:] == s[:-1]) & (d[:-1] > d[1:] - k[1:])                                                           # or another multi-day total
        dropped[name] = (int(clash.sum()), len(m)); s, k, v = s[~clash], k[~clash], m.v.values[~clash]                      # rain is never counted twice
        out[name] = (have.sum(1) + np.bincount(s, k, n).astype(int), np.where(have, rain, 0).sum(1, dtype=np.int64) + np.bincount(s, v, n).astype(np.int64))
    return out, dict(kept=seen, repeated=twice, multi=dropped["main"][1], multi_overlap=dropped["main"][0])


def one_year(job):
    year, base, out, ids, first = job; done = f"{out}/done/{year}.json"
    if os.path.exists(done):
        return json.load(open(done))
    for attempt in range(4):
        with tempfile.TemporaryDirectory() as t:
            open(f"{t}/keep.awk", "w").write(KEEP); open(f"{t}/ids", "w").write("".join(f"{s} {i}\n" for i, s in enumerate(ids)))
            p = subprocess.Popen(["bash", "-c", f"set -o pipefail; curl -sS --fail -D {t}/head {base}/{year}.csv.gz | tee >(sha256sum > {t}/sha) >(wc -c > {t}/bytes) | zcat | mawk -v COUNTS={t}/counts -f {t}/keep.awk {t}/ids -"], stdout=subprocess.PIPE)
            try:
                total, note = add_up(pd.read_csv(p.stdout, sep=" ", header=None, names=list("sdevq"), dtype=np.int32, chunksize=4_000_000), len(ids), year); ok = p.wait() == 0
            except (pd.errors.ParserError, pd.errors.EmptyDataError):
                p.kill(); p.wait(); ok = False
            for _ in range(50):                                                 # the two side processes may end a moment later
                if ok and not (os.path.getsize(f"{t}/sha") and os.path.getsize(f"{t}/bytes")):
                    time.sleep(0.1)
            if ok:
                head = {k.lower(): v.strip() for k, v in (r.split(":", 1) for r in open(f"{t}/head") if ":" in r)}; size = int(open(f"{t}/bytes").read())
                if int(head["content-length"]) == size:
                    note = dict(year=year, bytes=size, last_modified=head.get("last-modified", ""), sha256=open(f"{t}/sha").read().split()[0],
                                **dict(zip(("rain_rows", "not_in_list", "source_dropped", "unread_dropped", "failed_dropped"), map(int, open(f"{t}/counts").read().split()))), **note); break
        time.sleep(5 * (attempt + 1))
    else:
        raise RuntimeError(f"{year}: the file could not be read in full")
    g = group_of(first, year); use = np.max([total[r][0] for r in RULES], axis=0) > 0
    S = pd.DataFrame({"id": ids, **{f"rain_{r}": total[r][1] for r in RULES}})[(g == "new") & use]; S.to_csv(f"{out}/sealed/{year}.csv", index=False)
    O = pd.DataFrame({"id": ids, "group": g, **{f"days_{r}": total[r][0] for r in RULES}, **{f"wet_{r}": (total[r][1] > 0).astype(int) for r in RULES}})
    for r in RULES:
        O[f"rain_{r}"] = pd.Series(total[r][1], dtype="Int64").where(g == "old")                                             # amounts of old stations only
    O[use].to_csv(f"{out}/totals/{year}.csv", index=False)
    full = use & (total["main"][0] >= 350) & (total["main"][1] > 0)
    note |= {f"{k}_{w}": int(((g == k) & u).sum()) for k in ("old", "new") for w, u in (("any", use), ("full", full))}
    json.dump(note, open(done, "w")); return note


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--base", default=URL); ap.add_argument("--meta", default="data_meta"); ap.add_argument("--data", default="data"); ap.add_argument("--results", default="results")
    a = ap.parse_args(); t0 = time.time(); years = [T + 4 for T in WAVES]
    for d in ("totals", "sealed", "done"):
        os.makedirs(f"{a.data}/{d}", exist_ok=True)
    os.makedirs(a.results, exist_ok=True); inv = pd.concat(load_networks(a.meta).values()); ids, first = inv.id.values, inv["first"].values
    seal = pd.concat([pd.DataFrame({"year": y, "id": ids[group_of(first, y) == "new"]}) for y in years]); seal.to_csv(f"{a.results}/seal_list.csv.gz", index=False)
    print(f"{len(ids)} stations; {len(seal)} station-years go to the sealed file, listed before the first download", flush=True)
    with Pool(2) as pool:
        R = pd.DataFrame(pool.imap(one_year, [(y, a.base, a.data, ids, first) for y in years]))
    R.to_csv(f"{a.results}/sources.csv", index=False); files = [f"{a.data}/{d}/{y}.csv" for d in ("sealed", "totals") for y in years]
    open(f"{a.results}/checksums.txt", "w").writelines(f"{hashlib.sha256(open(f, 'rb').read()).hexdigest()}  {f}\n" for f in files)
    for f in files[:len(years)]:
        os.chmod(f, 0o444)
    os.chmod(f"{a.data}/sealed", 0o555); R["years"] = pd.cut(R.year, [0, 1929, 1959, 1989, 2099], labels=["1900-1929", "1930-1959", "1960-1989", "1990-2023"])
    G = R.groupby("years", observed=True)[["old_any", "old_full", "new_any", "new_full"]].sum(); G.loc["all"] = G.sum(); G["old_share"] = (100 * G.old_full / G.old_any).round(1); G["new_share"] = (100 * G.new_full / G.new_any).round(1)
    print(G.to_string()); s = R[["rain_rows", "not_in_list", "source_dropped", "unread_dropped", "failed_dropped", "repeated", "multi", "multi_overlap"]].sum()
    print(f"{R.bytes.sum() / 1e9:.2f} GB, {s.rain_rows / 1e6:.0f} million rain rows. Dropped: source {100 * s.source_dropped / s.rain_rows:.1f}%, not read {100 * s.unread_dropped / s.rain_rows:.1f}%, failed a check {100 * s.failed_dropped / s.rain_rows:.2f}%, not in the list {s.not_in_list}")
    print(f"repeated days {s.repeated}; multi-day totals {s.multi}, left out because they overlap another amount {s.multi_overlap}; {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
