"""The third test: rain of 14 years that nobody in this study has read, and maps from the oldest stations of each network, tried in no year before.
The rules are in clustered/PREREGISTRATION-F.md.
python clustered/unread.py past       predictions F1 to F4 on the 42 open years, in two parts (after clustered/maps.py for these years)
python clustered/unread.py chance     how often F1 to F4 come out in 14 years drawn from the 42
python clustered/unread.py rehearse   everything on made-up rain at the listed stations. Shows that the code runs, and what it finds where all assumptions hold
python clustered/unread.py check      the reader of this file gives the rain of the main study, tried on an open year
python clustered/unread.py read       reads the yearly files of NOAA. Refuses unless the rules, all code used here and the station lists are public as they are here
python clustered/unread.py open       makes the maps, compares every promise with the real error and prints the verdicts, once"""
import gzip
import json
import os
import subprocess
import sys
import tempfile
import time
from functools import partial
from multiprocessing import Pool
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(f"{HERE}/.."); sys.path[:0] = [f"{ROOT}/src", HERE]
import common
import compare
import maps
import opened
import totals
YEARS, OPEN, DATA, OUT = tuple(range(1905, 2023, 9)), tuple(range(1900, 2024, 3)), f"{HERE}/data", f"{HERE}/results"
OTHERS = [w for w in compare.WAYS if w not in ("ratio", "ratio, aimed", "ratio, variogram of the map", "combined")]; ALL, NO_US = "all countries", "without the United States"
git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True, check=True).stdout


def rain_of(year, folder=DATA):
    """ln(mm in a full year + 10) at every station with at least 350 days covered and some rain, as src/common.py and src/opened.py work it out."""
    O = pd.read_csv(f"{folder}/totals/{year}.csv", index_col="id"); S = pd.read_csv(f"{folder}/sealed/{year}.csv", index_col="id").rain_main; mm = O.rain_main.astype(float).fillna(S) / 10 * totals.days_in(year) / O.days_main.clip(lower=1); full = (O.days_main >= common.FULL) & (O.wet_main == 1); y = np.log(mm + 10)
    return lambda g: y.reindex(g.id).values, lambda g: full.reindex(g.id, fill_value=False).values


def drawn(year):
    """First part: the four samples of the open years."""
    return maps.one_year(year, rain_of)


def old(year):
    """Second part: the 100 oldest stations, in the 14 years and in the 42 open ones."""
    return maps.one_year(year, rain_of if year in YEARS else maps.rain_of, maps.OLD)


def say(q):
    return f"{q.gap:+.0f}% (90% interval {q.low90:+.0f} to {q.high90:+.0f}%)"


def band(q, factor=1.2):
    """Holds if the 90% interval lies inside a factor of 1.2 either way, fails if the average lies outside and the 99% interval excludes zero."""
    low, high = 100 * (1 / factor - 1), 100 * (factor - 1); return "holds" if q.low90 > low and q.high90 < high else "fails" if not low <= q.gap <= high and (q.low99 > 0 or q.high99 < 0) else "unclear"


def verdicts(R):
    """Predictions F1 to F4 of PREREGISTRATION-F.md: each part holds, fails or is unclear."""
    T = compare.table(R).set_index(["places", "design", "way"]); D = maps.DESIGNS; rows = []
    for p in (ALL, NO_US):
        for d in D[:3]:
            q = T.loc[(p, d, "ratio")]; rows.append(("F1", f"ratio right within 10%, {d} samples, {p}", {"right within 10%": "holds", "unclear": "unclear"}.get(q.verdict, "fails"), say(q)))
    for p in (ALL, NO_US):
        q = T.loc[(p, "half", "ratio")]; rows.append(("F2", f"ratio within a factor of 1.2 when half of the network is left empty, {p}", band(q), say(q)))
    worst = {w: max(abs(np.log1p(T.gap[ALL, d, w] / 100)) for d in D) for w in ["ratio", *OTHERS]}; best = min(OTHERS, key=worst.get); rows.append(("F3", "the ratio's largest average gap over the four samples is the smallest of all published ways", "holds" if worst["ratio"] < worst[best] else "fails", f"a factor of {np.exp(worst['ratio']):.2f}, next {best} {np.exp(worst[best]):.2f}"))
    for d in D[2:]:
        q = T.loc[(ALL, d, "ratio, variogram of the map")]; rows.append(("F4", f"with the variogram of the map the ratio is too hopeful, {d}", "holds" if q.verdict == "too hopeful" else "unclear" if q.verdict == "unclear" else "fails", say(q)))
    return pd.DataFrame(rows, columns=["prediction", "says", "outcome", "found"])


def verdicts_old(O):
    """Predictions F5 and F6: maps from the 100 oldest stations."""
    T = compare.table(O).set_index(["places", "way"]); rows = [("F5", f"ratio within a factor of 1.2 for the 100 oldest stations, {p}", band(T.loc[(p, "ratio")]), say(T.loc[(p, "ratio")])) for p in (ALL, NO_US)]; q, r = T.loc[(ALL, "leave one out")], T.loc[(ALL, "ratio")]; worse = abs(np.log1p(q.gap / 100)) > abs(np.log1p(r.gap / 100))
    rows.append(("F6", "leave one out is too hopeful there and further off than the ratio", "holds" if worse and q.verdict == "too hopeful" else "unclear" if worse else "fails", f"{say(q)} against {say(r)}")); return pd.DataFrame(rows, columns=["prediction", "says", "outcome", "found"])


def past():
    F = {n: pd.read_csv(f"{OUT}/maps_{f}.csv") for n, f in (("the 14 years behind the predictions", "1906_2023"), ("the 28 other open years", "1900_2020"))}; assert set(OPEN) == {y for R in F.values() for y in R.year}
    V = {n: verdicts(R) for n, R in {**F, "all 42": pd.concat(F.values())}.items()}; W = V["all 42"][["prediction", "says"]].assign(**{f"{n}: {c}": q[c] for n, q in V.items() for c in ("outcome", "found")}); W.to_csv(f"{OUT}/predictions_on_open_years.csv", index=False)
    for n, q in V.items():
        print(f"\n{n}\n{q.to_string(index=False)}")


def chance(times=300):
    """One of every three neighbouring open years, 300 times: how often does each verdict come out?"""
    G = dict(list(pd.concat([pd.read_csv(f"{OUT}/maps_{f}.csv") for f in ("1906_2023", "1900_2020")]).groupby("year"))); rng = np.random.default_rng(common.SEED); A = []
    for _ in range(times):
        V = verdicts(pd.concat([G[rng.choice(OPEN[k:k + 3])] for k in range(0, len(OPEN), 3)])); A.append(V.outcome.values)
    A = np.array(A); C = V[["prediction", "says"]].assign(**{o: (A == o).mean(0) for o in ("holds", "unclear", "fails")}); C.loc[len(C)] = ["all", "all eleven hold", (A == "holds").all(1).mean(), np.nan, (A == "fails").any(1).mean()]; C.to_csv(f"{OUT}/chance.csv", index=False, float_format="%.3f"); print(C.round(2).to_string(index=False))


def made_up(folder, year, waves=1000):
    """Made-up rain in the layout of the reader: at every listed station of the year a random field with exponential covariance (300 km) and a little noise."""
    O, S = [], []
    for net, (i, g, X) in common.networks().items():
        k = np.where((g["first"].values <= year) & (g["last"].values >= year))[0]
        if len(k) >= maps.LEAST_OLD:
            rng = np.random.default_rng([common.SEED, 6, i, year]); w = rng.normal(size=(waves, 3)) / 300 / np.abs(rng.normal(size=(waves, 1))); y = 6.3 + 0.4 * np.sqrt(2 / waves) * np.cos(X[k] @ w.T + rng.uniform(0, 2 * np.pi, waves)).sum(1) + 0.08 * rng.normal(size=len(k)); full = rng.random(len(k)) < 0.85; days = np.where(full, totals.days_in(year) - rng.integers(0, 8, len(k)), rng.integers(1, 349, len(k))); mm = np.round((np.exp(y) - 10).clip(1) * 10 * days / totals.days_in(year)).astype(int); group = totals.group_of(g["first"].values[k], year); id = g.id.values[k]
            O.append(pd.DataFrame(dict(id=id, days_main=days, wet_main=1, rain_main=pd.Series(mm, dtype="Int64").where(group == "old")))); S.append(pd.DataFrame(dict(id=id, rain_main=mm))[group == "new"])
    for d, q in (("totals", O), ("sealed", S)):
        os.makedirs(f"{folder}/{d}", exist_ok=True); pd.concat(q).to_csv(f"{folder}/{d}/{year}.csv", index=False)


def played(job):
    year, designs, folder = job; return maps.one_year(year, partial(rain_of, folder=folder), designs)


def rehearse():
    with tempfile.TemporaryDirectory() as t, Pool(2) as pool:
        pool.map(partial(made_up, t), sorted(YEARS + OPEN), chunksize=1); R, O = (pd.DataFrame([r for q in pool.imap(played, [(y, d, t) for y in Y]) for r in q]) for d, Y in ((maps.DESIGNS, YEARS), (maps.OLD, sorted(YEARS + OPEN))))
    T = compare.table(pd.concat([R, O])); T.to_csv(f"{OUT}/rehearsal_on_made_up_rain.csv", index=False, float_format="%.5g"); print(f"made-up rain: {len(R)} maps in {R.country.nunique()} countries, and {len(O)} from the oldest stations in {O.country.nunique()}"); q = T[T.places == ALL]; print(q.assign(t=[say(r) for r in q.itertuples()]).pivot(index="way", columns="design", values="t").loc[compare.WAYS, q.design.unique()].to_string()); print(pd.concat([verdicts(R), verdicts_old(O)]).to_string(index=False))


def check(year=1978):
    """An open year, laid out as the reader leaves an unread one."""
    with tempfile.TemporaryDirectory() as t:
        os.makedirs(f"{t}/totals"); os.makedirs(f"{t}/sealed"); O = pd.read_csv(f"{ROOT}/data/totals/{year}.csv"); O.loc[O.group == "new", ["rain_main", "rain_spatial", "rain_long"]] = np.nan; O.to_csv(f"{t}/totals/{year}.csv", index=False); os.symlink(f"{ROOT}/data/opened/{year}.csv", f"{t}/sealed/{year}.csv"); rain, full = rain_of(year, t); n = 0
        for net, (i, g, X) in common.networks().items():
            a, f = rain(g), full(g); b, h = opened.rain(g, year - 4), common.has_total(g, year - 4); n += h.sum(); assert (f == h).all() and np.allclose(a[h], b[h], equal_nan=True), net
    print(f"{year}: the same rain at all {n:,} stations with a full year")


def public():
    """The rules, every file of this repository that is in use and the station lists must be public as they are here. Gives the public commit."""
    git("fetch", "-q", "origin"); used = {os.path.relpath(f, ROOT) for f in (os.path.abspath(getattr(m, "__file__", None) or "/") for m in list(sys.modules.values())) if f.startswith(ROOT + os.sep) and os.path.isfile(f)} | {"clustered/PREREGISTRATION-F.md"}
    for f in sorted(used):
        assert subprocess.run(["git", "-C", ROOT, "show", f"origin/main:{f}"], capture_output=True, text=True).stdout == open(f"{ROOT}/{f}").read(), f"{f} is not public as it is here"
    for f in ("ghcnd-inventory.txt", "ghcnd-stations.txt"):
        assert gzip.decompress(subprocess.run(["git", "-C", ROOT, "show", f"origin/main:data_meta/{f}.gz"], capture_output=True, check=True).stdout) == open(f"{ROOT}/data_meta/{f}", "rb").read(), f"the station list {f} is not the public one"
    return git("rev-parse", "origin/main").strip(), sorted(used)


def read():
    commit, used = public(); inv = pd.concat([g for _, g, _ in common.networks().values()]); os.makedirs(OUT, exist_ok=True)
    for d in ("totals", "sealed", "done"):
        os.makedirs(f"{DATA}/{d}", exist_ok=True)
    with Pool(2) as pool:
        N = pool.map(totals.one_year, [(y, totals.URL, DATA, inv.id.values, inv["first"].values) for y in YEARS], chunksize=1)
    pd.DataFrame(N)[["year", "bytes", "last_modified", "sha256"]].to_csv(f"{OUT}/unread_sources.csv", index=False); json.dump(dict(read=time.strftime("%Y-%m-%d %H:%M:%S %Z"), public=commit, files=used), open(f"{OUT}/unread_read.json", "w"), indent=1); print(len(N), "yearly files read")


def open_once():
    assert not any(os.path.exists(f"{OUT}/{f}_maps.csv") for f in ("unread", "oldest")), "this was opened before"; public()
    with Pool(2) as pool:
        F = {n: pd.DataFrame([r for q in pool.imap(f, Y) for r in q]) for n, f, Y in (("unread", drawn, YEARS), ("oldest", old, sorted(YEARS + OPEN)))}
    for n, R in F.items():
        R.to_csv(f"{OUT}/{n}_maps.csv", index=False, float_format="%.6g"); compare.table(R).to_csv(f"{OUT}/{n}_gaps.csv", index=False, float_format="%.5g"); print(n, len(R), "maps,", R.net.nunique(), "networks,", R.country.nunique(), "countries")
    V = pd.concat([verdicts(F["unread"]), verdicts_old(F["oldest"])]); V.to_csv(f"{OUT}/unread_verdicts.csv", index=False); print(V.to_string(index=False))


if __name__ == "__main__":
    {"past": past, "chance": chance, "rehearse": rehearse, "check": check, "read": read, "open": open_once}[sys.argv[1]]()
