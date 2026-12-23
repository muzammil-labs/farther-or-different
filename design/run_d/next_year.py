"""Three years of rain that nobody in this study has read: 2024 and 2025 now, and 2026 once it is over. The rules are in PREREGISTRATION-D.md. The
map, the tests and the stated uncertainty are those of src/ and explore/, unchanged.
python design/run_d/next_year.py places           what the station lists alone foretell. No rain is read
python design/run_d/next_year.py past             what the same rules would have said in 2014, 2017, 2020 and 2023 (rain that is already open)
python design/run_d/next_year.py check            runs the code for the unread years on 2020 and 2023: it must give the numbers of `past`
python design/run_d/next_year.py read now         reads 2024 and 2025 once; rain of new stations goes to sealed files      ("later": 2026)
python design/run_d/next_year.py promise now      promises and foretold gaps, from old stations only, with a checksum. Public before the next step
python design/run_d/next_year.py open now         opens the sealed files once and prints the verdicts"""
import hashlib
import json
import os
import pickle
import subprocess
import sys
import time
import numpy as np
import pandas as pd
from scipy import stats as st
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(f"{HERE}/../.."); sys.path[:0] = [f"{REPO}/src", f"{REPO}/explore"]
import common
import opened
import targets
import totals
from gap import VARIOGRAMS, prepare_wave, weights
from geometry import split_wave
from three_uses import chosen_on_old_stations, parts, stated, two_way
ROUNDS, DATA = {"now": (2020, 2021), "later": (2022,)}, f"{HERE}/data"                # cut-off years T: stations open by T are old, and the year read is T + 4
BAND, LEVEL, ENOUGH = 0.5, np.log(1.15), 100                                          # bands of the predictions, see section 4 of the pre-registration; most remote stations needed
NORTH = ("US", "CA", "RQ")                                                            # where the lists have new stations for these years: United States, Canada, Puerto Rico
LISTS = {"ghcnd-inventory.txt": "6d5df5bb5c4f204591afa00e528df531f914fc48dff797c5540259c62801143c", "ghcnd-stations.txt": "c0269123866a93632092b211a78aa8263a48ebcf8636e361b80351d1b6822056"}      # 11 December 2026
for _, g, _ in common.networks().values():                                            # the lists end in 2026: a gauge with that last year is still open. It did not close when another one opened beside it in 2025
    g["last"] = g["last"].where(g["last"] < 2026, 9999)


def our_lists():
    """The station lists of 11 December 2026 decide which stations count, and no later ones."""
    for f, code in LISTS.items():
        assert hashlib.sha256(open(f"{REPO}/data_meta/{f}", "rb").read()).hexdigest() == code, f"{f} is not the list of 11 December 2026"


def waves(T, valid=None):
    """Networks that have a wave at cut-off T. valid: which stations count; without it, all that were still open in the year."""
    out = []
    for net, (i, g, X) in common.networks().items():
        if len(g) >= 52 and split_wave(g, X, T, "new", None, None if valid is None else valid(g, T)) is not None:
            out.append(net)
    return out


def finish(w, v=None):
    """Adds absolute errors, cells and the stated uncertainty u, under the variogram chosen on old stations, as load() in three_uses.py does."""
    w["v"] = v or chosen_on_old_stations(w); n = w["new"]; n["cell"] = np.array([w["cell"][int(s)] for s in n["st"]])
    for q in (n, w["area"], *w["tests"].values()):
        q["e"] = np.abs(q["e"]).astype(float); q["u"] = stated(q, w["v"])
    w["tests"]["leave 1 out"]["cell"] = np.array([w["cell"][int(s)] for s in w["tests"]["leave 1 out"]["st"]]); return w


def promises(W):
    """For each wave: leave-one-out error, stated uncertainty at the hidden stations, at all new places and at the most remote ones."""
    return pd.DataFrame([dict(net=w["net"], T=w["T"], old=w["old"], new=len(w["new"]["st"]), remote=int(w["far"].sum()), range_km=w["v"][0], nugget=w["v"][1], promise=w["tests"]["leave 1 out"]["e"].mean(), hidden=w["tests"]["leave 1 out"]["u"].mean(), all_new=w["new"]["u"].mean(), most_remote=w["new"]["u"][w["far"]].mean() if w["far"].any() else np.nan) for w in W])


def foretold(F):
    """Gap of leave one out, ln(promised / real), that the ratio foretells for all new places and for the most remote ones, all waves together."""
    a, r = (F[c] * F.promise for c in ("new", "remote")); return np.log(a.sum() / (a * F.all_new / F.hidden).sum()), np.log(r.sum() / (r * F.most_remote / F.hidden).sum())


def slope(W):
    """Power with which real errors at new places grow with the stated uncertainty, with a level of its own for every network, and its standard error."""
    D = pd.concat([pd.DataFrame(dict(net=w["net"], wave=f"{w['net']}{w['T']}", cell=w["new"]["cell"], e=w["new"]["e"], base=w["tests"]["leave 1 out"]["e"].mean(), x=np.log(w["new"]["u"] / w["tests"]["leave 1 out"]["u"].mean()))) for w in W], ignore_index=True); c, names = pd.factorize(D.net); Z = np.c_[np.eye(len(names))[c], D.x]; e, base = D.e.values, D.base.values; b = np.r_[np.log(np.bincount(c, e) / np.bincount(c, base)), 1.0]
    for _ in range(50):
        m = base * np.exp(Z @ b); step = np.linalg.solve((Z * m[:, None]).T @ Z, Z.T @ (e - m)); b = b + step
        if np.abs(step).max() < 1e-10:
            break
    m = base * np.exp(Z @ b); S = pd.DataFrame(Z * (e - m)[:, None]); A = np.linalg.inv((Z * m[:, None]).T @ Z); meat = lambda by: (lambda g: len(g) / max(len(g) - 1, 1) * g.T @ g)(S.groupby(by).sum().values); C = meat(D.cell.values); V = A @ (C + meat(D.wave.values) - meat([D.cell.values, D.wave.values])) @ A
    return b[-1], np.sqrt(max(V[-1, -1], (A @ C @ A)[-1, -1]))


def found(W):
    """The three numbers of the pre-registration with their standard errors. Variances count cells and waves."""
    F = promises(W); all_new, remote = foretold(F); gap = {}
    for name, pick in (("all", lambda w: np.ones(len(w["new"]["e"]), bool)), ("remote", lambda w: w["far"])):
        P = [(*parts(L["e"], L["w"], L["cell"], m)[:2], *parts(n["e"][f], np.full(m, 1 / m), n["cell"][f], m)[:2], L["w"], np.full(m, 1 / m)) for w in W for L, n, f in [(w["tests"]["leave 1 out"], w["new"], pick(w))] for m in [int(f.sum())] if m]; g, _, v = two_way(P); gap[name] = g, np.sqrt(v)
    b, s = slope(W); return dict(new=int(F.new.sum()), remote=int(F.remote.sum()), foretold_remote=remote, gap_remote=gap["remote"][0], D1=b, D1_se=s, D2=gap["remote"][0] / remote, D2_se=gap["remote"][1] / abs(remote), foretold_all=all_new, gap_all=gap["all"][0], D3=gap["all"][0] - all_new, D3_se=gap["all"][1])


def never_seen(W):
    """The same waves with only those new stations that opened after 2022: none of them was a new station in the rain study."""
    out = []
    for w in W:
        n = w["new"]; keep = common.networks()[w["net"]][1]["first"].values[n["st"]] > 2022
        if keep.any():
            out.append(dict(w, new={k: v[keep] if isinstance(v, np.ndarray) and len(v) == len(keep) else v for k, v in n.items()}, far=w["far"][keep]))
    return out


def verdicts(r):
    """D1: power with which errors grow. D2: share of the foretold gap found at the most remote places. D3: level, gap minus foretold gap."""
    out = {}
    for name, value, band, wide in (("D1", 1, BAND, 0.975), ("D2", 1, BAND, 0.975), ("D3", 0, LEVEL, 0.95)):
        x, s = r[name], r[f"{name}_se"]; a, b = (st.norm.ppf((1 + q) / 2) * s for q in (0.9, wide)); none = name == "D2" and (r["remote"] < ENOUGH or abs(r["foretold_remote"]) < np.log(1.1))
        out[name] = ("no verdict" if none else "holds" if value - band < x - a and x + a < value + band else "fails" if abs(x - value) > band and abs(x - value) > b else "unclear", x, x - a, x + a)
    return out


def reading(D1, D2, D3):
    """What section 4 of the pre-registration makes of the three words, for the ratio."""
    if D1 == "fails" or D2 == "fails" and D3 != "fails":
        return "it fitted the years in which it was found and does not carry over to new ones"
    if D2 == "fails":                                                                  # D2 also moves with the level, so D1 alone decides
        return "supported, not settled" if D1 == "holds" else "no answer from this round"
    return ("no answer from this round", "supported, not settled", "it foretells how errors grow with isolation, in years that had no part in finding it")[(D1 == "holds") + (D2 == "holds")]


def say(year, r, words=True):
    """words=False: numbers only, for what gets no verdict."""
    percent = lambda v: f"{100 * np.expm1(v):+.0f}%"; print(f"{year}: {r['new']} new stations, {r['remote']} most remote. Leave one out there: foretold {percent(r['foretold_remote'])}, found {percent(r['gap_remote'])}. " + "; ".join(f"{k} {w + ' ' if words else ''}{x:.2f} ({a:.2f} to {b:.2f})" for k, (w, x, a, b) in verdicts(r).items()))


def useless(W):
    """The same waves if the ratio were of no use: the real error at each new place is divided by the ratio there, so that it no longer grows with it."""
    return [dict(w, new=dict(w["new"], e=w["new"]["e"] * w["tests"]["leave 1 out"]["u"].mean() / w["new"]["u"])) for w in W]


def past():
    """Past years under the same rules, one by one and two in a row: with the errors as they were, and as if the ratio were useless."""
    from three_uses import load
    W, rows = load(), []
    for cut in ((2010,), (2013,), (2016,), (2019,), (2010, 2013), (2013, 2016), (2016, 2019)):
        q = [w for w in W if w["T"] in cut and w["net"][:2] in NORTH]; name = " and ".join(str(T + 4) for T in cut)
        for errors, V in (("as found", q), ("ratio useless", useless(q))):
            r = found(V); say(f"{name}, {errors}", r); rows.append(dict(years=name, errors=errors, **r, **{f"{k}_verdict": v[0] for k, v in verdicts(r).items()}))
    pd.DataFrame(rows).to_csv(f"{HERE}/past_waves.csv", index=False, float_format="%.4g"); return rows


def check():
    P = {r["years"]: r for r in past() if r["errors"] == "as found"}
    for T in (2016, 2019):
        A, B = state(T, False), state(T, True); assert all(np.isnan(w["new"]["e"]).all() for w in A) and all(np.isfinite(w["new"]["e"]).all() for w in B), "rain of new stations must be missing before the opening"; a, b = promises(A), promises(B); assert np.allclose(a[SAVED], b[SAVED], rtol=1e-9, equal_nan=True), "the opening must not change a promise"
        r, q = found([w for w in B if w["net"][:2] in NORTH]), P[str(T + 4)]; assert all(abs(r[k] - q[k]) < 1e-9 for k in r); print(f"{T + 4}: the same numbers, and rain of new stations is missing before the opening")


def places_only(draws=5):
    """What the station lists alone foretell. The variograms are those that the same rules chose for each network in 2023, the last year read. Of
    the stations still open in the year, 40% of the new and 50% of the old ones are kept at random, as many as had a full year in 2023."""
    last = {"US1": (0, (4050.0, 0.002)), "CA1": (3, (4050.0, 0.005)), "USC": (3, (4050.0, 0.002))}; rows = []; targets.rain = lambda g, T: np.zeros(len(g))
    for T in (2020, 2021, 2022):
        for d in range(draws):
            def valid(g, T):
                f, l = g["first"].values, g["last"].values; r = np.random.default_rng([90, d, len(g), T]).random(len(g)); return (l >= T + 4) & (r < np.where(f <= T, 0.5, 0.4))
            targets.has_total = valid
            for net in waves(T, valid):
                i, g, X = common.networks()[net]; r = prepare_wave(g, X, T, np.random.default_rng([common.SEED, i, T]), "new", valid=valid(g, T), cap_test=3000, lean=True); targets.saved = lambda *a, r=r: r; c, v = last.get(net, last["US1"]); w = targets.one((net, T, c)); L, n = (stated(q, v) for q in (w["tests"]["leave 1 out"], w["new"])); f = w["far"]
                rows.append(dict(year=T + 4, net=net, draw=d, old=w["old"], new=len(n), remote=int(f.sum()), km_old=np.median(w["tests"]["leave 1 out"]["d1"]), km_new=np.median(w["new"]["d1"]), km_remote=np.median(w["new"]["d1"][f]) if f.any() else np.nan, all_new=100 * (L.mean() / n.mean() - 1), most_remote=100 * (L.mean() / n[f].mean() - 1) if f.any() else np.nan))
    R = pd.DataFrame(rows); print("Foretold gap of leave one out in percent, from places alone:"); print(R.groupby(["year", "net"]).mean().drop(columns="draw").round(1).to_string()); print(R[R.net == "US1"].groupby("year").most_remote.agg(["min", "max"]).round(1).to_string()); R.to_csv(f"{HERE}/foretold_from_places.csv", index=False, float_format="%.4g")


def read(when):
    our_lists(); inv = pd.concat([g for _, g, _ in common.networks().values()]); out = f"{HERE}/results/{when}"
    for d in (f"{DATA}/totals", f"{DATA}/sealed", f"{DATA}/done", f"{DATA}/waves/new", out):
        os.makedirs(d, exist_ok=True)
    for T in ROUNDS[when]:
        note = totals.one_year((T + 4, totals.URL, DATA, inv.id.values, inv["first"].values)); json.dump(note, open(f"{out}/source_{T + 4}.json", "w")); os.chmod(f"{DATA}/sealed/{T + 4}.csv", 0o444); print({k: note[k] for k in ("year", "bytes", "last_modified", "sha256", "old_full", "new_full")})


def here():
    """From now on the files of this study are used, not those of the rain study."""
    our_lists(); common.networks(); common.ROOT = opened.ROOT = HERE; common.open_file.cache_clear(); opened.opened.cache_clear()


def state(T, after):
    """All waves of cut-off T with their errors: at old stations only, or at new ones as well."""
    targets.rain = opened.rain if after else common.rain_of_old; W = []
    for net in waves(T, common.has_total):
        i, g, X = common.networks()[net]
        if common.saved("new", net, T) is None:
            pickle.dump(prepare_wave(g, X, T, np.random.default_rng([common.SEED, i, T]), "new", valid=common.has_total(g, T), cap_test=3000, lean=True), open(f"{common.ROOT}/data/waves/new/{net}_{T}.pkl", "wb"))
        L = common.saved("new", net, T)["tests"]["leave one out"]; y = common.rain_of_old(g, T); a, n = L["st"][:200], L["nbr"][:200]; c = int(np.argmin([np.mean(((weights(X, a, n, [v])[0] * y[n]).sum(1) - y[a]) ** 2) for v in VARIOGRAMS])); W.append(finish(targets.one((net, T, c))))
    return W


SAVED = ["promise", "hidden", "all_new", "most_remote"]


def write_down(when):
    here(); W = [w for T in ROUNDS[when] for w in state(T, False)]; assert all(np.isnan(w["new"]["e"]).all() for w in W); F = promises(W); path = f"{HERE}/results/{when}/promises.csv"; F.to_csv(path, index=False, float_format="%.8g"); open(path.replace(".csv", ".sha256"), "w").write(hashlib.sha256(open(path, "rb").read()).hexdigest() + "  promises.csv\n"); a, r = foretold(F)
    print(F.round(3).to_string(index=False)); print(f"foretold for leave one out: all new places {100 * np.expm1(a):+.0f}%, the most remote {100 * np.expm1(r):+.0f}%")


def open_once(when):
    here(); out = f"{HERE}/results/{when}"; P = pd.read_csv(f"{out}/promises.csv"); assert open(f"{out}/promises.sha256").read().split()[0] == hashlib.sha256(open(f"{out}/promises.csv", "rb").read()).hexdigest(), "promises.csv does not match its checksum"; git = lambda *a: subprocess.run(["git", "-C", REPO, *a], capture_output=True, text=True, check=True).stdout.strip(); assert git("status", "--porcelain") == "", "something is not committed"
    if not os.path.exists(f"{out}/opened.json"):                                      # the note comes last, so an opening that was interrupted can be finished
        os.makedirs(f"{DATA}/opened", exist_ok=True)
        for T in ROUNDS[when]:
            pd.read_csv(f"{DATA}/sealed/{T + 4}.csv").to_csv(f"{DATA}/opened/{T + 4}.csv", index=False)
        json.dump(dict(opened=time.strftime("%Y-%m-%d %H:%M:%S %Z"), commit=git("rev-parse", "HEAD")), open(f"{out}/opened.json", "w"))
    W = [w for T in ROUNDS[when] for w in state(T, True)]; F = promises(W); assert list(F.net) == list(P.net) and np.allclose(F[SAVED], P[SAVED], rtol=1e-6, equal_nan=True), "these are not the saved promises"; r = found(W); say(" and ".join(str(T + 4) for T in ROUNDS[when]), r); word = {k: v[0] for k, v in verdicts(r).items()}; print(f"About the ratio: {reading(**word)}.\nAbout the level: " + {"holds": "new places are as hard to map as old ones, which says nothing for the ratio.", "fails": "new places differ from old ones in these years."}.get(word["D3"], "no claim.")); rows = [dict(years=when, **r, **{f"{k}_verdict": v[0] for k, v in verdicts(r).items()})]
    print("Without a verdict:")
    for name, q in [(str(T + 4), [w for w in W if w["T"] == T]) for T in ROUNDS[when] if len(ROUNDS[when]) > 1] + [("opened after 2022", never_seen(W))]:
        if sum(int(w["far"].sum()) for w in q):
            r = found(q); say(name, r, words=False); rows.append(dict(years=name, **r))
    pd.DataFrame(rows).to_csv(f"{out}/verdicts.csv", index=False, float_format="%.6g")


if __name__ == "__main__":
    {"places": places_only, "past": past, "check": check, "read": read, "promise": write_down, "open": open_once}[sys.argv[1]](*sys.argv[2:])
