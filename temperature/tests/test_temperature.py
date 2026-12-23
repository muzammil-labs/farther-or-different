"""Checks the temperature study on made-up files. No real temperature is read. Its modules have the same names as those of the rain study, so
this runs on its own:   python -m pytest temperature/tests"""
import gzip
import os
import pickle
import subprocess
import sys
import numpy as np
import pandas as pd
import pytest
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..")); RAIN = os.path.abspath(os.path.join(ROOT, "..")); sys.path[:0] = [ROOT, f"{ROOT}/src", f"{ROOT}/explore"]
import totals
needs_lists = pytest.mark.skipif(not os.path.exists(f"{RAIN}/data_meta/ghcnd-inventory.txt"), reason="needs the station lists")

# id, first year with both elements: three old stations, one new, one opening in the file's own year, one old station with highest values only
LIST = {"ASN00000001": 1950, "USC00000002": 1968, "ASN00000005": 1960, "ASN00000003": 1970, "ASN00000004": 1972, "ASN00000006": 1955}


def test_modules_are_those_of_this_study():
    import common, gap, geometry, maptests, opened
    assert all(os.path.abspath(m.__file__).startswith(f"{ROOT}/src/") for m in (totals, common, gap, geometry, maptests, opened)) and gap.LEAST == 10
    assert open(f"{ROOT}/src/maptests.py").read() == open(f"{RAIN}/src/maptests.py").read()
    s = open(f"{ROOT}/src/opened.py").read(); assert "v1.0-frozen" not in s and "run-c-frozen" in s                      # the tag of the rain study exists


# ---- reading a yearly file

@pytest.fixture(scope="module")
def made_up_year(tmp_path_factory):
    d = tmp_path_factory.mktemp("year"); rows = ["ID,DATE,ELEMENT,DATA_VALUE,M_FLAG,Q_FLAG,S_FLAG,OBS_TIME"]; days = pd.date_range("1972-01-01", "1972-12-31"); text = days.strftime("%Y%m%d")
    put = lambda s, i, el, v, m="", q="", src="a": rows.append(f"{s},{text[i]},{el},{v},{m},{q},{src},")
    for i, day in enumerate(days):
        put("ASN00000001", i, "TMAX", 100 + 10 * day.month); put("ASN00000001", i, "TMIN", -300)                       # negative values are readings
        put("ASN00000003", i, "TMAX", 7777); put("ASN00000003", i, "TMIN", 7777)                                       # a new station: this value must stay sealed
        put("ASN00000004", i, "TMAX", 210); put("ASN00000004", i, "TMIN", 110)
        put("ASN00000006", i, "TMAX", 250)                                                                              # one element only
        if not (day.month == 4 and day.day > 24):                                                                       # April has 24 days: not complete
            put("ASN00000005", i, "TMAX", 200); put("ASN00000005", i, "TMIN", 100)
    for i, day in enumerate(days):                                                                                      # station 2: January holds one row for every flag that matters
        m, q, src, v = "", "", "0", 100
        if i == 0: src, v = "S", 9000                                   # synoptic: dropped
        if i == 1: src, v = "2", 9000                                   # synoptic: dropped
        if i == 2: src, v = "W", 131                                    # allowed inside the US
        if i == 3: m, v = "H", 162                                      # highest hourly value: kept
        if i == 4: q, v = "S", 193                                      # spatial check: ignored
        if i == 5: q, v = "I", 9000                                     # failed another check: dropped
        if i == 6: v = -9999                                            # missing
        if i == 7: put("USC00000002", i, "TMAX", 9000, "", "", "0")     # written twice: the last row counts
        put("USC00000002", i, "TMAX", v, m, q, src); put("USC00000002", i, "TMIN", 0, "", "", "0")
    put("ASN00000005", 1, "TMAX", 5000, "", "", "W"); put("ASN00000005", 1, "TMAX", 200)                                 # W outside the US: dropped
    put("ASN00000099", 0, "TMAX", 5); put("ASN00000001", 0, "PRCP", 50); put("ASN00000001", 0, "TAVG", 5000)
    with gzip.open(d / "1972.csv.gz", "wt") as f:
        f.write("\n".join(rows) + "\n")
    for s in ("totals", "sealed", "done"):
        os.makedirs(d / "data" / s)
    note = totals.one_year((1972, f"file://{d}", str(d / "data"), np.array(list(LIST)), np.array(list(LIST.values())))); return d, pd.read_csv(d / "data/totals/1972.csv", index_col="id"), pd.read_csv(d / "data/sealed/1972.csv", index_col="id"), note


def test_means_of_a_made_up_year(made_up_year):
    d, O, S, note = made_up_year; assert O.loc["ASN00000001", "months"] == 12 and abs(O.loc["ASN00000001", "mean"] - (np.mean([100 + 10 * m for m in range(1, 13)]) - 300) / 20) < 1e-9
    january = np.mean([131, 162, 193] + [100] * 24) / 20; assert O.loc["USC00000002", "months"] == 12 and abs(O.loc["USC00000002", "mean"] - (january + 11 * 5) / 12) < 1e-9      # 27 good days in January
    assert O.loc["ASN00000005", "months"] == 11 and np.isnan(O.loc["ASN00000005", "mean"])                              # 24 days in April are not enough
    assert "ASN00000006" not in O.index and "ASN00000099" not in O.index
    assert (note["source_dropped"], note["failed_dropped"], note["not_in_list"], note["repeated"]) == (3, 2, 1, 2) and (note["old_full"], note["new_full"]) == (2, 1)


def test_values_of_new_stations_stay_sealed(made_up_year):
    d, O, S, note = made_up_year; assert list(S.index) == ["ASN00000003"] and abs(S["mean"].iloc[0] - 777.7) < 1e-9
    assert O.loc["ASN00000003", "group"] == "new" and O.loc["ASN00000003", "months"] == 12 and O.loc[["ASN00000003", "ASN00000004"], "mean"].isna().all()
    assert not any("777" in open(f"{p}/{f}").read() for p in (d / "data/totals", d / "data/done") for f in os.listdir(p))


def test_a_month_needs_25_days_with_both_readings():
    def year(n, both):                                                  # n days in every month; `both`: on how many of them the lowest value is there too
        t = pd.date_range("1903-01-01", "1903-12-31"); r = [(0, i, e, 100 * (e + 1)) for i, x in enumerate(t) for e in (0, 1) if x.day <= (n if e == 0 else both)]; return totals.average([pd.DataFrame(r, columns=list("sdev"))], 1, 1903)
    assert year(28, 25)[0][0] == 12 and year(28, 25)[1][0] == 15 and year(28, 24)[0][0] == 0 and np.isnan(year(28, 24)[1][0]) and year(28, 24)[2]["days_with_one_reading"] == 48
    assert [totals.days_in(y) for y in (1900, 1912, 2000, 2023)] == [365, 366, 366, 365]


@needs_lists
def test_a_run_started_elsewhere_never_touches_the_rain_study(tmp_path):
    a = totals.arguments([]); assert os.path.abspath(a.data) == f"{ROOT}/data" and os.path.abspath(a.results) == f"{ROOT}/results" and os.path.abspath(a.meta) == f"{RAIN}/data_meta"
    base, meta = tmp_path / "files", tmp_path / "meta"; os.makedirs(base); os.makedirs(meta); lines, places = [], []
    for s, first in (("ASN00000001", 1890), ("ASN00000002", 1970)):
        lines += [f"{s:11s} {-30.0:8.4f} {140.0:9.4f} {el} {first} 2023" for el in ("TMAX", "TMIN")]; places.append(f"{s:11s} {-30.0:8.4f} {140.0:9.4f} {100.0:6.1f}    SOMEWHERE")
    open(meta / "ghcnd-inventory.txt", "w").write("\n".join(lines) + "\n"); open(meta / "ghcnd-stations.txt", "w").write("\n".join(places) + "\n")
    for y in (T + 4 for T in totals.WAVES):
        with gzip.open(base / f"{y}.csv.gz", "wt") as f:
            f.write("".join(f"{s},{x:%Y%m%d},{el},{v},,,a,\n" for s, first in (("ASN00000001", 1890), ("ASN00000002", 1970)) if first <= y for x in pd.date_range(f"{y}-01-01", f"{y}-12-31") for el, v in (("TMAX", 200), ("TMIN", -100))))
    decoy = tmp_path / "cwd"; os.makedirs(decoy / "data"); os.makedirs(decoy / "results"); before = {p: sorted(os.listdir(f"{RAIN}/{p}")) for p in ("results", "data") if os.path.exists(f"{RAIN}/{p}")}
    p = subprocess.run([sys.executable, f"{ROOT}/src/totals.py", "--base", f"file://{base}", "--meta", str(meta), "--data", str(tmp_path / "out/data"), "--results", str(tmp_path / "out/results")], cwd=decoy, capture_output=True, text=True); assert p.returncode == 0, p.stderr[-800:]
    assert not os.listdir(decoy / "data") and not os.listdir(decoy / "results") and before == {q: sorted(os.listdir(f"{RAIN}/{q}")) for q in before}
    check = [q.split() for q in open(tmp_path / "out/results/checksums.txt")]; assert len(check) == 84 and all(os.path.exists(f"{ROOT}/{path}") for _, path in check)              # paths count from the study's folder, as opened.ready() reads them
    assert pd.read_csv(tmp_path / "out/data/sealed/1972.csv")["mean"].tolist() == [5.0] and len(pd.read_csv(tmp_path / "out/data/sealed/1969.csv")) == 0 and pd.read_csv(tmp_path / "out/data/totals/1972.csv", index_col="id")["mean"].isna().tolist() == [False, True]


# ---- one small study from the stage files to the foretold gaps

@pytest.fixture(scope="module")
def study(tmp_path_factory):
    """Two networks, one wave each, with made-up temperature in the files that totals.py writes."""
    import common, gap, opened, three_uses
    from geometry import WAVES, split_wave
    N = common.networks(); d = str(tmp_path_factory.mktemp("study")); patch = pytest.MonkeyPatch(); jobs = []; out = {}
    for s in ("data/totals", "data/opened", "data/waves/new", "data/waves/placebo", "data/explore", "results"):
        os.makedirs(f"{d}/{s}")
    for net, near in (("SW", 1959), ("AS", 1971)):
        i, g, X = N[net]; T = next(t for t in sorted(WAVES, key=lambda t: abs(t - near)) if split_wave(g, X, t)); y = opened.made_up(net, 5); r = np.random.default_rng(i); full = (g["last"].values >= T + 4) & (r.random(len(g)) < 0.8); group = totals.group_of(g["first"].values, T + 4)
        O = pd.DataFrame(dict(id=g.id, group=group, months=np.where(full, 12, 9), mean=np.where(full & (group == "old"), y, np.nan))); O[g["last"].values >= T + 4].to_csv(f"{d}/data/totals/{T + 4}.csv", index=False, float_format="%.17g"); pd.DataFrame(dict(id=g.id, mean=y))[(group == "new") & full].to_csv(f"{d}/data/opened/{T + 4}.csv", index=False, float_format="%.17g")
        for kind in ("new", "placebo"):
            pickle.dump(gap.prepare_wave(g, X, T, np.random.default_rng([1, i, T]), kind, valid=full, cap_test=3000, lean=True), open(f"{d}/data/waves/{kind}/{net}_{T}.pkl", "wb"))
        jobs.append((net, T)); out[net] = y
    for m in (common, opened, three_uses):
        patch.setattr(m, "ROOT", d)
    patch.setattr(three_uses, "out", f"{d}/results"); common.open_file.cache_clear(); opened.opened.cache_clear(); pd.DataFrame(dict(country=["AS", "SW"], tests=True)).to_csv(f"{d}/results/countries_new.csv", index=False); yield jobs, out, d
    patch.undo(); common.open_file.cache_clear(); opened.opened.cache_clear()


@needs_lists
def test_new_stations_are_missing_before_the_opening_and_the_placebo_is_not(study):
    import common
    for net, T in study[0]:
        *_, e = common.wave_errors(("new", net, T)); assert np.isnan(e["new"]).all() and len(e["new"]) >= 12 and all(np.isfinite(v).all() for v in (e["remote"], e["hidden"], *e["tests"].values()))
        *_, e = common.wave_errors(("placebo", net, T)); assert np.isfinite(e["new"]).all()


@needs_lists
def test_opening_changes_nothing_but_the_errors_at_new_stations(study):
    import common, targets, trend
    from opened import temperature
    for net, T in study[0]:
        a, b = targets.one((net, T, False)), targets.one((net, T, True)); assert np.isnan(a["new"]["e"]).all() and np.isfinite(b["new"]["e"]).all() and a["c"] == b["c"]
        for p, q in zip(targets.kinds(a), targets.kinds(b)):
            assert all(np.array_equal(p[k], q[k]) for k in ("a", "q", "d1", "d8", "st", "w"))
        assert all(np.array_equal(p["e"], q["e"]) for p, q in zip(targets.kinds(a)[1:], targets.kinds(b)[1:]))
        _, g, X = common.networks()[net]; r = common.saved("new", net, T); e = trend.errors(r, temperature(g, T), X, g, r["old"]); assert np.allclose(np.abs(b["new"]["e"]), e["new"], atol=1e-4)      # and they are the errors of the tested map
        for k, v in (("leave one out", b["tests"]["leave 1 out"]), ("leave three out", b["tests"]["leave 3 out"]), ("200 km blocks", b["tests"]["200 km blocks"]), ("distance matching", b["aim"]["all"]["distance matching"])):
            assert np.allclose(np.abs(v["e"]), e["tests"][k], atol=1e-4), k
        assert np.allclose(b["aim"]["all"]["target weighting"]["w"], r["tests"]["target weighting"]["w"], atol=1e-6)


@needs_lists
def test_foretold_gaps_come_out_again_after_the_opening(study):
    import foretold, targets, three_uses
    jobs, _, d = study
    for file, after in (("before", False), ("targets", True)):
        pickle.dump([targets.one((*j, after)) for j in jobs], open(f"{d}/data/explore/{file}.pkl", "wb"))
    A, B = foretold.table(three_uses.load(file="before")), foretold.table(three_uses.load()); assert foretold.same(B, A) < 1e-12 and set(A.test) >= {*foretold.FIVE, "combined"} and np.isfinite(A.promised).all()
    R = three_uses.three_uses(three_uses.load()); U = pd.read_csv(f"{d}/results/c_uses_by_country.csv"); q = U[U.setting.isin(foretold.FIVE)]; r = foretold.country_rule(A); assert len(q) and np.allclose(q.rule, r.loc[list(zip(q.country, q.use, q.setting))], atol=1e-5)
    assert (R.verdict == "not enough data").all() and np.isfinite(R[R.use != "remote"].gap).all()                       # two countries: an average, but no verdict
    B.loc[3, "places"] *= 1.001; assert foretold.same(B, A) > 1e-4                                                     # a changed number is noticed


def test_an_average_over_five_countries_has_no_verdict():
    from three_uses import average
    R = pd.DataFrame(dict(gap=[0.1, 0.12, 0.08, 0.11, 0.09], var2=1e-4, n=50, cells=9)); a = average(R, v="var2"); assert a["countries"] == 5 and a["verdict"] == "not enough data" and abs(a["gap"] - 100 * np.expm1(0.1)) < 1e-6 and a["low"] < a["low90"] < a["gap"] < a["high90"] < a["high"]
    assert np.isnan(average(R[:1], v="var2")["gap"]) and average(pd.concat([R, R]), v="var2")["verdict"] == "different"


def test_an_interrupted_opening_can_be_finished_and_the_seal_opens_only_once(tmp_path, monkeypatch):
    import opened
    git = lambda *a: subprocess.run(["git", "-C", str(tmp_path), "-c", "user.name=t", "-c", "user.email=t", *a], check=True, capture_output=True, text=True).stdout.split()
    git("init", "-q"); (tmp_path / "f").write_text("x"); git("add", "f"); git("commit", "-qm", "c")
    for d in ("data/sealed", "data/opened", "results"):
        (tmp_path / d).mkdir(parents=True)
    (tmp_path / "data/sealed/2023.csv").write_text("id,mean\nA,1.5\n"); git("tag", "run-c-frozen")                      # stopped after the tag and the folder, before the copy
    monkeypatch.setattr(opened, "ROOT", str(tmp_path)); monkeypatch.setattr(opened, "WAVES", [2019]); monkeypatch.setattr(opened, "ready", lambda: "abc"); opened.open_seal()
    assert (tmp_path / "data/opened/2023.csv").read_text() == "id,mean\nA,1.5\n" and '"abc"' in (tmp_path / "results/opened.json").read_text() and git("tag") == ["run-c-frozen"]
    with pytest.raises(AssertionError, match="opened before"):
        opened.open_seal()


def test_the_seal_asks_for_the_forty_draws_of_amendment_1(tmp_path, monkeypatch):
    import opened
    git = lambda *a: subprocess.run(["git", "-C", str(tmp_path), "-c", "user.name=t", "-c", "user.email=t", *a], check=True, capture_output=True); git("init", "-q"); (tmp_path / "results").mkdir(); monkeypatch.setattr(opened, "ROOT", str(tmp_path))
    for f in ("checksums.txt", "promises.sha256", "c_foretold.sha256"):
        (tmp_path / "results" / f).write_text("")
    def write(first, again):
        (tmp_path / "results/placebo.csv").write_text(f"check,passed\na,True\nb,{first}\n"); p = tmp_path / "results/placebo_again.csv"; p.unlink(missing_ok=True)
        if again is not None:
            p.write_text(f"check,passed\na,True\nb,{again}\n")
        git("add", "-A"); git("commit", "-qm", "c", "--allow-empty")
    for first, again, ok in ((True, None, True), (False, None, False), (False, True, True), (True, False, False)):
        write(first, again)
        if ok:
            assert len(opened.ready()) == 40
        else:
            with pytest.raises(AssertionError, match="gate has not passed"):
                opened.ready()


def test_only_the_lists_of_11_december_2026_are_used(tmp_path):
    for f in totals.LISTS:
        (tmp_path / f).write_bytes(gzip.open(f"{RAIN}/data_meta/{f}.gz").read())                                             # the lists in the repository are the right ones
    totals.our_lists(tmp_path); f = tmp_path / "ghcnd-stations.txt"; f.write_bytes(f.read_bytes()[:-1])
    with pytest.raises(AssertionError, match="ghcnd-stations.txt is not the list"):
        totals.our_lists(tmp_path)


@pytest.mark.parametrize("script", ["src/totals.py", "src/prepare.py", "src/placebo.py", "src/promise.py", "src/main.py", "explore/targets.py", "explore/three_uses.py", "explore/variograms.py", "explore/other_rules.py", "foretold.py", "verdicts.py", "on_rain.py", "rehearse.py", "rehearse_gate.py", "placebo_again.py", "dress.py"])
def test_every_script_finds_its_modules_from_anywhere(script, tmp_path):
    """Also where Python does not look beside the script (PYTHONSAFEPATH)."""
    code = f"import importlib.util as u; s = u.spec_from_file_location('script', {f'{ROOT}/{script}'!r}); m = u.module_from_spec(s); s.loader.exec_module(m)"; p = subprocess.run([sys.executable, "-c", code], cwd=tmp_path, env=dict(os.environ, PYTHONSAFEPATH="1"), capture_output=True, text=True); assert p.returncode == 0, p.stderr[-600:]
