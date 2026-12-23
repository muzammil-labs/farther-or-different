"""Checks stage 1 on a small made-up file with known answers. No real rainfall is read."""
import gzip
import os
import subprocess
import sys
import numpy as np
import pandas as pd
import pytest
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
import totals

# id, first year of rain: two old stations, one new, one opening in the file's own year
LIST = {"ASN00000001": 1950, "USC00000002": 1968, "ASN00000003": 1970, "ASN00000004": 1972}


@pytest.fixture(scope="module")
def made_up(tmp_path_factory):
    d = tmp_path_factory.mktemp("made_up"); rows = ["ID,DATE,ELEMENT,DATA_VALUE,M_FLAG,Q_FLAG,S_FLAG,OBS_TIME"]; days = pd.date_range("1972-01-01", "1972-12-31").strftime("%Y%m%d")
    put = lambda s, i, el, v, m="", q="", src="a": rows.append(f"{s},{days[i]},{el},{v},{m},{q},{src},")
    for i in range(360):                                            # station 1: 10 a day, days 0..359
        put("ASN00000001", i, "PRCP", 10)
    put("ASN00000001", 363, "MDPR", 77); put("ASN00000001", 363, "DAPR", 4)          # days 360..363: counted
    put("ASN00000001", 364, "MDPR", 500)                                              # no length: dropped
    put("ASN00000001", 100, "MDPR", 900); put("ASN00000001", 100, "DAPR", 3)          # overlaps daily amounts: dropped
    put("ASN00000001", 365, "TMAX", 300)
    for i in range(366):                                            # station 2: one row for every flag that matters
        m, q, src, v = "", "", "0", 1
        if i == 0: src, v = "S", 1000
        if i == 1: src, v = "2", 1000
        if i == 2: src, v = "W", 5                                  # allowed inside the US
        if i == 3: m, v = "P", 0
        if i == 4: m, v = "H", 0
        if i == 5: m, v = "I", 0
        if i == 6: q, v = "S", 100                                  # kept by the main rule, dropped when the spatial check is obeyed
        if i == 7: q, v = "G", 1000                                 # kept only by the long-record rule
        if i == 8: q, v = "O", 2000
        if i == 9: q, v = "I", 9000                                 # never kept
        if i == 10: m, v = "T", 0                                   # a trace is a reading
        put("USC00000002", i, "PRCP", v, m, q, src)
    for i in range(366):
        put("ASN00000003", i, "PRCP", 7); put("ASN00000004", i, "PRCP", 8)
    put("ASN00000099", 0, "PRCP", 5)                                # not in the list
    put("ASN00000003", 5, "SNOW", 5)
    with gzip.open(d / "1972.csv.gz", "wt") as f:
        f.write("\n".join(rows) + "\n")
    for s in ("totals", "sealed", "done"):
        os.makedirs(d / "data" / s)
    ids, first = np.array(list(LIST)), np.array(list(LIST.values()))
    note = totals.one_year((1972, f"file://{d}", str(d / "data"), ids, first))
    read = lambda s: pd.read_csv(d / "data" / s / "1972.csv", index_col="id")
    return read("totals"), read("sealed"), note


def test_totals_of_a_made_up_year(made_up):
    O, S, note = made_up; a, b = O.loc["ASN00000001"], O.loc["USC00000002"]
    assert (a.days_main, a.rain_main) == (364, 3677)
    assert (b.days_main, b.rain_main) == (366 - 8, 5 + 100 + 0 + 355) and (b.days_spatial, b.rain_spatial) == (366 - 9, 360) and (b.days_long, b.rain_long) == (366 - 6, 3460)
    assert (note["source_dropped"], note["unread_dropped"], note["failed_dropped"], note["not_in_list"], note["multi"], note["multi_overlap"]) == (2, 3, 1, 1, 2, 1)


def test_amounts_of_new_stations_stay_sealed(made_up):
    O, S, note = made_up
    assert list(O.group) == ["old", "old", "new", "other"] and list(S.index) == ["ASN00000003"] and S.rain_main.iloc[0] == 366 * 7
    assert O.loc[["ASN00000003", "ASN00000004"], [c for c in O if c.startswith("rain")]].isna().all().all()
    assert (O.loc["ASN00000003", ["days_main", "wet_main"]] == [366, 1]).all() and (note["new_any"], note["new_full"]) == (1, 1)


def test_leap_years_and_a_long_period_across_new_year():
    assert [totals.days_in(y) for y in (1900, 1912, 2000, 2023)] == [365, 366, 366, 365]
    rows = pd.DataFrame([(0, 4, 2, 60, 0), (0, 4, 3, 10, 0), (0, 7, 2, 30, 0), (0, 7, 3, 3, 0), (0, 8, 2, 99, 0), (0, 8, 3, 2, 0)], columns=list("sdevq"))
    out, note = totals.add_up([rows], 1, 1903)                      # 10 days read on 5 January, 3 more on the 8th, then one that overlaps
    assert out["main"][0][0] == 13 and out["main"][1][0] == 90 and note["multi_overlap"] == 1
