# Implementation plan for the temperature study

For whoever carries it out. `PREREGISTRATION-C.md` decides what is done. This file decides how. Stage 1 is done. Stages 2 to 4 are commands and checks.

## Hard rules

1. **No temperature value may be read before the final pre-registration is public.** Until then the yearly files are not opened, not even for a test.
2. Until the opening, never print, plot, average or save outside `temperature/data/sealed/` any temperature of a new station. Counts, months covered and checksums are fine.
3. Change nothing in `src/`, `explore/`, `results/`, `PREREGISTRATION.md` or the tests of the rain study. After the push, change nothing in `temperature/` either. If a script breaks, stop and say so. A fix gets a public amendment before the opening.
4. Three pushes need the author's yes, each asked for on its own: the final pre-registration with the code, the promises with the foretold gaps, the results.
5. One local commit per stage. Stop at the first check that fails and say what failed.

## Where things are

`temperature/` is a small project of its own, with its own `data/` and `results/`. `git diff --no-index src temperature/src` lists what differs from the rain study.

| File in `temperature/` | What it is |
| --- | --- |
| `src/` | The rain study's code. New are the station lists, the reader for daily highest and lowest temperatures (`totals.py`), and the map with a trend (`trend.py`) |
| `explore/targets.py` | Errors and stated uncertainty for every test and use. Every error is a fixed weighted sum of readings, so one set of matrices serves the real year and hundreds of made-up ones |
| `explore/three_uses.py`, `variograms.py`, `other_rules.py` | As in `explore/`, with other file names |
| `foretold.py` | Writes the foretold gaps before the opening, and checks them after it |
| `verdicts.py` | The three verdicts, and the reading that section 7 fixes for them |
| `on_rain.py` | The same three on the finished rain study |
| `rehearse.py` | Made-up worlds: how often each prediction holds, and how often each reading comes out |
| `rehearse_gate.py` | How often the placebo gate would stop a sound study: 1 time in 300 |
| `dress.py` | The whole run on made-up temperature in a copy of the repository |
| `placebo_again.py` | The placebo drawn 40 times ([Amendment 1](AMENDMENT-C1.md)) |
| `recount.py` | A separate recount that shares no code with the study. Before the opening it gave the same 174 waves, promises and foretold gaps |
| `tests/` | `pytest temperature/tests`. Never together with `tests/`, because the modules have the same names |

Four ways in which the two studies could have mixed are closed and tested: the folders of `totals.py` are its own wherever it is started, the two test suites run apart, no module of the rain study is imported, and the seal has a git tag of its own (`run-c-frozen`).

## Stage 1. Code, tests and rehearsal: done on 24 December 2026

- **Tests.** Made-up yearly files with negative values, missing codes, every flag that matters, a short April and a leap year. A new station's value appears in no open file. Opening changes nothing but the errors at new stations. The errors equal direct refits.
- **Dress rehearsal** (`dress.py`). From the files that `totals.py` leaves to the three verdicts, with the sealed files taken away until the opening. It found one script that did not start on every set-up. After the fix it ran through, and the fast way of `rehearse.py` gave the same numbers.
- **Rehearsal** (`rehearse.py`). 200 worlds of the main kind and 50 each of two harder kinds, on four random draws of complete years. It showed that averages over countries cannot give an answer, so all waves are taken together. Results are in `rehearsal.csv` and in section 6 of the pre-registration.
- **A fresh reader** checked the rules against the code. No formula was wrong, and no script reads a sealed value before the opening. Eight points in the texts and around the edges were fixed, among them the station lists, which are now part of the repository and checked before anything is read.
- **Independent review of the plan.** Its strongest point, that the old main prediction could hardly fail, led to the three predictions of draft 3.

## Stage 2. Read the files (after the push)

```
python temperature/src/totals.py
```

42 files, 4.7 GB, streamed two at a time, never saved. It records size, date and SHA-256 of each file and makes `data/sealed/` read-only. **Check:** share of station-years with 12 months, number sealed. No values. Commit `temperature/results/`.

## Stage 3. Stations, placebo, promises, foretold gaps

```
python temperature/src/prepare.py
python temperature/src/placebo.py          # stop here if the gate fails. It did: see Amendment 1
python temperature/placebo_again.py        # 40 draws, passed
python temperature/src/promise.py
python temperature/explore/targets.py
python temperature/foretold.py
```

**Stop and show:** counts by country, the placebo, the foretold gaps. Ask for the yes to push `temperature/results/`.

## Stage 4. Open once (after the push)

```
python temperature/src/main.py --open
python temperature/explore/targets.py --opened
python temperature/foretold.py --check
python temperature/explore/three_uses.py
python temperature/explore/variograms.py
python temperature/explore/other_rules.py
python temperature/verdicts.py
python temperature/recount.py --opened
```

`main.py` checks the gate, that everything is committed, and all checksums, and then opens the seal. `verdicts.py` stops if the foretold gaps are not the saved ones, and prints the reading. Report every result, wanted or not, and stop. No push, no paper text.

## Traps

- Text and code differed on moved gauges in the rain study (Amendment 1). Read the pre-registration line by line against the code before the push, not after.
- "Unclear" is an honest outcome. Even when true, C2 stays unclear in one world out of five.
- A choice made after the opening is exploratory, however small.
- Run each test suite alone. The one of the rain study takes about seven minutes.
